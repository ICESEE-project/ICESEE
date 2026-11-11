"""Run the MATLAB bridge after an F1 direct interval for same-input parity.

The reference gets a fresh copy of the realized member model and fields used
by prepare-only marshalling. Its native input and compiled output must match
the frozen bundle and the separate MATLAB-free direct job byte for byte.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import h5py
import numpy as np


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def matlab_string(value: object) -> str:
    return str(value).replace("'", "''")


def compare(prepared_run: Path, direct_run: Path, destination: Path) -> dict:
    prepared_run = prepared_run.resolve(strict=True)
    direct_run = direct_run.resolve(strict=True)
    if destination.exists():
        raise FileExistsError(f"reference must use a fresh directory: {destination}")
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("bridge reference requires a Slurm allocation")
    manifest = json.loads((prepared_run / "bundle/manifest.json").read_text())
    if manifest["format"] != "icesee-issm-native-input-v1":
        raise ValueError("unsupported native input bundle")
    member = int(manifest["member_id"])
    name = f"color_{member}"
    step = int(manifest["forecast_step"])
    time = manifest["physical_time_years"]
    source_case = prepared_run / "preparation_case"
    direct_output = direct_run / "solver" / f"{name}.outbin"
    direct_report = json.loads((direct_run / "solver/replay-report.json").read_text())
    if direct_report["matlab_available_on_path"]:
        raise ValueError("the direct forecast was not run with MATLAB unavailable")
    if not direct_output.is_file():
        raise FileNotFoundError(direct_output)
    case = destination / "reference_case"
    shutil.copytree(source_case, case)
    shutil.rmtree(case / "native_execution")
    state = case / "output" / f"ensemble_output_{member}.h5"
    model = case / "Models" / f"ens_id_{member}" / "enkf_state.mat"
    if digest(state) != manifest["source_inputs"]["realized_fields_sha256"]:
        raise ValueError("reference realized fields differ from the prepared member")
    if digest(model) != manifest["source_inputs"]["member_model_sha256"]:
        raise ValueError("reference model cache differs from the prepared member")
    driver = case / "bridge_reference.m"
    driver.write_text(
        "run('issm_env.m');\n"
        f"cfg = load('icesee_kwargs_{member}.mat');\n"
        f"cfg.icesee_path = '{matlab_string(case)}';\n"
        f"cfg.issm_examples_dir = '{matlab_string(case)}';\n"
        "cfg.data_path = 'output';\n"
        "cfg.prepare_native_only = false;\n"
        f"save('icesee_kwargs_{member}.mat', '-struct', 'cfg', '-v7.3');\n"
        f"run_model('enkf_state.mat', {member}, 0, 1, {step}, "
        f"{time['step']:.17g}, {time['start']:.17g}, {time['end']:.17g});\n"
        f"m = loadmodel('Models/ens_id_{member}/enkf_state.mat');\n"
        "f = fopen('forecast_time.txt', 'w');\n"
        "fprintf(f, '%.17g\\n', m.results.TransientSolution(end).time);\n"
        "fclose(f);\n"
    )
    with (destination / "matlab.stdout.log").open("wb") as stdout, \
         (destination / "matlab.stderr.log").open("wb") as stderr:
        completed = subprocess.run(
            ["matlab", "-batch", f"run('{matlab_string(driver)}')"],
            cwd=case, stdout=stdout, stderr=stderr, check=False,
        )
    if completed.returncode:
        raise RuntimeError(
            f"bridge reference failed (exit {completed.returncode}); "
            f"see {destination / 'matlab.stderr.log'}"
        )
    raw_bin = case / "native_execution" / name / f"{name}.bin"
    raw_output = case / "native_execution" / name / f"{name}.outbin"
    if not raw_bin.is_file() or not raw_output.is_file():
        raise FileNotFoundError("reference did not retain the compiled input and output")
    prepared_bin = manifest["native_files"][f"{name}.bin"]["sha256"]
    raw_bin_hash = digest(raw_bin)
    direct_hash = digest(direct_output)
    reference_hash = digest(raw_output)
    fields = {}
    with h5py.File(state, "r") as file:
        for field in manifest["layout"]["field_order"]:
            data = np.asarray(file[field]).ravel()
            if data.size != manifest["layout"]["nodes"] or not np.isfinite(data).all():
                raise ValueError(f"reference field is incomplete: {field}")
            fields[field] = {"min": float(data.min()), "max": float(data.max())}
    log = (destination / "matlab.stdout.log").read_text(errors="replace")
    fallback = "using persistence" in log or "Rejecting catastrophic" in log
    report = {
        "format": "icesee-issm-f1-reference-v1",
        "prepared_run": str(prepared_run),
        "direct_run": str(direct_run),
        "slurm_job_id": os.environ["SLURM_JOB_ID"],
        "physical_time_years": time,
        "native_input_sha256": raw_bin_hash,
        "prepared_input_sha256": prepared_bin,
        "input_byte_identical": raw_bin_hash == prepared_bin,
        "bridge_output_sha256": reference_hash,
        "direct_output_sha256": direct_hash,
        "output_byte_identical": reference_hash == direct_hash,
        "bridge_used_persistence": fallback,
        "bridge_result_time": float((case / "forecast_time.txt").read_text()),
        "fields": fields,
    }
    (destination / "parity-report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    if fallback or not report["input_byte_identical"] or not report["output_byte_identical"]:
        raise RuntimeError("F1 reference failed physical or same-input parity gate")
    if fields["Thickness"]["min"] <= 0 or fields["coefficient"]["min"] <= 0:
        raise RuntimeError("F1 reference has nonpositive physical fields")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prepared_run", type=Path)
    parser.add_argument("direct_run", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.prepared_run, args.direct_run, args.destination),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
