"""Export one realized ISSM member as a native input bundle, without solving.

Run inside a PACE allocation with the installed ISSM/MATLAB environment. The
source is a completed bridge case whose member model and analyzed fields are
copied into a fresh preparation workspace. MATLAB performs the same model
assembly as the bridge, invokes ISSM's batch marshalling path, and exits.
The bundle contains only compiled-solver inputs plus provenance and layout.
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


FIELDS = ("Thickness", "Surface", "Vx", "Vy", "bed", "coefficient")
UNITS = ("m", "m", "m/yr", "m/yr", "m", "ISSM native coefficient")


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def matlab_string(value: object) -> str:
    return str(value).replace("'", "''")


def prepare(source_run: Path, destination: Path, *, member: int, step: int,
            start_time: float, dt: float, horizon_steps: int = 1) -> dict:
    source_run = source_run.resolve(strict=True)
    if (source_run / "exit-status").read_text().strip() != "0":
        raise ValueError("source bridge run must have completed successfully")
    if destination.exists():
        raise FileExistsError(f"preparation must use a fresh directory: {destination}")
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("native ISSM preparation requires a Slurm allocation")
    if member < 0 or step < 0 or dt <= 0 or start_time < 0 or horizon_steps < 1:
        raise ValueError("member, step and physical time must be valid")
    end_time = start_time + dt * horizon_steps
    source_example = source_run / "issm_example"
    source_case = (source_run / "work/applications/issm_model/examples/ISMIP_Choi")
    member_model = source_example / f"Models/ens_id_{member}/enkf_state.mat"
    state_input = source_case / f"output/ensemble_output_{member}.h5"
    config = source_case / "params.yaml"
    mesh = source_case / "output/mesh_idxy_0.h5"
    kwargs_mat = source_example / f"icesee_kwargs_{member}.mat"
    for required in (member_model, state_input, config, mesh, kwargs_mat):
        if not required.is_file():
            raise FileNotFoundError(required)
    issm_dir = Path(os.environ["ISSM_DIR"]).resolve(strict=True)
    solver = issm_dir / "bin/issm.exe"
    if not solver.is_file():
        raise FileNotFoundError(solver)
    repo = Path(__file__).resolve().parents[2]
    run_model = repo / "applications/issm_model/examples/ISMIP_Choi/run_model.m"
    case = destination / "preparation_case"
    case.mkdir(parents=True)
    shutil.copytree(source_example / "Models", case / "Models")
    (case / "output").mkdir()
    shutil.copy2(state_input, case / "output" / state_input.name)
    for name in ("issm_env.m", "Domain.exp", "Mismip2.par"):
        shutil.copy2(source_example / name, case / name)
    shutil.copy2(kwargs_mat, case / kwargs_mat.name)
    shutil.copy2(run_model, case / "run_model.m")
    driver = case / "prepare_native.m"
    driver.write_text(
        "run('issm_env.m');\n"
        f"cfg = load('icesee_kwargs_{member}.mat');\n"
        f"cfg.icesee_path = '{matlab_string(case)}';\n"
        f"cfg.issm_examples_dir = '{matlab_string(case)}';\n"
        "cfg.data_path = 'output';\n"
        "cfg.prepare_native_only = true;\n"
        f"save('icesee_kwargs_{member}.mat', '-struct', 'cfg', '-v7.3');\n"
        f"run_model('enkf_state.mat', {member}, 0, 1, {step}, "
        f"{dt:.17g}, {start_time:.17g}, {end_time:.17g});\n"
    )
    with (destination / "matlab.stdout.log").open("wb") as stdout, \
         (destination / "matlab.stderr.log").open("wb") as stderr:
        completed = subprocess.run(
            ["matlab", "-batch", f"run('{matlab_string(driver)}')"],
            cwd=case, stdout=stdout, stderr=stderr, check=False,
        )
    if completed.returncode:
        raise RuntimeError(
            f"MATLAB prepare-only command failed (exit {completed.returncode}); "
            f"see {destination / 'matlab.stderr.log'}"
        )
    name = f"color_{member}"
    native = case / "native_execution" / name
    if (native / f"{name}.outbin").exists():
        raise RuntimeError("prepare-only operation unexpectedly ran the solver")
    bundle = destination / "bundle"
    target = bundle / name
    target.mkdir(parents=True)
    native_files = {}
    for suffix in (".bin", ".toolkits"):
        source = native / f"{name}{suffix}"
        if not source.is_file() or source.stat().st_size == 0:
            raise FileNotFoundError(f"native preparation missed {source}")
        staged = target / source.name
        shutil.copyfile(source, staged)
        native_files[staged.name] = {
            "bytes": staged.stat().st_size, "sha256": digest(staged)
        }
    with h5py.File(mesh, "r") as file:
        ids = np.asarray(file["fric_idx"]).ravel().astype(np.int64) - 1
        native_xy = np.column_stack((np.asarray(file["fric_x"]).ravel(),
                                     np.asarray(file["fric_y"]).ravel()))
    nodes = native_xy.shape[0]
    if (not np.array_equal(np.sort(ids), np.arange(nodes)) or
            not np.isfinite(native_xy).all()):
        raise ValueError("mesh coordinates do not cover stable native vertex PIds")
    xy = np.empty_like(native_xy, dtype="<f8")
    xy[ids] = native_xy
    coordinates_file = bundle / "mesh_xy_m.npy"
    np.save(coordinates_file, xy, allow_pickle=False)
    with h5py.File(state_input, "r") as file:
        if tuple(file.keys()) != tuple(FIELDS):
            if set(file.keys()) != set(FIELDS):
                raise ValueError("realized member state does not have six native fields")
        for field in FIELDS:
            if file[field].size != nodes:
                raise ValueError(f"{field} does not match the native mesh")
    manifest = {
        "format": "icesee-issm-native-input-v1",
        "preparation_code_commit": subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True
        ).strip(),
        "source_run": str(source_run),
        "source_commit": (source_run / "source-commit.txt").read_text().strip(),
        "issm_source_commit": (source_run / "issm-source-commit.txt").read_text().strip(),
        "issm_solver": {"sha256": digest(solver), "path_at_preparation": str(solver)},
        "member_id": member,
        "forecast_step": step,
        "physical_time_years": {"start": start_time, "end": end_time,
                                "step": dt, "horizon_steps": horizon_steps},
        "layout": {"nodes": nodes, "field_order": list(FIELDS),
                   "units": dict(zip(FIELDS, UNITS))},
        "mesh_sha256": digest(mesh),
        "mesh_coordinates": {
            "file": coordinates_file.name, "bytes": coordinates_file.stat().st_size,
            "sha256": digest(coordinates_file), "shape": [nodes, 2],
            "vertex_pid_base": 0, "units": "m",
        },
        "source_inputs": {
            "member_model_sha256": digest(member_model),
            "realized_fields_sha256": digest(state_input),
            "config_sha256": digest(config),
        },
        "native_files": native_files,
        "matlab_exited_before_publication": True,
    }
    (bundle / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--member", type=int, default=0)
    parser.add_argument("--step", type=int, required=True)
    parser.add_argument("--start-time", type=float, required=True)
    parser.add_argument("--dt", type=float, required=True)
    parser.add_argument("--horizon-steps", type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(prepare(args.source_run, args.destination,
                             member=args.member, step=args.step,
                             start_time=args.start_time, dt=args.dt,
                             horizon_steps=args.horizon_steps),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
