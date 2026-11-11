"""Replay one frozen ISSM native input without starting MATLAB.

This is the F1 direct-execution proof, not a persistent forecast backend.
The source .bin/.toolkits pair is the exact marshalling retained by a bridge
run; the destination is a fresh, job-private directory in a Slurm allocation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def replay(source: Path, destination: Path, *, solver: Path, ranks: int,
           reference_outbin: Path | None = None,
           require_no_matlab: bool = False,
           launcher: str = "srun") -> dict:
    source = source.resolve(strict=True)
    solver = solver.resolve(strict=True)
    if not solver.is_file() or not os.access(solver, os.X_OK):
        raise ValueError(f"ISSM solver is not executable: {solver}")
    if int(ranks) < 1:
        raise ValueError("ranks must be positive")
    if require_no_matlab and shutil.which("matlab") is not None:
        raise RuntimeError("MATLAB is still available in the direct-solver environment")
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("direct ISSM replay requires a Slurm allocation")
    name = source.name
    for suffix in (".bin", ".toolkits"):
        if not (source / f"{name}{suffix}").is_file():
            raise FileNotFoundError(source / f"{name}{suffix}")
    reference = reference_outbin or (source / f"{name}.outbin")
    if reference_outbin is not None and not reference.is_file():
        raise FileNotFoundError(f"same-input bridge output is missing: {reference}")
    if not reference.is_file():
        reference = None
    if destination.exists():
        raise FileExistsError(f"direct replay must use a fresh directory: {destination}")
    destination.mkdir(parents=True)
    inputs = {}
    for suffix in (".bin", ".toolkits"):
        path = source / f"{name}{suffix}"
        target = destination / path.name
        shutil.copyfile(path, target)
        inputs[path.name] = {"sha256": digest(target), "bytes": target.stat().st_size}
        if inputs[path.name]["sha256"] != digest(path):
            raise IOError(f"input changed during staging: {path}")
    bundle_manifest = source.parent / "manifest.json"
    if bundle_manifest.is_file():
        declared = json.loads(bundle_manifest.read_text())
        if declared.get("format") != "icesee-issm-native-input-v1":
            raise ValueError("native input bundle has an unsupported manifest")
        for filename, actual in inputs.items():
            if declared["native_files"][filename] != actual:
                raise ValueError(f"native bundle input hash mismatch: {filename}")
        if declared["issm_solver"]["sha256"] != digest(solver):
            raise ValueError("direct solver differs from the pinned native bundle build")

    command = [launcher, "--mpi=pmix", "--exact", f"--ntasks={int(ranks)}",
               "--cpus-per-task=1", "--cpu-bind=cores", str(solver),
               "TransientSolution", str(destination), name]
    started = time.monotonic()
    with (destination / "direct.stdout.log").open("wb") as stdout, \
         (destination / "direct.stderr.log").open("wb") as stderr:
        result = subprocess.run(command, cwd=destination, stdout=stdout,
                                stderr=stderr, check=False)
    elapsed = time.monotonic() - started
    output = destination / f"{name}.outbin"
    if result.returncode != 0 or not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(
            f"direct ISSM solve failed (exit {result.returncode}); "
            f"see {destination / 'direct.stderr.log'}"
        )
    result_hash = digest(output)
    reference_hash = digest(reference) if reference else None
    report = {
        "format": "icesee-issm-direct-replay-v1",
        "slurm_job_id": os.environ["SLURM_JOB_ID"],
        "source": str(source),
        "bundle_manifest": str(bundle_manifest) if bundle_manifest.is_file() else None,
        "matlab_available_on_path": shutil.which("matlab") is not None,
        "destination": str(destination),
        "input_files": inputs,
        "solver": {"path": str(solver), "sha256": digest(solver)},
        "command": command,
        "wall_seconds": elapsed,
        "output": {"bytes": output.stat().st_size, "sha256": result_hash},
        "bridge_reference": ({"bytes": reference.stat().st_size,
                              "sha256": reference_hash} if reference else None),
        "byte_identical": result_hash == reference_hash if reference else None,
    }
    (destination / "replay-report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="bridge color_N native input directory")
    parser.add_argument("destination", type=Path, help="new job-private output directory")
    parser.add_argument("--solver", type=Path, required=True)
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--reference-outbin", type=Path,
                        help="optional bridge result made from the same input")
    parser.add_argument("--require-no-matlab", action="store_true")
    parser.add_argument("--launcher", default="srun",
                        help="absolute Slurm launcher path when PATH is restricted")
    args = parser.parse_args()
    report = replay(args.source, args.destination, solver=args.solver,
                    ranks=args.ranks, reference_outbin=args.reference_outbin,
                    require_no_matlab=args.require_no_matlab,
                    launcher=args.launcher)
    print(json.dumps(report, indent=2, sort_keys=True))
    if report["byte_identical"] is False:
        raise SystemExit("direct output differs from the same-input bridge output")


if __name__ == "__main__":
    main()
