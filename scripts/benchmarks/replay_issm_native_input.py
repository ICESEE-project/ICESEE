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


def replay(source: Path, destination: Path, *, solver: Path, ranks: int) -> dict:
    source = source.resolve(strict=True)
    solver = solver.resolve(strict=True)
    if not solver.is_file() or not os.access(solver, os.X_OK):
        raise ValueError(f"ISSM solver is not executable: {solver}")
    if int(ranks) < 1:
        raise ValueError("ranks must be positive")
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("direct ISSM replay requires a Slurm allocation")
    name = source.name
    for suffix in (".bin", ".toolkits"):
        if not (source / f"{name}{suffix}").is_file():
            raise FileNotFoundError(source / f"{name}{suffix}")
    reference = source / f"{name}.outbin"
    if not reference.is_file():
        raise FileNotFoundError(f"same-input bridge output is missing: {reference}")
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

    command = ["srun", "--mpi=pmix", "--exact", f"--ntasks={int(ranks)}",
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
    reference_hash = digest(reference)
    report = {
        "format": "icesee-issm-direct-replay-v1",
        "slurm_job_id": os.environ["SLURM_JOB_ID"],
        "source": str(source),
        "destination": str(destination),
        "input_files": inputs,
        "solver": {"path": str(solver), "sha256": digest(solver)},
        "command": command,
        "wall_seconds": elapsed,
        "output": {"bytes": output.stat().st_size, "sha256": result_hash},
        "bridge_reference": {"bytes": reference.stat().st_size,
                             "sha256": reference_hash},
        "byte_identical": result_hash == reference_hash,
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
    args = parser.parse_args()
    report = replay(args.source, args.destination, solver=args.solver,
                    ranks=args.ranks)
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["byte_identical"]:
        raise SystemExit("direct output differs from the same-input bridge output")


if __name__ == "__main__":
    main()
