"""Compare snapshot and file-backed PIG LETKF checkpoints by owned rows.

    python pace/compare_letkf_storage.py SNAPSHOT_RUN STORE_RUN > STORE_RUN/storage-parity.json

The two launchers must select identical science settings and physical input
files. Only the three member-storage settings may differ. Both runs must pass
their own deep validation before their state differences are interpreted.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import yaml

from validate_letkf_resume import _shard_map


STORAGE_KEYS = {"member_store_backend", "use_member_streaming",
                "use_store_streaming_analysis"}
CHECKPOINTS = (
    "initial_condition/checkpoint_00000000",
    "steps/checkpoint_00000001",
    "steps/checkpoint_00000002",
)


def _science_config(run: Path) -> dict:
    config = yaml.safe_load((run / "params.yaml").read_text())
    return {
        **config["modeling-parameters"],
        **{key: value for key, value in config["enkf-parameters"].items()
           if key not in STORAGE_KEYS},
    }


def _physical_hashes(run: Path) -> dict[str, str]:
    hashes = {}
    for line in (run / "input-hashes.txt").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        basename = Path(name).name
        if basename in {"params.yaml", "letkf_short.yaml"}:
            continue
        if basename in hashes:
            raise ValueError(f"duplicate physical input basename: {basename}")
        hashes[basename] = digest
    return hashes


def compare(snapshot: Path, stored: Path) -> dict:
    snapshot, stored = snapshot.resolve(), stored.resolve()
    if _science_config(snapshot) != _science_config(stored):
        raise ValueError("PIG science configurations differ beyond storage policy")
    hashes = _physical_hashes(snapshot)
    if not hashes or hashes != _physical_hashes(stored):
        raise ValueError("PIG physical input hashes differ")
    for run in (snapshot, stored):
        if (run / "exit-status").read_text().strip() != "0" or not (run / "validation.json").is_file():
            raise ValueError(f"run lacks successful deep validation: {run}")
    results = {}
    for name in CHECKPOINTS:
        relative = Path("data/_mode3_state_history") / name
        _, left = _shard_map(snapshot / relative, 4)
        _, right = _shard_map(stored / relative, 4)
        if set(left) != set(right):
            raise ValueError(f"member/field/ownership coverage differs: {name}")
        count = differences = 0
        max_abs = max_scaled = squared_error = 0.0
        within_tolerance = True
        for key in sorted(left):
            with h5py.File(left[key][0], "r") as a, h5py.File(right[key][0], "r") as b:
                x, y = a[left[key][1]], b[right[key][1]]
                if x.shape != y.shape:
                    raise ValueError(f"field shape differs: {name}/{key}")
                for start in range(0, x.shape[0], 4096):
                    old = np.asarray(x[start:start + 4096], dtype=np.float64)
                    new = np.asarray(y[start:start + 4096], dtype=np.float64)
                    if not np.isfinite(old).all() or not np.isfinite(new).all():
                        raise ValueError(f"nonfinite state: {name}/{key}")
                    count += old.size
                    differences += int(np.count_nonzero(old != new))
                    delta = np.abs(old - new)
                    max_abs = max(max_abs, float(np.max(delta, initial=0.0)))
                    max_scaled = max(max_scaled, float(np.max(
                        delta / np.maximum(np.abs(old), 1.0), initial=0.0)))
                    squared_error += float(np.dot(delta, delta))
                    within_tolerance &= bool(np.allclose(
                        old, new, rtol=1e-10, atol=1e-8))
        results[name] = dict(values_compared=count, different_values=differences,
                             max_absolute_difference=max_abs,
                             max_scaled_difference=max_scaled,
                             scaled_denominator="max(abs(snapshot_reference), 1)",
                             rms_difference=(squared_error / count) ** 0.5,
                             numerical_tolerance=dict(rtol=1e-10, atol=1e-8),
                             within_tolerance=within_tolerance,
                             exact=differences == 0)
    return {"format": "icesee-pig-letkf-storage-parity-v1",
            "snapshot_run": snapshot.name, "stored_run": stored.name,
            "snapshot_source_commit": (snapshot / "source-commit.txt").read_text().strip(),
            "stored_source_commit": (stored / "source-commit.txt").read_text().strip(),
            "physical_input_hashes": hashes,
            "science_config_equal_excluding_storage": True,
            "checkpoints": results,
            "all_exact": all(item["exact"] for item in results.values()),
            "all_within_tolerance": all(item["within_tolerance"] for item in results.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("stored", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.snapshot, args.stored), indent=2, sort_keys=True))
