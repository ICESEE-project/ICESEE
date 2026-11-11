"""Compare retained F0 bridge inputs and distributed checkpoint values.

    python pace/compare_letkf_short.py OLD_RUN NEW_RUN > NEW_RUN/f0-parity.json

The runs are validated independently with ``validate_letkf_short.py``. This
reader compares numeric checkpoint datasets in bounded row slabs and records
the exact input hashes used for the paired phase measurement.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


HISTORY = Path(
    "work/applications/issm_model/examples/ISMIP_Choi/output/"
    "_mode3_state_history"
)


def input_hashes(run_dir: Path) -> dict[str, str]:
    hashes: dict[str, str] = {}
    for line in (run_dir / "input-hashes.txt").read_text().splitlines():
        digest, filename = line.split(maxsplit=1)
        name = Path(filename).name
        if name in hashes:
            raise ValueError(f"duplicate input basename in {run_dir}: {name}")
        hashes[name] = digest
    return hashes


def datasets(handle: h5py.File) -> list[str]:
    names: list[str] = []
    handle.visititems(
        lambda name, item: names.append(name)
        if isinstance(item, h5py.Dataset) else None
    )
    return names


def compare(old_run: Path, new_run: Path) -> dict:
    old_run, new_run = old_run.resolve(), new_run.resolve()
    old_hashes, new_hashes = input_hashes(old_run), input_hashes(new_run)
    if old_hashes != new_hashes:
        raise ValueError("F0 runs do not have identical recorded input hashes")
    old_root, new_root = old_run / HISTORY, new_run / HISTORY
    old_files = sorted(p.relative_to(old_root) for p in old_root.rglob("shard_*.h5"))
    new_files = sorted(p.relative_to(new_root) for p in new_root.rglob("shard_*.h5"))
    if not old_files or old_files != new_files:
        raise ValueError("checkpoint shard coverage differs")
    count = 0
    differences = 0
    maximum = 0.0
    for relative in old_files:
        with h5py.File(old_root / relative) as old, h5py.File(new_root / relative) as new:
            names = datasets(old)
            if names != datasets(new):
                raise ValueError(f"checkpoint dataset coverage differs: {relative}")
            for name in names:
                a, b = old[name], new[name]
                if a.shape != b.shape or a.dtype != b.dtype:
                    raise ValueError(f"checkpoint dataset layout differs: {relative}/{name}")
                if not np.issubdtype(a.dtype, np.number):
                    raise ValueError(f"checkpoint dataset is not numeric: {relative}/{name}")
                stride = max(1, 4096 // max(1, int(np.prod(a.shape[1:]))))
                for start in range(0, len(a), stride):
                    left = a[start:start + stride]
                    right = b[start:start + stride]
                    count += left.size
                    differences += int(np.count_nonzero(left != right))
                    if left.size:
                        maximum = max(maximum, float(np.max(np.abs(left - right))))
    if count == 0:
        raise ValueError("checkpoint shards contain no numeric values")
    return {
        "old_run": str(old_run),
        "new_run": str(new_run),
        "old_source_commit": (old_run / "source-commit.txt").read_text().strip(),
        "new_source_commit": (new_run / "source-commit.txt").read_text().strip(),
        "input_hashes": new_hashes,
        "checkpoint_shards": [str(path) for path in old_files],
        "checkpoint_values_compared": count,
        "different_values": differences,
        "max_absolute_difference": maximum,
        "exact": differences == 0,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old_run", type=Path)
    parser.add_argument("new_run", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.old_run, args.new_run), indent=2, sort_keys=True))
