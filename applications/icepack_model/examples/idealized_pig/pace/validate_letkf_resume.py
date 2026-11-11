"""Compare an isolated fresh-process PIG restart with its uninterrupted run.

    python pace/validate_letkf_resume.py pace_runs/letkf-short-ORIGINAL \
        pace_runs/letkf-resume-RESTART
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import h5py
import numpy as np

from ICESEE.src.parallelization.distributed_checkpoint import (
    validate_distributed_checkpoint,
)


def _shard_map(root: Path, members: int) -> tuple[dict, dict]:
    manifest = validate_distributed_checkpoint(root, number_of_members=members, deep=True)
    result = {}
    for shard in manifest["shards"]:
        path = root / shard["file"]
        for block in shard["blocks"]:
            for member in shard["member_ids"]:
                key = (int(member), block["name"], int(block["owned_start"]),
                       int(block["owned_stop"]))
                if key in result:
                    raise ValueError(f"duplicate checkpoint block {key}")
                result[key] = (path, f"member_{member}/{block['name']}")
    return manifest, result


def validate(original: Path, restarted: Path) -> dict:
    for run in (original, restarted):
        if (run / "exit-status").read_text().strip() != "0":
            raise ValueError(f"run failed: {run}")
    source = json.loads((original / "validation.json").read_text())
    members = 4
    final = Path("data/_mode3_state_history/steps/checkpoint_00000002")
    left, a = _shard_map(original / final, members)
    right, b = _shard_map(restarted / final, members)
    if set(a) != set(b):
        raise ValueError("restart member/field/ownership layout differs")
    if not math.isclose(float(right["metadata"]["model_time"]), 0.15, abs_tol=1e-12):
        raise ValueError("restart ended at the wrong physical time")
    if right["metadata"]["did_analysis"]:
        raise ValueError("restart reapplied an already completed analysis")
    report = json.loads((restarted / "data" / "performance.json").read_text())
    if report["run"].get("resumed_from_step") != 1:
        raise ValueError("fresh process did not restore the step-1 checkpoint")
    if report["run"].get("forecast_steps") != 1:
        raise ValueError("fresh process did not advance exactly one step")
    log = (restarted / "stdout.log").read_text(errors="replace")
    if "resume: reusing existing" not in log:
        raise ValueError("restart regenerated the original truth/observations")
    if "[ICESEE_ANALYSIS]" in log:
        raise ValueError("restart repeated an analysis event")

    max_abs = max_rel = 0.0
    rows = 0
    for key in sorted(a):
        with h5py.File(a[key][0], "r") as old_file, h5py.File(b[key][0], "r") as new_file:
            old = old_file[a[key][1]]
            new = new_file[b[key][1]]
            if old.shape != new.shape:
                raise ValueError(f"restart block shape differs: {key}")
            for start in range(0, old.shape[0], 4096):
                stop = min(start + 4096, old.shape[0])
                x = np.asarray(old[start:stop], dtype=np.float64)
                y = np.asarray(new[start:stop], dtype=np.float64)
                if not np.isfinite(x).all() or not np.isfinite(y).all():
                    raise ValueError(f"nonfinite restart block: {key}")
                delta = np.abs(x - y)
                max_abs = max(max_abs, float(delta.max(initial=0.0)))
                max_rel = max(max_rel, float((delta / np.maximum(np.abs(x), 1.0)).max(initial=0.0)))
                if not np.allclose(x, y, rtol=1e-10, atol=1e-8):
                    raise ValueError(f"restart trajectory differs: {key}, rows {start}:{stop}")
                rows += stop - start
    return dict(original_job=original.name, restart_job=restarted.name,
                original_analysis_events=len(source["analysis_events"]),
                resumed_from_step=1, forecast_steps=1,
                compared_member_field_rows=rows, max_abs=max_abs, max_rel=max_rel)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("restarted", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.original.resolve(), args.restarted.resolve()),
                     indent=2, sort_keys=True))
