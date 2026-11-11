"""Check a closed short PIG LETKF run using bounded checkpoint reads.

Run in the established PACE scientific environment after the batch job exits:
    python pace/validate_letkf_short.py pace_runs/letkf-short-JOBID
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import h5py
import numpy as np
import yaml


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def summarize_checkpoint(path: Path, members: int, chunk_rows: int = 4096) -> dict:
    from ICESEE.src.parallelization.distributed_checkpoint import (
        validate_distributed_checkpoint,
    )

    manifest = validate_distributed_checkpoint(path, number_of_members=members, deep=True)
    require(manifest["format"] == "icesee-distributed-block-checkpoint-v2",
            "expected a block-layout PIG checkpoint")
    groups: dict[tuple[str, int, int], dict[int, tuple[Path, str]]] = {}
    for shard in manifest["shards"]:
        shard_file = path / shard["file"]
        for block in shard["blocks"]:
            key = (block["name"], int(block["owned_start"]), int(block["owned_stop"]))
            by_member = groups.setdefault(key, {})
            for member in shard["member_ids"]:
                require(member not in by_member, f"duplicate member {member} in {key}")
                by_member[int(member)] = (shard_file, f"member_{member}/{block['name']}")

    summary: dict[str, dict[str, float]] = {}
    for (block_name, start, stop), by_member in groups.items():
        require(set(by_member) == set(range(members)),
                f"{block_name} rows [{start}, {stop}) lack member coverage")
        result = summary.setdefault(block_name, {
            "min": math.inf, "max": -math.inf, "spread_sum": 0.0, "rows": 0,
        })
        # The verified manifest fixes each file and interval. Read only one
        # state-row slab across members at a time, never a full ensemble.
        handles = [h5py.File(by_member[i][0], "r") for i in range(members)]
        try:
            datasets = [handles[i][by_member[i][1]] for i in range(members)]
            for offset in range(0, stop - start, chunk_rows):
                upper = min(offset + chunk_rows, stop - start)
                slab = np.stack([dataset[offset:upper] for dataset in datasets], axis=1)
                require(bool(np.isfinite(slab).all()),
                        f"nonfinite {block_name} in rows [{start+offset}, {start+upper})")
                result["min"] = min(result["min"], float(slab.min()))
                result["max"] = max(result["max"], float(slab.max()))
                result["spread_sum"] += float(np.std(slab, axis=1, ddof=1).sum())
                result["rows"] += slab.shape[0]
        finally:
            for handle in handles:
                handle.close()
    for block in manifest["blocks"]:
        name = block["name"]
        require(summary[name]["rows"] == int(block["global_size"]),
                f"{name} has incomplete rows")
        summary[name]["mean_sample_spread"] = summary[name].pop("spread_sum") / summary[name]["rows"]
    return {"manifest": manifest, "fields": summary}


def validate(run_dir: Path) -> dict:
    run_dir = run_dir.resolve()
    alias = run_dir / "imports" / "ICESEE"
    require(alias.is_symlink() and alias.resolve() == Path(__file__).resolve().parents[5],
            "run import alias does not point to this checkout")
    sys.path.insert(0, str(alias.parent))
    require((run_dir / "exit-status").is_file(), "batch job has no recorded exit status")
    require((run_dir / "exit-status").read_text().strip() == "0", "batch job did not exit successfully")
    config = yaml.safe_load((run_dir / "params.yaml").read_text())
    settings = {**config["modeling-parameters"], **config["enkf-parameters"]}
    require(settings["filter_type"] == "LETKF", "run preset does not select LETKF")
    nt = int(settings["nt"])
    dt = float(settings["timesteps_per_year"])
    members = int(settings["Nens"])
    require(nt == 3 and members == 4, "this checker expects the reviewed four-member, three-step preset")
    times = np.arange(nt + 1, dtype="<f8") * dt
    marker = json.loads((run_dir / "data" / "time_grid_contract.json").read_text())
    require(marker.get("time_grid_contract") == "state-columns-v2" and
            marker.get("time_grid_signature") == hashlib.sha256(times.tobytes()).hexdigest(),
            "time-grid marker disagrees with the reviewed preset")
    root = run_dir / "data" / "_mode3_state_history"
    initial = summarize_checkpoint(root / "initial_condition" / "checkpoint_00000000", members)
    require(initial["manifest"]["metadata"].get("model_time") == 0.0,
            "initial state has the wrong physical time")
    steps = sorted((root / "steps").glob("checkpoint_[0-9]*"))
    require([path.name for path in steps] == ["checkpoint_00000001", "checkpoint_00000002"],
            "expected the two newest rolling checkpoints")
    checked = []
    final_fields = None
    for path in steps:
        current = summarize_checkpoint(path, members)
        manifest = current["manifest"]
        step = int(manifest["timestep"])
        metadata = manifest["metadata"]
        require(math.isclose(float(metadata["model_time"]), (step + 1) * dt,
                             rel_tol=0.0, abs_tol=1e-12),
                f"checkpoint {step} has the wrong physical time")
        require(bool(metadata["did_analysis"]) == (step in (0, 1)),
                f"checkpoint {step} has the wrong analysis status")
        checked.append({"step": step, "model_time": metadata["model_time"],
                        "did_analysis": metadata["did_analysis"]})
        final_fields = current["fields"]
    require(checked[-1]["step"] == nt - 1, "final forecast step was not committed")
    events = []
    for line in (run_dir / "stdout.log").read_text(errors="replace").splitlines():
        if line.startswith("[ICESEE_ANALYSIS] "):
            events.append(json.loads(line.removeprefix("[ICESEE_ANALYSIS] ")))
    require([event["state_column"] for event in events] == [1, 2],
            "expected exactly the two scheduled analysis events")
    require(all(math.isclose(event["model_time"], i * dt, abs_tol=1e-12)
                for i, event in enumerate(events, 1)),
            "analysis events have incorrect physical time")
    return {
        "source_commit": (run_dir / "source-commit.txt").read_text().strip(),
        "analysis_events": events,
        "retained_checkpoints": checked,
        "final_fields": final_fields,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.run_dir), indent=2, sort_keys=True))
