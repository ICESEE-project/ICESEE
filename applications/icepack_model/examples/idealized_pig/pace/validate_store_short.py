"""Deep-check the short real PIG file-backed streaming EnKF run."""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import yaml

from validate_letkf_short import require, summarize_checkpoint


def validate(run_dir: Path) -> dict:
    run_dir = run_dir.resolve()
    alias = run_dir / "imports/ICESEE"
    require(alias.is_symlink() and alias.resolve() == Path(__file__).resolve().parents[5],
            "run import alias does not point to this checkout")
    sys.path.insert(0, str(alias.parent))
    require((run_dir / "exit-status").read_text().strip() == "0", "batch run failed")
    settings = yaml.safe_load((run_dir / "params.yaml").read_text())["enkf-parameters"]
    require(settings["filter_type"] == "EnKF" and settings["use_member_streaming"]
            and settings["use_store_streaming_analysis"]
            and settings["member_store_backend"] == "hdf5_member_major",
            "reviewed file-backed streaming settings were not selected")
    members = int(settings["Nens"])
    require(members == 4, "reviewed short case requires four members")
    data = run_dir / "data"
    steps = sorted((data / "_mode3_state_history/steps").glob("checkpoint_[0-9]*"))
    require([path.name for path in steps] == ["checkpoint_00000001", "checkpoint_00000002"],
            "expected rolling final two checkpoints")
    initial = summarize_checkpoint(data / "_mode3_state_history/initial_condition/checkpoint_00000000", members)
    final = summarize_checkpoint(steps[-1], members)
    require(final["manifest"]["metadata"]["did_analysis"] is False,
            "final third forecast step should not analyze")
    require(all(field["rows"] > 0 for field in final["fields"].values()),
            "final checkpoint has an empty field")
    require(final["fields"]["h"]["min"] > 0,
            "final real PIG thickness is nonpositive")
    require(any(field["mean_sample_spread"] > 0 for field in final["fields"].values()),
            "final ensemble spread collapsed")
    stdout = (run_dir / "stdout.log").read_text(errors="replace")
    events = [json.loads(line.removeprefix("[ICESEE_ANALYSIS] "))
              for line in stdout.splitlines() if line.startswith("[ICESEE_ANALYSIS] ")]
    require([event["state_column"] for event in events] == [1, 2],
            "expected two scheduled real-model analyses")
    pattern = re.compile(r"mode3 member-store stats \(world_rank=(\d+)\): (\{.*\})")
    store_stats = {int(rank): ast.literal_eval(payload)
                   for rank, payload in pattern.findall(stdout)}
    require(set(store_stats) == set(range(4)), "missing file-backed store statistics")
    require(all(stats["bulk_get_count"] > 0 and stats["bulk_put_count"] > 0
                for stats in store_stats.values()),
            "analysis did not use bounded ensemble-row storage operations")
    store_files = list((data / "_mode3_member_store").rglob("*.h5"))
    require(not store_files, "temporary member-store files were not cleaned after commit")
    return {"format": "icesee-pig-store-short-validation-v1",
            "source_commit": (run_dir / "source-commit.txt").read_text().strip(),
            "initial_fields": initial["fields"], "final_fields": final["fields"],
            "analysis_events": events, "store_stats": store_stats,
            "temporary_store_files_after_exit": len(store_files),
            "final_checkpoint_manifest_sha256": hashlib.sha256(
                (steps[-1] / "manifest.json").read_bytes()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    print(json.dumps(validate(parser.parse_args().run_dir), indent=2, sort_keys=True))
