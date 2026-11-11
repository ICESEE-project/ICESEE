"""Deep-check the real PIG file-backed, store-only LETKF short run."""

from __future__ import annotations

import argparse
import ast
import json
from pathlib import Path
import re

import yaml

from validate_letkf_short import validate as validate_letkf
from validate_letkf_short import require


def validate(run_dir: Path) -> dict:
    run_dir = run_dir.resolve()
    settings = yaml.safe_load((run_dir / "params.yaml").read_text())["enkf-parameters"]
    require(settings["filter_type"] == "LETKF" and settings["use_member_streaming"]
            and settings["use_store_streaming_analysis"]
            and settings["member_store_backend"] == "hdf5_member_major",
            "reviewed store-backed LETKF settings were not selected")
    base = validate_letkf(run_dir)
    final = base["final_fields"]
    require(final["h"]["min"] > 0, "final ice thickness is nonpositive")
    require(any(field["mean_sample_spread"] > 0 for field in final.values()),
            "final ensemble spread collapsed")
    stdout = (run_dir / "stdout.log").read_text(errors="replace")
    pattern = re.compile(r"mode3 member-store stats \(world_rank=(\d+)\): (\{.*\})")
    stats = {int(rank): ast.literal_eval(payload) for rank, payload in pattern.findall(stdout)}
    require(set(stats) == set(range(4)), "missing four-rank member-store statistics")
    require(all(item["clone_count"] == 2 and item["clone_bytes"] > 0
                and item["bulk_get_count"] > 0 and item["bulk_put_count"] > 0
                for item in stats.values()),
            "LETKF did not use two immutable forecast copies and bounded row I/O")
    store_files = list((run_dir / "data/_mode3_member_store").rglob("*.h5"))
    require(not store_files, "temporary member stores remain after checkpoint commit")
    return {"format": "icesee-pig-letkf-store-short-validation-v1",
            **base, "member_store_stats": stats,
            "temporary_store_files_after_exit": len(store_files)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    print(json.dumps(validate(parser.parse_args().run_dir), indent=2, sort_keys=True))
