"""Require exact final state after a fresh-process store-backed LETKF restart."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from validate_letkf_resume import validate as validate_restart


def validate(original: Path, restarted: Path) -> dict:
    settings = yaml.safe_load((original / "params.yaml").read_text())["enkf-parameters"]
    if (settings["filter_type"] != "LETKF"
            or not settings["use_store_streaming_analysis"]
            or settings["member_store_backend"] != "hdf5_member_major"):
        raise ValueError("original run is not the reviewed file-backed LETKF case")
    result = validate_restart(original, restarted)
    if result["max_abs"] != 0.0 or result["max_rel"] != 0.0:
        raise ValueError("store-backed LETKF restart was not exactly equal")
    stores = list((restarted / "data/_mode3_member_store").rglob("*.h5"))
    if stores:
        raise ValueError("temporary working stores remain after restart")
    return {"format": "icesee-pig-letkf-store-resume-validation-v1",
            **result, "temporary_store_files_after_exit": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("restarted", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.original.resolve(), args.restarted.resolve()),
                     indent=2, sort_keys=True))
