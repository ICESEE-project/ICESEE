"""Compare a fresh-process store-backed LETKF restart to its original run.

The shared checkpoint reader requires elementwise agreement with rtol=1e-10
and atol=1e-8. Use --require-exact to require zero numeric difference.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from validate_letkf_resume import validate as validate_restart


def validate(original: Path, restarted: Path, *, require_exact: bool = False) -> dict:
    settings = yaml.safe_load((original / "params.yaml").read_text())["enkf-parameters"]
    if (settings["filter_type"] != "LETKF"
            or not settings["use_store_streaming_analysis"]
            or settings["member_store_backend"] != "hdf5_member_major"):
        raise ValueError("original run is not the reviewed file-backed LETKF case")
    result = validate_restart(original, restarted)
    exact = result["max_abs"] == 0.0 and result["max_rel"] == 0.0
    if require_exact and not exact:
        raise ValueError("store-backed LETKF restart was not exactly equal")
    stores = list((restarted / "data/_mode3_member_store").rglob("*.h5"))
    if stores:
        raise ValueError("temporary working stores remain after restart")
    return {"format": "icesee-pig-letkf-store-resume-validation-v1",
            **result, "exact": exact, "within_tolerance": True,
            "tolerance": {"rtol": 1e-10, "atol": 1e-8},
            "temporary_store_files_after_exit": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("restarted", type=Path)
    parser.add_argument("--require-exact", action="store_true")
    args = parser.parse_args()
    print(json.dumps(validate(args.original.resolve(), args.restarted.resolve(),
                              require_exact=args.require_exact),
                     indent=2, sort_keys=True))
