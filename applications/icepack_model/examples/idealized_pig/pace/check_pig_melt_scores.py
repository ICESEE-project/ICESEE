"""Check paired PIG run provenance and an optional EnKF continuation criterion."""
import argparse
import json
import math
from pathlib import Path

if __package__:
    from .prepare_pig_melt_experiment import FROZEN, checked, digest, revision
else:
    from prepare_pig_melt_experiment import FROZEN, checked, digest, revision


def check_inputs(source, case, algorithm):
    path = case / "provenance.json"
    record = json.loads(path.read_text())
    commit = revision(source)
    if (record["kind"] != "full" or record["frozen_sha256"] != FROZEN["full"]
            or record["source_commit"] != commit or record["ranks"] != 16):
        raise ValueError("Unexpected PIG experiment origin, source or rank count")
    for name, sha in record["files"].items():
        checked(case / name, sha)
    for name in (("enkf", "letkf") if algorithm == "letkf" else ("enkf",)):
        root = case / name / "full"
        pin = json.loads((root / "run-pin.json").read_text())
        expected = dict(source_commit=commit, ranks=16, inputs_sha256=digest(path),
                        params_sha256=digest(root / "params.yaml"))
        if pin != expected:
            raise ValueError(f"Changed {name} run identity")


def check_improvement(report):
    """Require lower error at the last analysis and after 17 free forecast years."""
    if (report["status"] != "passed" or report["through_year"] != 82
            or report["analysis_events_scored"] != 26
            or any(report["runs"][name]["filter"].lower() != "enkf"
                   for name in ("candidate", "baseline"))):
        raise ValueError("Expected a verified 82-year EnKF comparison")
    for year in (65, 82):
        row, = (r for r in report["results"] if r["year"] == year)
        for field in ("h", "s"):
            delta = row["rmse_change_vs_baseline"][field]
            if not math.isfinite(delta) or delta >= 0:
                raise ValueError(f"EnKF {field} RMSE did not improve at year {year} (change {delta})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    inputs = commands.add_parser("inputs")
    inputs.add_argument("source", type=Path)
    inputs.add_argument("case", type=Path)
    inputs.add_argument("algorithm", choices=("enkf", "letkf"))
    commands.add_parser("gate").add_argument("scores", type=Path)
    args = parser.parse_args()
    if args.action == "inputs":
        check_inputs(args.source, args.case, args.algorithm)
    else:
        check_improvement(json.loads(args.scores.read_text()))
        print("EnKF thickness and surface RMSE decreased at years 65 and 82.")


if __name__ == "__main__":
    main()
