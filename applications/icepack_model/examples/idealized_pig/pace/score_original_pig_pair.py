"""Recover committed analyses from the original 48-member PIG pair on PACE."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_melt_experiment import (
    FIELDS, LAYOUT, NODES, SCORED, STEPS, require, score_checkpoint, sha256,
)


def score_original(case, archive):
    """Use the original reference map and cross-check the archived EnKF scores."""
    original = json.loads(archive.read_text())
    inputs = case / "input-provenance.json"
    common = json.loads((case / "shared-run-pin.json").read_text())
    require(common["inputs_sha256"] == sha256(inputs) and common["ranks"] == 16,
            "wrong input provenance")
    jobs = json.loads((case / "submissions.json").read_text())["full_jobs"]
    require(jobs == {"enkf": "17260170", "letkf": "17260171"}, "unexpected original jobs")
    roots = {key: case / key / "full" for key in jobs}
    forecast, runs, configs = {}, {}, {}
    for key, root in roots.items():
        params = root / "params.yaml"
        pin = json.loads((root / "run-pin.json").read_text())
        require(pin == dict(common, params_sha256=sha256(params)), "configuration changed")
        opts = configs[key] = yaml.safe_load(params.read_text())["enkf-parameters"]
        require(opts["filter_type"].lower() == key and opts["Nens"] == 48
                and opts["basal_melt_forecast"] == "estimated_field", "wrong original run")
        report = json.loads((root / "output/_analysis_diagnostics/analysis_00000299.json").read_text())
        forecast[key] = {n: report["stages"]["forecast"][n]["owned_digests"] for n in FIELDS}
        runs[key] = dict(run_id=report["run_id"], params_sha256=pin["params_sha256"], job=jobs[key])
    require(forecast["enkf"] == forecast["letkf"], "different first forecasts")
    require(all(configs["enkf"][key] == configs["letkf"][key]
                for key in ("reference_data_path", "base_seed", "seed", "inflation_factor")),
            "different experiment inputs")
    require(configs["letkf"]["localization_radius"] == 50000., "expected 50 km LETKF")
    reference = Path(configs["enkf"]["reference_data_path"])
    truth = reference / "true_nurged_states.h5"
    obs = reference / "synthetic_obs.h5"
    hashes = json.loads(inputs.read_text())["reference"]
    require(sha256(truth) == hashes[str(truth)] == original["truth_sha256"]
            and sha256(obs) == hashes[str(obs)], "changed reference files")
    history = roots["enkf"] / "output/_mode3_state_history"
    steps = roots["letkf"] / "output/_mode3_state_history/steps"
    require(max(p.name for p in steps.glob("checkpoint_*") if (p / "manifest.json").is_file())
            == "checkpoint_00000738", "unexpected LETKF stopping time")
    first = json.loads((history / "steps/checkpoint_00000299/manifest.json").read_text())
    fingerprint = first["shards"][0]["layout_fingerprint"]
    with h5py.File(history / "reference_layout.h5", "r") as layout:
        require(layout.attrs["run_id"] == runs["enkf"]["run_id"]
                and layout.attrs["layout_id"] == LAYOUT, "foreign baseline row map")
        maps = {name: layout[f"fields/{name}"][:] for name in SCORED}
        require(all(np.array_equal(np.sort(m), np.arange(NODES)) for m in maps.values()),
                "invalid reference permutation")
    rows = []
    with h5py.File(truth, "r") as source:
        for year in range(15, 36, 2):
            target = {name: source["true_state"][i*NODES:(i+1)*NODES, year*STEPS]
                      for i, name in enumerate(FIELDS) if name in SCORED}
            old = next(row["baseline"] for row in original["results"] if row["year"] == year)
            for key, root in roots.items():
                entry = score_checkpoint(root, year, runs[key]["run_id"], True, fingerprint, maps, target)
                if key == "enkf":
                    require(entry == old, f"original EnKF score changed at {year}")
                else:
                    rows.append(dict(year=year, **entry))
    return dict(status="verified_partial", runs=runs, source_commit=common["source_commit"],
                weighting="uniform nodes", truth_sha256=hashes[str(truth)],
                synthetic_observations_sha256=hashes[str(obs)], first_forecast_matched=True,
                last_analysis_year=35, rejected_year=37, radius_km=50, results=rows)


def write_diagnostics(case, report, archive, path):
    """Retain pre-update errors and confirm the analysis against the offline scores."""
    rows = []
    baseline = json.loads(archive.read_text())["results"]
    for key, scores in (("enkf", [r["baseline"] for r in baseline if r["baseline"]["did_analysis"]]),
                        ("letkf", report["results"])):
        folder = case / key / "full/output/_analysis_diagnostics"
        files = sorted(folder.glob("analysis_*.json"))
        require(len(files) == len(scores), "unexpected number of accepted analyses")
        for i, (file, entry) in enumerate(zip(files, scores)):
            event = json.loads(file.read_text())
            year = 15 + 2*i
            require(event["run_id"] == report["runs"][key]["run_id"] and event["truth_available"]
                    and event["model_time"] == year and event["timestep"] == year*STEPS - 1
                    and event["number_of_members"] == 48, "unexpected original analysis")
            for field in SCORED:
                values = []
                for stage in ("forecast", "balanced_analysis"):
                    data = event["stages"][stage][field]
                    require(data["nonfinite_rows"] == 0 and data["rows"] == NODES,
                            "missing or invalid original nodes")
                    values.extend((data["mean_rmse"], data["rms_member_sd"]))
                verified = entry["fields"][field]
                require(np.isfinite(values).all() and np.allclose(
                    values[2:], [verified["ensemble_mean_rmse"], verified["rms_member_sd"]],
                    rtol=1e-10, atol=1e-12), "unverified original analysis")
                rows.append([key, year, field, *values, sha256(file)])
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["filter", "year", "field", "prior_rmse", "prior_rms_sd",
                         "analysis_rmse", "analysis_rms_sd", "diagnostic_sha256"])
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--diagnostics", type=Path)
    args = parser.parse_args()
    report = score_original(args.case, args.archive)
    with args.output.open("x") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
    if args.diagnostics:
        write_diagnostics(args.case, report, args.archive, args.diagnostics)
