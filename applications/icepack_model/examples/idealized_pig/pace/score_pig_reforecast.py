"""Score year-65 PIG reforecasts against each filter's own matched parent.

Only this offline evaluator reads truth. Melt uses the forcing corresponding
to the saved geometry. No such reference exists at the final step.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_melt_experiment import (
    FIELDS, LAYOUT, MEMBERS, NODES, SCORED, STEPS, require, score_checkpoint, sha256,
    validate_distributed_checkpoint,
)

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.prepare_pig_reforecast import (
    PARENTS, POLICIES, SCORES,
)

YEARS = (70, 75, 80, 82)
MELT = "basal_melt_field"


def checkpoint(root, year):
    return root / "output/_mode3_state_history/steps" / f"checkpoint_{year * STEPS - 1:08d}"


def reference(baseline):
    base = baseline / "enkf/full"
    pin = json.loads((base / "run-pin.json").read_text())
    provenance = baseline / "input-provenance.json"
    params = base / "params.yaml"
    require(sha256(provenance) == pin["inputs_sha256"] and sha256(params) == pin["params_sha256"],
            "changed baseline inputs")
    source = json.loads(provenance.read_text())
    opts = yaml.safe_load(params.read_text())["enkf-parameters"]
    truth = Path(opts["reference_data_path"]) / "true_nurged_states.h5"
    digest = sha256(truth)
    require(source["reference"][str(truth)] == digest, "changed truth")
    history = base / "output/_mode3_state_history"
    first = json.loads((checkpoint(base, 15) / "manifest.json").read_text())
    with h5py.File(history / "reference_layout.h5", "r") as layout:
        require(layout.attrs["run_id"] == first["run_id"] and layout.attrs["layout_id"] == LAYOUT,
                "foreign baseline layout")
        maps = {name: layout[f"fields/{name}"][:] for name in SCORED}
        require(all(np.array_equal(np.sort(m), np.arange(NODES)) for m in maps.values()),
                "invalid baseline permutation")
    return truth, digest, source["physical_inputs"], first, maps


def verify_case(child, alg, digest, physical, baseline, first):
    config = yaml.safe_load((child / "params.yaml").read_text())
    opts = config["enkf-parameters"]
    seed, policy = opts["base_seed"], opts["pig_forecast_noise"]
    require((alg, seed) in SCORES and policy in POLICIES,
            "unexpected seed or noise policy")
    start = Path(opts["pig_reforecast_checkpoint"]).resolve()
    parent = start.parents[3]
    require(start == checkpoint(parent, 65) and parent != child, "wrong parent checkpoint")
    report = parent.parents[1] / "scores-letkf.json"
    require(sha256(report) == SCORES[alg, seed], "foreign or modified paired report")
    archive = json.loads(report.read_text())
    key = PARENTS[alg][2]
    previous = archive["runs"][key]
    base = archive["runs"]["baseline"]
    require(archive["status"] == "passed" and archive["full_horizon"]
            and archive["truth_sha256"] == digest and archive["study"]["seed"] == seed
            and Path(base["root"]).resolve() == baseline / "enkf/full"
            and base["run_id"] == first["run_id"]
            and sha256(checkpoint(baseline / "enkf/full", 15) / "manifest.json")
            == archive["results"][0]["baseline"]["manifest_sha256"]
            and parent == Path(previous["root"]).resolve()
            and previous["filter"].lower() == alg and sha256(parent / "params.yaml") == previous["params_sha256"],
            "incompatible baseline or parent")
    manifest = child.parents[1] / "provenance.json"
    record = json.loads(manifest.read_text())
    pin = json.loads((child / "run-pin.json").read_text())
    require(pin == dict(source_commit=record["source_commit"], ranks=16, inputs_sha256=sha256(manifest),
                        params_sha256=sha256(child / "params.yaml"))
            and record["reforecast"]["seed"] == seed and record["reforecast"]["policy"] == policy
            and record["reforecast"]["parents"][alg]["checkpoint"] == str(start),
            "reforecast run pin or provenance mismatch")
    expected = yaml.safe_load((parent / "params.yaml").read_text())
    expected["enkf-parameters"].update({k: opts[k] for k in (
        "data_path", "observation_data_file", "pig_reforecast_checkpoint", "pig_forecast_noise")})
    require(config == expected and Path(opts["data_path"]).resolve() == child / "output"
            and sha256(Path(opts["observation_data_file"])) == previous["observation_sha256"]
            and not (child / "output/true_nurged_states.h5").exists()
            and not any((child / "output/_analysis_diagnostics").glob("analysis_*.json")),
            "unexpected reforecast inputs or analyses")
    for name, entry in physical.items():
        require(sha256(child / "idealized_pig/data" / name) == entry["sha256"], "changed model input")
    records = {r["year"]: r[key] for r in archive["results"]}
    anchor = records[65]["manifest_sha256"]
    require(sha256(start / "manifest.json") == anchor, "changed year-65 manifest")
    validate_distributed_checkpoint(start, number_of_members=MEMBERS, expected_run_id=previous["run_id"], deep=True)
    run_id = f'{previous["run_id"]}:reforecast-v1:{policy}:{anchor}'
    info = dict(source_commit=record["source_commit"], seed=seed, noise_policy=policy, run_id=run_id, parent=str(parent), child=str(child),
                parent_report_sha256=SCORES[alg, seed], parent_manifest_sha256=anchor,
                observation_sha256=previous["observation_sha256"], params_sha256=sha256(child / "params.yaml"))
    return info, records, previous["run_id"]


def summarize(results, side):
    """Equal date weights. Pool variances and MSEs before taking square roots."""
    summary = {}
    for name in SCORED:
        samples = [r[side]["fields"][name] for r in results if name in r[side]["fields"]]

        def rms(key):
            return float(np.sqrt(np.mean([s[key] ** 2 for s in samples])))

        rmse = rms("ensemble_mean_rmse")
        spread = rms("rms_member_sd")
        summary[name] = dict(dates=len(samples), ensemble_mean_rmse=rmse,
                             ensemble_mean_bias=float(np.mean([s["ensemble_mean_bias"] for s in samples])),
                             rms_member_sd=spread, spread_skill=spread / rmse if rmse else None)
        if name == MELT:
            for key in ("mixed_nodes", "mismatch_nodes"):
                summary[name]["mean_" + key] = float(np.mean([
                    r[side]["current_melt_partition"][key] for r in results if r["year"] < 82]))
    return summary


def compare(case, baseline):
    path, digest, physical, first, maps = reference(baseline)
    fingerprint = first["shards"][0]["layout_fingerprint"]
    runs = {}
    paired = set()
    with h5py.File(path, "r") as source:
        state = source["true_state"]
        require(state.shape == (len(FIELDS)*NODES, 82*STEPS+1), "wrong truth layout")
        for alg in ("enkf", "letkf"):
            child = case / alg / "full"
            info, records, parent_id = verify_case(child, alg, digest, physical, baseline, first)
            paired.add((info["seed"], info["noise_policy"], info["observation_sha256"]))
            require(len(paired) == 1, "unmatched seeds, noise policies or observations")
            rows = []
            for year in YEARS:
                manifest = json.loads((checkpoint(child, year) / "manifest.json").read_text())
                require(manifest["metadata"]["reforecast_parent_sha256"] == info["parent_manifest_sha256"],
                        "foreign reforecast anchor")
                target = {name: state[i*NODES:(i+1)*NODES, year*STEPS + int(name == MELT and year < 82)]
                          for i, name in enumerate(FIELDS) if name in SCORED}
                row = dict(year=year)
                for side, root, rid in (("parent", Path(info["parent"]), parent_id), ("child", child, info["run_id"])):
                    result = score_checkpoint(root, year, rid, False, fingerprint, maps, target,
                                              target[MELT] if year < 82 else None)
                    if year == 82:
                        del result["fields"][MELT]
                    for field in result["fields"].values():
                        error = field["ensemble_mean_rmse"]
                        field["spread_skill"] = field["rms_member_sd"] / error if error else None
                    row[side] = result
                saved = records[year]
                require(row["parent"]["manifest_sha256"] == saved["manifest_sha256"], "changed parent forecast")
                for name, field in row["parent"]["fields"].items():
                    expected = (saved["current_melt_partition"]["melt_rmse"] if name == MELT
                                else saved["fields"][name]["ensemble_mean_rmse"])
                    require(np.isclose(field["ensemble_mean_rmse"], expected, rtol=1e-10, atol=1e-12),
                            "parent score differs from the archive")
                rows.append(row)
            aggregate = {side: summarize(rows, side) for side in ("parent", "child")}
            change = {k: aggregate["child"][k]["ensemble_mean_rmse"] -
                      aggregate["parent"][k]["ensemble_mean_rmse"] for k in SCORED}
            runs[alg] = dict(**info, results=rows, aggregate=aggregate, rmse_change=change)
    return dict(status="passed", truth_sha256=digest, runs=runs, weighting="uniform nodes and dates",
                melt_timing="aligned through year 80 only")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("case", "baseline", "output"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    data = json.dumps(compare(args.case.resolve(), args.baseline.resolve()), allow_nan=False, indent=2)
    with args.output.open("x") as stream:
        stream.write(data + "\n")
