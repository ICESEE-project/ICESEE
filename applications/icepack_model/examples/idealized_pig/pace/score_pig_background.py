"""Offline physical verification of the 48-member displaced-background experiment.

All arms within a seed share the same input draws and process noise. The
open-loop arm has zero prior drift. Skill thus includes the effect of
learning a drift from surveys. Melt is aligned to each saved geometry.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_background as study,
    prepare_pig_melt_experiment as paired,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_melt_fidelity import melt_fidelity
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_physical_metrics import (
    geometry, physical_metrics,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_melt_experiment import (
    EVENTS, FIELDS, LAYOUT, MEMBERS, NODES, STEPS, check_diagnostic, require,
    schedule_digest, sha256, validate_distributed_checkpoint,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_reforecast import (
    MELT, checkpoint, reference, verify_case,
)


def read_json(path):
    return json.loads(path.read_text())


def resolve_inputs(project, *, include_cells=False):
    baseline = project / "pig82-paired48-20261217"
    truth, digest, physical, first, maps = reference(baseline)
    path = baseline / "enkf/full/output/_mode3_state_history/reference_layout.h5"
    with h5py.File(path, "r") as src:
        for name in ("u", "v"):
            maps[name] = src["fields/"+name][:]
    for name in FIELDS:
        require(np.array_equal(maps[name], maps["s"]), "Expected collocated scalar PIG rows")
    fingerprint = first["shards"][0]["layout_fingerprint"]
    frozen = project / "pig82-enkf-spread125-truthfree-20261218"
    info = read_json(paired.checked(frozen/"provenance.json", paired.FROZEN["full"]))
    base = yaml.safe_load(paired.checked(frozen/"enkf/full/params.yaml",
                                         info["configuration_sha256"]["enkf"]).read_text())
    require({k: v["sha256"] for k, v in physical.items()} == info["physical_inputs"],
            "Model inputs differ from reference")
    for name, sha in info["physical_inputs"].items():
        paired.checked(frozen/"inputs"/name, sha)
    geo = geometry(frozen/"inputs/extended_beta1000yrs_compact_idx20000.h5", maps["s"], fingerprint,
                   include_cells=include_cells)
    return dict(truth=truth, digest=digest, physical=physical, first=first, maps=maps,
                fingerprint=fingerprint, frozen=frozen, baseline=baseline, base=base, geo=geo,
                depth=geo.pop("depth"), cells=geo.pop("cells", None), obs=info["observation_sha256"])


def at(root, year):
    if year == 0:
        return root/"output/_mode3_state_history/initial_condition/checkpoint_00000000"
    return checkpoint(root, year)


def verify_run(case, seed, arm, inputs, revision, shared, background_sd=10):
    """Verify solver, parameter files and physical inputs before reading the first state."""
    root = case/arm/"full"
    record = read_json(case/"provenance.json")
    variant = "moderate-rtpp" if shared else study.VARIANTS[background_sd]
    ranks = record["ranks"]
    require(record["study"] == {"seed": seed, "variant": variant}
            and record["source_commit"].startswith(revision)
            and record["kind"] == "full" and record["frozen_sha256"] == paired.FROZEN["full"]
            and ranks in ((16,) if shared else (16, 24)), "Inconsistent case identity")
    for name, expected in record["files"].items():
        paired.checked(case/name, expected)
    params = root/"params.yaml"
    expected = (paired.configure(inputs["base"], case, arm, False, seed, variant) if shared
                else study.configuration(inputs["base"], case, arm, seed, background_sd=background_sd))
    require(yaml.safe_load(params.read_text()) == expected, "Mismatch in matched controls")
    require(read_json(root/"run-pin.json") == dict(
        ranks=ranks, source_commit=record["source_commit"], params_sha256=sha256(params),
        inputs_sha256=sha256(case/"provenance.json")), "Invalid run pin")
    paired.checked(case/"observation-values-only.h5", inputs["obs"])
    for name, item in inputs["physical"].items():
        paired.checked(root/"idealized_pig/data"/name, item["sha256"])
    rid = read_json(at(root, 0)/"manifest.json")["run_id"]
    require(":external-observations-sha256:"+inputs["obs"] in rid
            and (":LETKF:" in rid) == (arm == "letkf")
            and (":forecast-means-v1" in rid) == (arm != "open")
            and not (root/"output/true_nurged_states.h5").exists(), "Unexpected observations or filter")
    if arm == "open":
        require(not any((root/"output/_analysis_diagnostics").glob("analysis_*.json")),
                "No-DA run has diagnostic updates")
    return root, rid


def load(root, year, rid, arm, inputs, *, events=EVENTS):
    path = at(root, year)
    manifest = validate_distributed_checkpoint(path, expected_run_id=rid, number_of_members=MEMBERS)
    meta = manifest["metadata"]
    analysis = arm != "open" and year in events
    count = 0 if arm == "open" else sum(y <= year for y in events)
    schedule = schedule_digest(82*STEPS, [] if arm == "open" else [y*STEPS-1 for y in events])
    require(meta["nt"] == 82*STEPS and meta["model_time"] == year and meta["next_step"] == year*STEPS
            and meta["completed_step"] == year*STEPS-1 and meta["did_analysis"] is analysis
            and meta["analysis_events_completed"] == count and meta["schedule_digest"] == schedule
            and meta.get("observation_rows", 0) == (NODES if analysis else 0),
            f"Unexpected analysis or time in {path}")
    require(manifest["layout_id"] == LAYOUT and manifest["blocks"] == [
        dict(name=k, global_size=NODES, global_offset=NODES*i) for i, k in enumerate(FIELDS)
    ], "Unexpected PIG layout")
    fields = {k: np.empty((NODES, MEMBERS), dtype="<f8") for k in FIELDS}
    for shard in manifest["shards"]:
        require(shard["layout_fingerprint"] == inputs["fingerprint"], "Mesh changed")
        with h5py.File(path/shard["file"], "r") as src:
            require(src.attrs["run_id"] == rid, "Foreign shard")
            for m in shard["member_ids"]:
                for name in FIELDS:
                    fields[name][:, m] = src[f"member_{m}/{name}"][:]
    if analysis:
        diag = read_json(root/f"output/_analysis_diagnostics/analysis_{year*STEPS-1:08d}.json")
        balanced = check_diagnostic(diag, year, rid, False)
        for name, data in fields.items():
            require(balanced[name]["owned_digests"] == [hashlib.sha256(data).hexdigest()],
                    f"Checkpoint disagrees with balanced {name} at {year}")
    require(fields["h"].min() >= 30-1e-8 and np.isfinite(fields[MELT]).all(), "Invalid physical fields")
    return {k: v[inputs["maps"][k]] for k, v in fields.items()}, meta, sha256(path/"manifest.json")


def background_hash(fields):
    return {k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in fields.items()}


def forecast_metrics(root, year, meta, rid, target, maps, no_da=None):
    """Check saved pre-update means against the unchanged ensemble at first survey."""
    path = root/f"output/_forecast_means/forecast_{year*STEPS-1:08d}.npz"
    require(sha256(path) == meta["forecast_means_sha256"], "Changed prior means")
    out = {}
    with np.load(path, allow_pickle=False) as data:
        require(data["run_id"].item() == rid and data["model_time"].item() == year,
                "Unmatched forecast time")
        for k, label in [("h", "h"), ("s", "s"), (MELT, "melt")]:
            values = data[k][maps[k]]
            require(np.isfinite(values).all(), "Invalid pre-update estimate")
            if no_da is not None:
                require(np.allclose(values, no_da[k], rtol=1e-11, atol=1e-10),
                        f"First {label} prior differs from the no-DA estimate")
            out["prior_"+label+"_rmse"] = float(np.sqrt(np.mean((values-target[k])**2)))
    return out


def metrics(fields, target, inputs, year):
    geo = inputs["geo"]
    result = physical_metrics(fields, target, **geo)
    if year < 82:
        mask = geo["margin"](target["s"]) < 0 if year else None
        result.update(melt_fidelity(fields[MELT], target[MELT], inputs["depth"],
                                    geo["coordinates"], floating=mask))
        result["melt_bias"] = float((fields[MELT].mean(axis=1)-target[MELT]).mean())
    return result


def verify_continuation(parent, child, parent_id, child_id):
    """Require an exact copy of the committed history up to the rejected survey."""
    record = read_json(child.parent/"parent.json")
    year = record["year"]
    require(parent_id == child_id and parent.parent.parent == Path(record["parent"])
            and 0 <= year < 82 and record["parent_pin"] == read_json(parent/"run-pin.json")
            and record["continuation_pin"] == read_json(child/"run-pin.json"),
            "Continuation identity changed")
    for y in range(year+1):
        original = sha256(at(parent, y)/"manifest.json")
        require(sha256(at(child, y)/"manifest.json") == original, f"Different checkpoint {y}")
    require(original == record["manifest"], "Unexpected parent checkpoint")
    rejected = parent/f"output/_analysis_rejections/analysis_{(year+1)*STEPS-1:08d}.json"
    prior = read_json(rejected)
    require(sha256(rejected) == record["rejection"] and prior["status"] == "rejected_uncommitted"
            and prior["run_id"] == parent_id and prior["model_time"] == year+1
            and not at(parent, year+1).exists(), "Unverified rejection")


def verified_cases(project, seed, which, revision, inputs, enkf_resume=None):
    cases = {}
    if which == "trend":
        case = project/f"pig82-rf-4338dbd-{seed}-trend"
        for alg in ("enkf", "letkf"):
            root = case/alg/"full"
            info, _, _ = verify_case(root, alg, inputs["digest"], inputs["physical"],
                                     inputs["baseline"], inputs["first"])
            require(info["seed"] == seed and info["noise_policy"] == "trend"
                    and info["source_commit"].startswith("4338dbd"), "Mismatched reforecast")
            cases[alg] = root, info["run_id"]
    else:
        shared = which == "shared"
        case = project/(f"pig82-long-75f7925-{seed}-moderate-rtpp" if shared else f"pig82-bg-{revision}-{seed}")
        if not shared:
            require(read_json(case/"provenance.json")["ranks"] in (16, 24), "Unexpected ranks")
        for arm in study.ARMS[1:] if shared else study.ARMS:
            cases[arm] = verify_run(case, seed, arm, inputs, "75f7925" if shared else revision,
                                    shared, 100 if which == "stress" else 10)
    if enkf_resume:
        require(which == "stress", "Expected a displaced 100 m case")
        child = project/f"pig82-bg-{enkf_resume}-{seed}"
        resumed = verify_run(child, seed, "enkf", inputs, enkf_resume, False, 100)
        verify_continuation(cases["enkf"][0], resumed[0], cases["enkf"][1], resumed[1])
        cases["enkf"] = resumed
    return cases


def run(project, seed, which, revision, years, enkf_resume=None):
    inputs = resolve_inputs(project)
    cases = verified_cases(project, seed, which, revision, inputs, enkf_resume)
    if which == "trend":
        years = [y for y in years if y > 65]
    with h5py.File(inputs["truth"]) as ref:
        state = ref["true_state"]
        require(state.shape == (NODES*5, 82*STEPS+1), "Invalid reference horizon")
        for year in years:
            target = {k: state[i*NODES:(i+1)*NODES, year*STEPS + int(k == MELT)]
                      for i, k in enumerate(FIELDS) if k != MELT or year < 82}
            signature, no_da, reference = None, None, None
            for arm, (root, rid) in cases.items():
                fields, meta, digest = load(root, year, rid, arm, inputs)
                if year < 15:
                    current = background_hash(fields)
                    require(signature is None or current == signature, f"Unmatched members at year {year}")
                    signature = current
                if year == 15 and arm == "open":
                    no_da = {k: x.mean(axis=1) for k, x in fields.items()}
                row = dict(seed=seed, experiment=which, arm=arm, year=year,
                           updates=meta["analysis_events_completed"], did_analysis=meta["did_analysis"],
                           manifest=digest, truth=inputs["digest"], observations=inputs["obs"])
                row.update(metrics(fields, target, inputs, year))
                if meta["did_analysis"]:
                    row.update(forecast_metrics(root, year, meta, rid, target, inputs["maps"], no_da))
                if arm == "open":
                    reference = row
                elif reference:
                    for name in ("h", "s", "u", "v", "speed", "velocity", "melt"):
                        key = name+"_rmse"
                        if reference.get(key, 0) > 0:
                            row[name+"_skill"] = 1. - row[key]/reference[key]
                print(seed, arm, year, row["h_rmse"], row.get("melt_rmse"), flush=True)
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, choices=study.SEEDS, required=True)
    parser.add_argument("--experiment", choices=("displaced", "shared", "trend", "stress"), default="displaced")
    parser.add_argument("--enkf-resume", help="Revision of the EnKF continuation, if any")
    parser.add_argument("--revision", help="Displaced solver commit (default current checkout)")
    parser.add_argument("--years", type=int, nargs="+", choices=range(83))
    args = parser.parse_args()
    rows = list(run(args.project.resolve(), args.seed, args.experiment,
                    args.revision or paired.revision(Path(__file__).resolve().parents[5])[:7],
                    sorted(set(args.years)) if args.years else range(83), args.enkf_resume))
    require(len(rows) > 0, "No matched data")
    with args.output.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(dict.fromkeys(k for row in rows for k in row)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
