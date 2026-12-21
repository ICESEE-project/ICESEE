"""Offline, uniform-node scoring for the frozen 48-member 82-year PIG case.

Use --baseline <pig82-paired48-20261217> --candidate <case>/<filter>/full
--output <new.json>. Only this evaluator reads the synthetic truth. An interim
score requires all scheduled analyses through --through-year and a committed
checkpoint at that year. No simulation output is modified.
"""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    observation_file_sha256 as sha256,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.prepare_pig_melt_experiment import (
    FROZEN, VARIANTS, checked, configure, study_settings,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_melt_timing import partition_errors
from ICESEE.src.parallelization.analysis_diagnostics import STAGES
from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint
from ICESEE.src.parallelization.mode3_checkpointing import schedule_digest


NODES, MEMBERS, STEPS = 54123, 48, 20
FIELDS = ("h", "u", "v", "s", "basal_melt_field")
SCORED = ("h", "s", "basal_melt_field")
EVENTS = tuple(range(15, 66, 2))
LAYOUT = "icepack-idealized-pig-v1"
SCHEDULE = schedule_digest(82 * STEPS, [y * STEPS - 1 for y in EVENTS])


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_observations(path, reference):
    """The original file lacks times. Its executed diagnostics are checked separately."""
    with h5py.File(path, "r") as obs, h5py.File(reference, "r") as original:
        require(set(obs) == {"hu_obs", "R", "obs_index", "obs_t"}
                and obs.attrs["R_quantity"] == "standard_deviation"
                and obs.attrs["observation_operator"] == "identity_state_rows"
                and json.loads(obs.attrs["observed_fields"]) == ["s"]
                and json.loads(obs.attrs["observed_field_layout"]) == list(FIELDS),
                "unexpected external observation contract")
        require(np.array_equal(obs["obs_t"][:], EVENTS)
                and np.array_equal(obs["obs_index"][:], np.array(EVENTS) * STEPS),
                "observation schedule mismatch")
        for name in ("hu_obs", "R"):
            values = obs[name][:] if name == "hu_obs" else obs[name][:].T
            require(values.shape == (len(FIELDS) * NODES, len(EVENTS))
                    and obs[name].shape == original[name].shape, f"invalid {name} layout")
            s = slice(3 * NODES, 4 * NODES)
            expected = original[name][s, :] if name == "hu_obs" else original[name][:, s].T
            require(np.array_equal(values[s], expected) and np.isfinite(values[s]).all()
                    and (name != "R" or np.all(values[s] > 0)), f"surface {name} differs")
            require(np.isnan(values[:s.start]).all() and np.isnan(values[s.stop:]).all(),
                    f"{name} includes unobserved fields")


def check_diagnostic(record, year, run_id, baseline):
    require(record["run_id"] == run_id and record["number_of_members"] == MEMBERS
            and record["truth_available"] is baseline and record["timestep"] == year * STEPS - 1
            and record["model_time"] == year, f"wrong diagnostic identity at year {year}")
    for stage in STAGES:
        for field in FIELDS:
            item = record["stages"][stage][field]
            require(item["nonfinite_rows"] == 0 and item["rows"] == NODES
                    and np.isfinite([item["rms_member_sd"], item["member_min"], item["member_max"]]).all()
                    and (np.isfinite(item["mean_rmse"]) if baseline else item["mean_rmse"] is None),
                    f"invalid {stage} diagnostic for {field} at year {year}")
    return record["stages"]["balanced_analysis"]


def metrics(members, target):
    """Rows are nodes in truth order, columns are logical members."""
    require(np.isfinite(target).all() and np.isfinite(members).all(), "nonfinite scoring input")
    error = members.mean(axis=1) - target
    return dict(ensemble_mean_rmse=float(np.sqrt(np.mean(error**2))),
                ensemble_mean_bias=float(error.mean()),
                rms_member_sd=float(np.sqrt(members.var(axis=1, ddof=1).mean())),
                member_min=float(members.min()), member_max=float(members.max()))


def score_forecast(path, year, run_id, metadata, record, row_maps, targets, analysis_rmse):
    """Compare forecast and balanced analysis against the same field and time."""
    digest = sha256(path)
    require(digest == metadata.get("forecast_means_sha256") == record.get("forecast_means_sha256"),
            "uncommitted or changed forecast means")
    updates = {}
    with np.load(path, allow_pickle=False) as prior:
        require(prior["run_id"].item() == run_id and prior["timestep"].item() == year * STEPS - 1
                and prior["model_time"].item() == year, "wrong forecast identity")
        for name in SCORED:
            mean = prior[name]
            require(mean.shape == (NODES,) and np.isfinite(mean).all(), "invalid forecast mean")
            error = mean[row_maps[name]] - targets[name]
            before = float(np.sqrt(np.mean(error**2)))
            after = analysis_rmse[name]
            require(np.isfinite([before, after]).all(), "nonfinite update score")
            updates[name] = dict(forecast_rmse=before, analysis_rmse=after,
                                 reduction=before - after, skill=1 - after / before if before else None)
    return updates


def score_checkpoint(root, year, run_id, baseline, fingerprint, row_maps, target, current_melt=None):
    column = year * STEPS
    step = column - 1
    path = root / "output/_mode3_state_history/steps" / f"checkpoint_{step:08d}"
    manifest = validate_distributed_checkpoint(path, number_of_members=MEMBERS,
                                               expected_run_id=run_id, deep=True)
    meta = manifest["metadata"]
    analysis = year in EVENTS
    require(meta["model_time"] == year and meta["nt"] == 82 * STEPS
            and meta["completed_step"] == step and meta["next_step"] == column
            and meta["did_analysis"] is analysis and meta["schedule_digest"] == SCHEDULE
            and meta["observation_rows"] == (NODES if analysis else 0)
            and meta["analysis_events_completed"] == sum(y <= year for y in EVENTS),
            f"checkpoint time or analysis mismatch in {path}")
    blocks = [dict(name=name, global_size=NODES, global_offset=i * NODES)
              for i, name in enumerate(FIELDS)]
    require(manifest["layout_id"] == LAYOUT and manifest["blocks"] == blocks
            and all(s["layout_fingerprint"] == fingerprint for s in manifest["shards"]),
            f"native mesh or field order differs in {path}")
    diagnostic = None
    if analysis:
        report = root / "output/_analysis_diagnostics" / f"analysis_{step:08d}.json"
        record = json.loads(report.read_text())
        diagnostic = check_diagnostic(record, year, run_id, baseline)
    arrays = {name: np.empty((NODES, MEMBERS), dtype="<f8") for name in FIELDS}
    for shard in manifest["shards"]:
        with h5py.File(path / shard["file"], "r") as handle:
            require(handle.attrs["run_id"] == run_id, "foreign checkpoint shard")
            for member in shard["member_ids"]:
                for name, values in arrays.items():
                    dataset = handle[f"member_{member}/{name}"]
                    require(dataset.shape == (NODES,), "expected one model rank per member")
                    values[:, member] = dataset[:]
    results = {}
    for name, values in arrays.items():
        require(np.isfinite(values).all(), f"nonfinite {name} at year {year}")
        if diagnostic:
            require(diagnostic[name]["owned_digests"] == [hashlib.sha256(values).hexdigest()],
                    f"checkpoint disagrees with balanced {name} diagnostic at year {year}")
        if name in SCORED:
            results[name] = metrics(values[row_maps[name]], target[name])
            if baseline and diagnostic:
                require(abs(results[name]["ensemble_mean_rmse"] - diagnostic[name]["mean_rmse"]) < 1e-10,
                        f"baseline truth mapping mismatch for {name} at year {year}")
    require(results["h"]["member_min"] >= 30 - 1e-8, f"thickness floor violated in {path}")
    result = dict(manifest_sha256=sha256(path / "manifest.json"), did_analysis=analysis, fields=results)
    if not baseline and current_melt is not None:
        aligned = dict(target, basal_melt_field=current_melt)
        partition = partition_errors({k: arrays[k][row_maps[k]] for k in SCORED}, aligned)
        result["current_melt_partition"] = partition
    if analysis and ":forecast-means-v1" in run_id:
        require(not baseline and current_melt is not None, "missing contemporaneous melt target")
        rmse = {k: results[k]["ensemble_mean_rmse"] for k in SCORED}
        rmse["basal_melt_field"] = partition["melt_rmse"]
        result["updates"] = score_forecast(
            root / "output/_forecast_means" / f"forecast_{step:08d}.npz",
            year, run_id, meta, record, row_maps, aligned, rmse)
        result["forecast_means_sha256"] = meta["forecast_means_sha256"]
    return result


def verify_study(candidate, paired_enkf, study):
    """Rebuild both configurations from the same frozen EnKF parent."""
    case = candidate.resolve().parents[1]
    require(paired_enkf is not None and paired_enkf.resolve() == case / "enkf/full"
            and candidate.resolve() == case / "letkf/full", "study requires a paired case")
    manifest = case / "provenance.json"
    record = json.loads(manifest.read_text())
    require(record.get("study") == study and record["kind"] == "full",
            "study metadata mismatch")
    frozen = Path(record["frozen"])
    original = json.loads(checked(frozen / "provenance.json", FROZEN["full"]).read_text())
    parent = checked(frozen / "enkf/full/params.yaml", original["configuration_sha256"]["enkf"])
    base = yaml.safe_load(parent.read_text())
    checked(case / "observation-values-only.h5", original["observation_sha256"])
    for algorithm in ("enkf", "letkf"):
        root = case / algorithm / "full"
        pin = json.loads((root / "run-pin.json").read_text())
        params = root / "params.yaml"
        require(pin == dict(source_commit=record["source_commit"], ranks=record["ranks"],
                            inputs_sha256=sha256(manifest), params_sha256=sha256(params)),
                "study run pin mismatch")
        expected = configure(base, case, algorithm, False, study["seed"], study["variant"])
        require(yaml.safe_load(params.read_text()) == expected,
                f"{algorithm} parameters differ from the paired study")


def compare(candidate, baseline, through_year=82, paired_enkf=None, study_seed=None, variant="control"):
    require(15 <= through_year <= 82, "through-year must be between 15 and 82")
    study = study_settings(study_seed, variant)
    manifest = candidate.resolve().parents[1] / "provenance.json"
    if study is None and manifest.is_file():
        saved = json.loads(manifest.read_text()).get("study")
        if saved is not None:
            study = study_settings(saved["seed"], saved["variant"])
            require(study is not None, "missing paired study seed")
    if study:
        verify_study(candidate, paired_enkf, study)
    roots = {"baseline": baseline / "enkf/full", "candidate": candidate}
    if paired_enkf:
        roots["paired_enkf"] = paired_enkf
    base = roots["baseline"]
    pin = json.loads((base / "run-pin.json").read_text())
    source = baseline / "input-provenance.json"
    require(sha256(source) == pin["inputs_sha256"] and sha256(base / "params.yaml") == pin["params_sha256"],
            "baseline inputs or configuration changed")
    provenance = json.loads(source.read_text())
    base_cfg = yaml.safe_load((base / "params.yaml").read_text())
    options = base_cfg["enkf-parameters"]
    require(options["inflation_factor"] == 1.15 and options["filter_type"].lower() == "enkf",
            "expected the original EnKF control")
    ref = Path(options["reference_data_path"])
    truth, obs = ref / "true_nurged_states.h5", ref / "synthetic_obs.h5"
    for path in (truth, obs):
        require(sha256(path) == provenance["reference"][str(path)], f"reference changed at {path}")
    years = sorted({y for y in (*EVENTS, 70, 75, 80, 82, through_year) if y <= through_year})
    runs = {}
    settings = {}
    for label, root in roots.items():
        cfg = yaml.safe_load((root / "params.yaml").read_text())
        opt = settings[label] = cfg["enkf-parameters"]
        require(cfg["modeling-parameters"] == base_cfg["modeling-parameters"]
                and Path(opt["data_path"]).resolve() == (root / "output").resolve()
                and opt.get("analysis_enabled", True)
                and opt["filter_type"].lower() in ("enkf", "letkf")
                and opt["Nens"] == MEMBERS and opt["model_nprocs"] == 1
                and opt["execution_mode"] == 3 and opt["vec_inputs"] == list(FIELDS)
                and (study is not None or all(opt.get(k) == options.get(k) for k in ("base_seed", "seed")))
                and all(opt.get(k) == options.get(k) for k in
                        ("obs_start_time", "obs_max_time", "freq_obs",
                         "observed_params", "sig_obs", "forecast_recovery", "pig_max_thickness_projection")),
                f"{label} is incompatible with the frozen physical problem or observation schedule")
        for name, entry in provenance["physical_inputs"].items():
            require(sha256(root / "idealized_pig/data" / name) == entry["sha256"],
                    f"{label} physical input mismatch for {name}")
        diag = root / "output/_analysis_diagnostics"
        expected = {f"analysis_{y * STEPS - 1:08d}.json" for y in EVENTS if y <= through_year}
        actual = {p.name for p in diag.glob("analysis_*.json")
                  if through_year == 82 or int(p.stem.split("_")[-1]) < through_year * STEPS}
        require(expected == actual, f"{label} analysis schedule differs")
        run_id = json.loads((diag / min(expected)).read_text())["run_id"]
        require((":forecast-means-v1" in run_id) == bool(opt.get("pig_save_forecast_means")),
                "forecast mean capture disagrees with run identity")
        runs[label] = dict(run_id=run_id, filter=opt["filter_type"], root=str(root),
                           params_sha256=sha256(root / "params.yaml"))
        if label != "baseline":
            require(not any(opt.get(k) for k in ("reference_data_path", "reference_params_file",
                        "generate_true_state", "generate_synthetic_obs", "generate_nurged_state"))
                    and not (root / "output/true_nurged_states.h5").exists(), "unexpected truth input")
            external = Path(opt["observation_data_file"])
            check_observations(external, obs)
            digest = runs[label]["observation_sha256"] = sha256(external)
            require(f":external-observations-sha256:{digest}" in run_id, "observation hash mismatch")
            require((":LETKF:" in run_id) == (opt["filter_type"].lower() == "letkf"),
                    "run identity disagrees with configured filter")
    if paired_enkf:
        require(runs["candidate"]["filter"].lower() == "letkf"
                and runs["paired_enkf"]["filter"].lower() == "enkf", "wrong filter pairing")
        a, b = settings["candidate"], settings["paired_enkf"]
        keys = {k for k in a.keys() | b.keys() if k.startswith(("basal_melt_", "process_noise_"))}
        for key in keys | {"sig_Q", "length_scale", "random_field_method", "initial_perturbation_vars"}:
            require(a.get(key) == b.get(key), f"paired forcing differs in {key}")
        def first_forecast(root):
            path = root / "output/_analysis_diagnostics/analysis_00000299.json"
            fields = json.loads(path.read_text())["stages"]["forecast"]
            return {name: fields[name]["owned_digests"] for name in FIELDS}
        require(first_forecast(candidate) == first_forecast(paired_enkf),
                "paired filters have different pre-analysis forecasts")

    # The original plotting export records the canonical-row -> native-row permutation.
    # Identical native fingerprints allow all runs to use that same reference map.
    history = base / "output/_mode3_state_history"
    first = json.loads((history / "steps/checkpoint_00000299/manifest.json").read_text())
    fingerprint = first["shards"][0]["layout_fingerprint"]
    with h5py.File(history / "reference_layout.h5", "r") as layout:
        require(layout.attrs["run_id"] == runs["baseline"]["run_id"]
                and layout.attrs["layout_id"] == LAYOUT, "foreign baseline row map")
        maps = {name: layout[f"fields/{name}"][:] for name in SCORED}
        require(all(np.array_equal(np.sort(m), np.arange(NODES)) for m in maps.values()),
                "invalid baseline reference permutation")
    results = []
    with h5py.File(truth, "r") as source:
        state = source["true_state"]
        require(state.shape == (len(FIELDS) * NODES, 82 * STEPS + 1), "wrong truth dimensions")
        for year in years:
            target = {name: state[i * NODES:(i + 1) * NODES, year * STEPS]
                      for i, name in enumerate(FIELDS) if name in SCORED}
            # The frozen forcing saved at k+1 uses geometry at k. No sample follows year 82.
            current_melt = state[4 * NODES:5 * NODES, year * STEPS + 1] if year < 82 else None
            row = {"year": year}
            for label, root in roots.items():
                row[label] = score_checkpoint(root, year, runs[label]["run_id"], label == "baseline",
                                              fingerprint, maps, target, current_melt)
            row["rmse_change_vs_baseline"] = {
                field: row["candidate"]["fields"][field]["ensemble_mean_rmse"]
                - row["baseline"]["fields"][field]["ensemble_mean_rmse"] for field in SCORED}
            if study:
                row["rmse_change_vs_paired_enkf"] = {
                    field: row["candidate"]["fields"][field]["ensemble_mean_rmse"]
                    - row["paired_enkf"]["fields"][field]["ensemble_mean_rmse"] for field in SCORED}
            results.append(row)
            print(f"Verified year {year}, candidate minus baseline RMSE {row['rmse_change_vs_baseline']}",
                  flush=True)
    return dict(status="passed", through_year=through_year, full_horizon=through_year == 82,
                weighting="uniform nodes", truth_sha256=provenance["reference"][str(truth)],
                analysis_events_scored=sum(y <= through_year for y in EVENTS),
                runs=runs, results=results, **({"study": study} if study else {}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("candidate", "baseline", "output"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--paired-enkf", type=Path)
    parser.add_argument("--study-seed", type=int)
    parser.add_argument("--variant", choices=VARIANTS, default="control")
    parser.add_argument("--through-year", type=int, default=82)
    args = parser.parse_args()
    result = compare(args.candidate, args.baseline, args.through_year, args.paired_enkf,
                     args.study_seed, args.variant)
    data = json.dumps(result, allow_nan=False, sort_keys=True, indent=2)
    with args.output.open("x") as stream:
        stream.write(data + "\n")
    print(f"Verified synthetic comparison through year {args.through_year} in {args.output}")


if __name__ == "__main__":
    main()
