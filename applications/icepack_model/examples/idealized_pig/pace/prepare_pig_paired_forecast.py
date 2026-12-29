"""Fork final 10 m and 100 m analyses with a common, fixed forecast policy."""
import argparse
import json
from pathlib import Path

import yaml

if __package__:
    from . import prepare_pig_background as bg
else:
    import prepare_pig_background as bg

paired = bg.paired
FILTERS = ("enkf", "letkf")
RANKS = 12
STARTS = {10: "124ddcc", 100: "f1a8b98"}


def parent_case(project, sd, seed, arm):
    revision = "8a0bf7f" if (sd, seed, arm) == (100, 137, "enkf") else STARTS[sd]
    return project / f"pig82-bg-{revision}-{seed}"


def ranks(policy):
    return 48 if policy == "bounded_long" else RANKS


def model_policy(policy):
    return "bounded_surface" if policy == "bounded_long" else policy


def configuration(base, case, arm, seed, sd, checkpoint, policy):
    cfg = bg.configuration(base, case, arm, seed, background_sd=sd)
    cfg["enkf-parameters"].update(pig_reforecast_checkpoint=str(checkpoint), pig_forecast_noise=model_policy(policy))
    if policy in ("surface_band", "bounded_surface"):
        cfg["enkf-parameters"]["run_stop_time"] = 70.
    return cfg


def anchor(project, base, sd, seed, arm, expected):
    case = parent_case(project, sd, seed, arm)
    full = case/arm/"full"
    record = json.loads((case/"provenance.json").read_text())
    pin = json.loads((full/"run-pin.json").read_text())
    params = full/"params.yaml"
    if (record["study"] != dict(seed=seed, variant=bg.VARIANTS[sd])
            or not record["source_commit"].startswith(case.name.split("-")[2])
            or record["frozen_sha256"] != paired.FROZEN["full"] or record["ranks"] != 16
            or pin != dict(ranks=16, source_commit=record["source_commit"],
                           params_sha256=paired.digest(params), inputs_sha256=paired.digest(case/"provenance.json"))
            or yaml.safe_load(params.read_text()) != bg.configuration(base, case, arm, seed, background_sd=sd)):
        raise ValueError("Invalid final analysis provenance")
    for name, digest in record["files"].items():
        paired.checked(case/name, digest)
    path = full/"output/_mode3_state_history/steps/checkpoint_00001299"
    manifest = json.loads(paired.checked(path/"manifest.json", expected).read_text())
    m = manifest["metadata"]
    if not (m["model_time"] == 65 and m["next_step"] == 1300 and m["did_analysis"]
            and m["analysis_events_completed"] == 26 and m["Nens"] == 48
            and len(m["melt_amplitude_history"]) == 6):
        raise ValueError("Expected the final accepted survey and six amplitude estimates")
    return dict(checkpoint=str(path), manifest_sha256=expected, run_id=manifest["run_id"])


def prepare(source, project, case, sd, seed, policy):
    if sd not in STARTS or seed not in bg.SEEDS or policy not in ("replay", "trend", "bounded_surface", "bounded_long"):
        raise ValueError("Unsupported matched forecast")
    frozen = project/"pig82-enkf-spread125-truthfree-20261218"
    record = json.loads(paired.checked(frozen/"provenance.json", paired.FROZEN["full"]).read_text())
    base = yaml.safe_load(paired.checked(frozen/"enkf/full/params.yaml",
                                         record["configuration_sha256"]["enkf"]).read_text())
    hashes = json.loads(Path(__file__).with_name("paired_forecast_anchors.json").read_text())
    parents = {a: anchor(project, base, sd, seed, a, hashes[f"{sd}-{seed}-{a}"]) for a in FILTERS}
    if any(case == p or p in case.parents or case in p.parents
           for p in (parent_case(project, sd, seed, a) for a in FILTERS)):
        raise ValueError("Parent and child must be separate")
    paired.prepare(source, case, frozen, False, study_seed=seed, variant="moderate-rtpp")
    path = case/"provenance.json"
    record = json.loads(path.read_text())
    del record["study"]
    record.update(ranks=ranks(policy), paired_forecast=dict(sd=sd, seed=seed, policy=policy, parents=parents))
    for arm, item in parents.items():
        cfg = configuration(base, case, arm, seed, sd, item["checkpoint"], policy)
        params = case/arm/"full/params.yaml"
        params.write_text(yaml.safe_dump(cfg, sort_keys=False))
        record["files"][str(params.relative_to(case))] = paired.digest(params)
        record["files"][str(Path(item["checkpoint"])/"manifest.json")] = item["manifest_sha256"]
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "project", "case"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--sd", type=int, choices=STARTS, required=True)
    parser.add_argument("--seed", type=int, choices=bg.SEEDS, required=True)
    parser.add_argument("--policy", choices=("trend", "replay", "bounded_surface", "bounded_long"), required=True)
    args = parser.parse_args()
    prepare(args.source.resolve(), args.project.resolve(), args.case.resolve(), args.sd, args.seed, args.policy)
