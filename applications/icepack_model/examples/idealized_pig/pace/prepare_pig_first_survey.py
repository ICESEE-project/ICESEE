"""Restart a displaced PIG experiment at year 14, preserving all earlier inputs."""
import argparse
import csv
import json
from pathlib import Path

import yaml

if __package__:
    from . import prepare_pig_paired_forecast as study
else:
    import prepare_pig_paired_forecast as study

paired = study.paired
RANKS = 16


def configuration(base, case, sd, seed, arm, checkpoint, policy):
    if policy not in ("replay", "defer"):
        raise ValueError("Unknown first-survey policy")
    cfg = study.bg.configuration(base, case, arm, seed, background_sd=sd)
    cfg["enkf-parameters"].update(pig_preanalysis_checkpoint=str(checkpoint),
                                  pig_first_melt_update=policy,
                                  run_stop_time=17. if policy == "replay" else 25.)
    return cfg


def parent(source, project, base, sd, seed, arm):
    archive = source/"docs/paper/evidence/pig-background-physics.csv"
    experiment = "stress" if sd == 100 else "displaced"
    # Only checkpoint identifiers enter preparation. Model inputs are unchanged.
    with archive.open() as stream:
        pins = {int(r["year"]): r["manifest"] for r in csv.DictReader(stream)
                if r["experiment"] == experiment and int(r["seed"]) == seed and r["arm"] == arm}
    case = study.parent_case(project, sd, seed, arm)
    root = case/arm/"full"
    record = json.loads((case/"provenance.json").read_text())
    cfg = study.bg.configuration(base, case, arm, seed, background_sd=sd)
    if (yaml.safe_load((root/"params.yaml").read_text()) != cfg
            or not record["source_commit"].startswith(case.name.split("-")[2])
            or record["ranks"] != RANKS or record["frozen_sha256"] != paired.FROZEN["full"]):
        raise ValueError("Parent controls differ")
    checkpoint = root/"output/_mode3_state_history/steps/checkpoint_00000279"
    manifest = json.loads(paired.checked(checkpoint/"manifest.json", pins[14]).read_text())
    m = manifest["metadata"]
    if not (m["model_time"] == 14 and m["next_step"] == 280 and m["Nens"] == 48
            and m["analysis_events_completed"] == 0 and not m["did_analysis"]):
        raise ValueError("Invalid year-14 checkpoint")
    return dict(checkpoint=str(checkpoint), manifest_sha256=pins[14], run_id=manifest["run_id"])


def prepare(source, project, case, sd, seed, policy):
    frozen = project/"pig82-enkf-spread125-truthfree-20261218"
    original = json.loads(paired.checked(frozen/"provenance.json", paired.FROZEN["full"]).read_text())
    base = yaml.safe_load(paired.checked(frozen/"enkf/full/params.yaml",
                                         original["configuration_sha256"]["enkf"]).read_text())
    anchors = {a: parent(source, project, base, sd, seed, a) for a in study.FILTERS}
    if case.parent != project or case.exists():
        raise ValueError("A new case in the project directory is required")
    paired.prepare(source, case, frozen, False, study_seed=seed, variant="moderate-rtpp")
    path = case/"provenance.json"
    record = json.loads(path.read_text())
    del record["study"]
    record.update(ranks=RANKS, first_survey=dict(sd=sd, seed=seed, policy=policy, parents=anchors))
    for arm, item in anchors.items():
        params = case/arm/"full/params.yaml"
        cfg = configuration(base, case, sd, seed, arm, item["checkpoint"], policy)
        params.write_text(yaml.safe_dump(cfg, sort_keys=False))
        record["files"][str(params.relative_to(case))] = paired.digest(params)
        record["files"][str(Path(item["checkpoint"])/"manifest.json")] = item["manifest_sha256"]
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "project", "case"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--sd", type=int, choices=study.STARTS, required=True)
    p.add_argument("--seed", type=int, choices=study.bg.SEEDS, required=True)
    p.add_argument("--policy", choices=("defer", "replay"), required=True)
    a = p.parse_args()
    prepare(a.source.resolve(), a.project.resolve(), a.case.resolve(), a.sd, a.seed, a.policy)
