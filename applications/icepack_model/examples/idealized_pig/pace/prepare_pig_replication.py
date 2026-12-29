"""Prespecified EnKF replication with new ensembles and a shared forecast per seed."""
import argparse
import json
from pathlib import Path

import yaml

if __package__:
    from . import prepare_pig_background as study
else:
    import prepare_pig_background as study

paired = study.paired
RANKS = 24
SEEDS = (307, 401)
POLICIES = ("parent", "replay", "defer")


def where(project, revision, seed, policy):
    return project/f"pig82-check-{revision}-{seed}-{policy}"


def configuration(base, case, seed, policy, checkpoint=None):
    if seed not in SEEDS or policy not in POLICIES or (policy == "parent") != (checkpoint is None):
        raise ValueError("Unexpected replication design")
    cfg = study.configuration(base, case, "enkf", seed, background_sd=100)
    opts = cfg["enkf-parameters"]
    opts["run_stop_time"] = 14. if policy == "parent" else 19.
    if checkpoint:
        opts.update(pig_first_melt_update=policy, pig_preanalysis_checkpoint=str(checkpoint))
    return cfg


def prepare(source, project, seed, policy):
    commit = paired.revision(source)
    revision = commit[:7]
    frozen = project/"pig82-enkf-spread125-truthfree-20261218"
    initial = json.loads(paired.checked(frozen/"provenance.json", paired.FROZEN["full"]).read_text())
    base = yaml.safe_load(paired.checked(frozen/"enkf/full/params.yaml",
                                         initial["configuration_sha256"]["enkf"]).read_text())
    case = where(project, revision, seed, policy)
    anchor, checkpoint = None, None
    if policy != "parent":
        parent = where(project, revision, seed, "parent")
        params = parent/"enkf/full/params.yaml"
        if yaml.safe_load(params.read_text()) != configuration(base, parent, seed, "parent"):
            raise ValueError("Changed initial conditions")
        checkpoint = parent/"enkf/full/output/_mode3_state_history/steps/checkpoint_00000279"
        path = checkpoint/"manifest.json"
        manifest = json.loads(path.read_text())
        m = manifest["metadata"]
        if not (m["next_step"] == 280 and m["model_time"] == 14 and not m["did_analysis"]
                and m["analysis_events_completed"] == 0 and m["Nens"] == 48):
            raise ValueError("Parent did not reach year 14")
        anchor = paired.digest(path)
    cfg = configuration(base, case, seed, policy, checkpoint)
    paired.prepare(source, case, frozen, False, study_seed=seed, variant="background-moderate-rtpp")
    path = case/"provenance.json"
    record = json.loads(path.read_text())
    del record["study"]
    record.update(ranks=RANKS, replication=dict(seed=seed, policy=policy, anchor=anchor))
    params = case/"enkf/full/params.yaml"
    params.write_text(yaml.safe_dump(cfg, sort_keys=False))
    record["files"][str(params.relative_to(case))] = paired.digest(params)
    if checkpoint:
        record["files"][str(checkpoint/"manifest.json")] = anchor
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("project", type=Path)
    p.add_argument("seed", type=int, choices=SEEDS)
    p.add_argument("policy", choices=POLICIES)
    a = p.parse_args()
    prepare(a.source.resolve(), a.project.resolve(), a.seed, a.policy)
