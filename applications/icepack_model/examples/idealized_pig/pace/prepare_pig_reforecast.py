"""Start independent PIG forecast cases from verified year-65 analyses."""
import argparse
import json
from pathlib import Path

import yaml

if __package__:
    from . import prepare_pig_melt_experiment as paired
else:
    import prepare_pig_melt_experiment as paired


PARENTS = {
    "enkf": ("long-75f7925", "moderate-rtpp", "paired_enkf"),
    "letkf": ("float-ff7a13a", "flotation-rtpp", "candidate"),
}
# Archived offline score reports pin the parameter and year-65 manifest hashes.
SCORES = {
    ("enkf", 137): "2675c661943049433d3f6fea6ac27b73455f2c7f34b0e3cb14d6c4b264282a65",
    ("enkf", 211): "1a0ec2eb60317f14587af61338cf82b571ba8ebdb19a451a4f4aa04f28b847da",
    ("letkf", 137): "d1b1c458d792273103580f7adf7815ad5f73099cd12e9fc2145b9167a9046839",
    ("letkf", 211): "3358bfafbe5f34072e20f73809c5ccbd770010c8097e938b5023c55cb63d6a1c",
}
POLICIES = ("replay", "reduced", "stationary", "fitted", "trend")


def parent(project, seed, alg, base, original):
    tag, variant, key = PARENTS[alg]
    case = project / f"pig82-{tag}-{seed}-{variant}"
    root = case / alg / "full"
    report = json.loads(paired.checked(case / "scores-letkf.json", SCORES[alg, seed]).read_text())
    run = report["runs"][key]
    provenance = case / "provenance.json"
    record = json.loads(provenance.read_text())
    params = paired.checked(root / "params.yaml", run["params_sha256"])
    pin = json.loads((root / "run-pin.json").read_text())
    cfg = paired.configure(base, case, alg, False, seed, variant)
    if (record["study"] != dict(seed=seed, variant=variant)
            or record["frozen_sha256"] != paired.FROZEN["full"]
            or record["ranks"] != 16 or not record["source_commit"].startswith(tag.split("-")[1])
            or pin != dict(source_commit=record["source_commit"], ranks=16,
                           inputs_sha256=paired.digest(provenance), params_sha256=run["params_sha256"])
            or run["observation_sha256"] != original["observation_sha256"]
            or yaml.safe_load(params.read_text()) != cfg):
        raise ValueError(f"Parent identity or configuration mismatch in {case}")
    for name, sha in record["files"].items():
        paired.checked(case / name, sha)
    item, = (r[key] for r in report["results"] if r["year"] == 65)
    checkpoint = root / "output/_mode3_state_history/steps/checkpoint_00001299"
    manifest = json.loads(paired.checked(checkpoint / "manifest.json", item["manifest_sha256"]).read_text())
    meta = manifest["metadata"]
    if (manifest["run_id"] != run["run_id"] or meta["model_time"] != 65
            or meta["next_step"] != 1300 or not meta["did_analysis"]
            or meta["analysis_events_completed"] != 26):
        raise ValueError(f"Invalid year-65 state in {checkpoint}")
    return dict(checkpoint=str(checkpoint), run_id=run["run_id"],
                manifest_sha256=item["manifest_sha256"], scores_sha256=SCORES[alg, seed])


def prepare(source, case, project, seed, policy):
    if policy not in POLICIES or seed not in (137, 211):
        raise ValueError("Unsupported PIG reforecast")
    frozen = project / "pig82-enkf-spread125-truthfree-20261218"
    original = json.loads(paired.checked(frozen / "provenance.json", paired.FROZEN["full"]).read_text())
    base = yaml.safe_load(paired.checked(frozen / "enkf/full/params.yaml",
                                         original["configuration_sha256"]["enkf"]).read_text())
    parents = {alg: parent(project, seed, alg, base, original) for alg in PARENTS}
    if any(case in Path(p["checkpoint"]).parents or Path(p["checkpoint"]).parents[5] in case.parents
           for p in parents.values()):
        raise ValueError("Reforecast output overlaps a parent")
    paired.prepare(source, case, frozen, False, study_seed=seed, variant="moderate-rtpp")
    path = case / "provenance.json"
    record = json.loads(path.read_text())
    del record["study"]
    record["reforecast"] = dict(seed=seed, policy=policy, parents=parents)
    for alg, data in parents.items():
        cfg = paired.configure(base, case, alg, False, seed, PARENTS[alg][1])
        cfg["enkf-parameters"].update(pig_reforecast_checkpoint=data["checkpoint"],
                                      pig_forecast_noise=policy)
        name = f"{alg}/full/params.yaml"
        (case / name).write_text(yaml.safe_dump(cfg, sort_keys=False))
        record["files"][name] = paired.digest(case / name)
        # The existing preflight rechecks each file, including absolute parent paths.
        record["files"][str(Path(data["checkpoint"]) / "manifest.json")] = data["manifest_sha256"]
    path.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "case", "project"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--seed", type=int, choices=(137, 211), required=True)
    parser.add_argument("--policy", choices=POLICIES, required=True)
    args = parser.parse_args()
    prepare(args.source.resolve(), args.case.resolve(), args.project.resolve(), args.seed, args.policy)
