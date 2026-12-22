"""Verify replay fidelity and evaluate 48-member PIG predictive distributions."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_reforecast import (
    FIELDS, MEMBERS, MELT, NODES, POLICIES, SCORED, STEPS, YEARS,
    checkpoint, reference, require, sha256, validate_distributed_checkpoint, verify_case,
)


def distribution(values, target):
    """Empirical CRPS and central 90% interval using linear sample quantiles."""
    x = np.sort(values, axis=1)
    y = np.asarray(target)
    n = x.shape[1]
    if n < 2 or y.shape != (len(x),) or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Invalid ensemble or reference")
    # Half the mean over all ordered member-pair distances via sorted ranks.
    weights = (2*np.arange(n) + 1 - n) / n**2
    score = np.abs(x-y[:, None]).mean(axis=1) - (x-x[:, :1]) @ weights
    lo, hi = np.quantile(x, [.05, .95], axis=1)
    return dict(crps=float(score.mean()), coverage90=float(((lo <= y) & (y <= hi)).mean()),
                width90=float(np.mean(hi-lo)), constant_fraction=float((x[:, 0] == x[:, -1]).mean()))


def load(root, year, rid, manifest_hash=None):
    path = checkpoint(root, year)
    if manifest_hash:
        require(sha256(path / "manifest.json") == manifest_hash, "Checkpoint differs from score")
    manifest = validate_distributed_checkpoint(path, expected_run_id=rid, number_of_members=MEMBERS)
    meta = manifest["metadata"]
    require(meta["model_time"] == year and meta["analysis_events_completed"] == 26
            and meta["did_analysis"] == (year == 65), "Invalid forecast time")
    data = {name: np.empty((NODES, MEMBERS)) for name in FIELDS}
    for shard in manifest["shards"]:
        with h5py.File(path / shard["file"], "r") as src:
            for m in shard["member_ids"]:
                for field in FIELDS:
                    data[field][:, m] = src[f"member_{m}/{field}"][:]
    return data


def replay_check(a, b):
    result = {}
    for k in FIELDS:
        delta = np.abs(a[k]-b[k])
        require(np.isfinite(delta).all(), "Nonfinite replay")
        result[k] = float(delta.max())
    return result


def audit(project, revision, early, followup=None):
    baseline = project / "pig82-paired48-20261217"
    truth, digest, physical, first, maps = reference(baseline)
    rows = []
    with h5py.File(truth, "r") as ref:
        for seed in ([137] if early else [137, 211]):
            for alg in ("enkf", "letkf"):
                cases = {}
                policies = [followup] if followup else POLICIES[:3]
                for policy in (["replay"] if early else policies):
                    case = project / f"pig82-rf-{revision}-{seed}-{policy}"
                    child = case / alg / "full"
                    info, _, parent_id = verify_case(child, alg, digest, physical, baseline, first)
                    require(info["noise_policy"] == policy and info["seed"] == seed
                            and info["source_commit"].startswith(revision), "Mismatched forecast case")
                    scores = {}
                    if not early:
                        report = json.loads((case / "scores.json").read_text())
                        run = report["runs"][alg]
                        require(report["status"] == "passed" and report["truth_sha256"] == digest
                                and run["run_id"] == info["run_id"], "Invalid score identity")
                        scores = {r["year"]:r for r in run["results"]}
                    cases[policy] = child, info["run_id"], scores
                parent = Path(info["parent"])
                for year in ([66] if early else YEARS):
                    original = load(parent, year, parent_id)
                    for policy, (child, rid, scores) in cases.items():
                        state = load(child, year, rid, None if early else scores[year]["child"]["manifest_sha256"])
                        if policy == "replay":
                            check = replay_check(original, state)
                            print(f"{seed} {alg} year {year} maximum replay differences {check}", flush=True)
                        if early:
                            continue
                        for name in SCORED:
                            if name == MELT and year == 82:
                                continue
                            i = FIELDS.index(name)
                            target = ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS + int(name == MELT)]
                            values = state[name][maps[name]]
                            field = scores[year]["child"]["fields"][name]
                            measured = np.sqrt(np.mean((values.mean(axis=1)-target)**2))
                            require(np.isclose(measured, field["ensemble_mean_rmse"], rtol=1e-10, atol=1e-12),
                                    "Recomputed RMSE disagrees with score")
                            partition = scores[year]["child"].get("current_melt_partition", {})
                            rows.append(dict(seed=seed, filter=alg, policy=policy, year=year, field=name,
                                             rmse=measured, bias=field["ensemble_mean_bias"],
                                             spread=field["rms_member_sd"], ratio=field["spread_skill"],
                                             **distribution(values, target),
                                             mixed_nodes=partition.get("mixed_nodes") if name == MELT else None,
                                             wrong_nodes=partition.get("mismatch_nodes") if name == MELT else None,
                                             replay_max_abs=check[name] if policy=="replay" else None,
                                             manifest=scores[year]["child"]["manifest_sha256"]))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("revision")
    p.add_argument("output", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--early", action="store_true")
    mode.add_argument("--fitted", dest="followup", action="store_const", const="fitted")
    mode.add_argument("--trend", dest="followup", action="store_const", const="trend")
    args = p.parse_args()
    rows = audit(args.project.resolve(), args.revision, args.early, args.followup)
    if not args.early:
        require(len(rows) == (44 if args.followup else 132), "Incomplete study")
        with args.output.open("x", newline="") as dst:
            writer = csv.DictWriter(dst, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
