"""Check archived melt timing and partition errors by ensemble melt activity.

The fixed reference saves the forcing used over [k, k+1] at k+1. Native
depth-law outputs at k use the geometry at k. No simulation imports this file.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def partition_errors(fields, targets):
    """Partition total squared error by partial melt coverage and support mismatches."""
    active = fields["basal_melt_field"] > 0
    partial = active.any(axis=1) & ~active.all(axis=1)
    mismatch = ~partial & (active[:, 0] != (targets["basal_melt_field"] > 0))
    result = dict(nodes=len(active), mixed_nodes=int(partial.sum()), mismatch_nodes=int(mismatch.sum()))
    for key, values in fields.items():
        error = (values.mean(axis=1) - targets[key])**2
        total = float(error.sum())
        if not np.isfinite(total):
            raise ValueError("non-finite error")
        name = "melt" if key == "basal_melt_field" else key
        result[name + "_rmse"] = np.sqrt(error.mean())
        for label, mask in (("mixed", partial), ("mismatch", mismatch)):
            result[name + "_" + label + "_mse_fraction"] = float(error[mask].sum()) / total if total else None
    return result


def audit(storage, scores):
    report = json.loads(scores.read_text())
    if report["status"] != "passed" or not report["full_horizon"] or report["weighting"] != "uniform nodes":
        raise ValueError("expected verified full-horizon scores")
    path = storage / "pig82-fixed-reference-20261217/data/true_nurged_states.h5"
    if digest(path) != report["truth_sha256"]:
        raise ValueError("reference changed")
    baseline = storage / "pig82-paired48-20261217/enkf/full/output/_mode3_state_history"
    fields = dict(h=0, s=3, basal_melt_field=4)
    n = 54123
    with h5py.File(baseline / "reference_layout.h5") as layout:
        if layout.attrs["run_id"] != report["runs"]["baseline"]["run_id"]:
            raise ValueError("unexpected baseline layout")
        maps = {k: layout["fields/" + k][:] for k in fields}
    if not all(np.array_equal(np.sort(m), np.arange(n)) for m in maps.values()):
        raise ValueError("invalid reference permutation")
    with h5py.File(path) as f:
        truth = f["true_state"]
        melt = truth[4*n:5*n, :]
        if (truth.shape != (5*n, 1641) or not np.allclose(melt[:, 0], melt[:, 1], rtol=0, atol=1.e-10)
                or not np.allclose(melt[:, 1:].max(axis=0), 20+80*np.arange(1640)/1640)):
            raise ValueError("reference melt chronology differs from the fixed depth experiment")
        for row in report["results"]:
            year = row["year"]
            col = year * 20
            target = {k: truth[i*n:(i+1)*n, col] for k, i in fields.items()}
            for run in ("paired_enkf", "candidate"):
                meta = report["runs"][run]
                base = Path(meta["root"]).resolve()
                if storage not in base.parents:
                    raise ValueError("unrecognized run directory")
                step = base / "output/_mode3_state_history/steps" / f"checkpoint_{col-1:08d}"
                manifest = step / "manifest.json"
                if digest(manifest) != row[run]["manifest_sha256"]:
                    raise ValueError("changed checkpoint")
                m = json.loads(manifest.read_text())
                if (m["run_id"] != meta["run_id"] or m["metadata"]["model_time"] != year
                        or sorted(j for s in m["shards"] for j in s["member_ids"]) != list(range(48))):
                    raise ValueError("incorrect checkpoint identity")
                values = {k: np.empty((n, 48)) for k in fields}
                for shard in m["shards"]:
                    with h5py.File(step / shard["file"]) as src:
                        for j in shard["member_ids"]:
                            for k in fields:
                                values[k][:, j] = src[f"member_{j}/{k}"][:][maps[k]]
                saved = partition_errors(values, target)
                for k, label in zip(fields, ("h", "s", "melt")):
                    if not np.isclose(saved[label+"_rmse"], row[run]["fields"][k]["ensemble_mean_rmse"],
                                      rtol=1e-10, atol=1e-12):
                        raise ValueError("archived scores not reproduced")
                # There is no next forcing sample at the terminal time.
                current = partition_errors(values, dict(target, basal_melt_field=melt[:, col+1])) if col < 1640 else {}
                yield dict(filter=meta["filter"], year=year, saved_melt_rmse=saved["melt_rmse"],
                           **{k: current.get(k) for k in saved})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("storage", "scores", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    results = list(audit(args.storage.resolve(), args.scores))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
