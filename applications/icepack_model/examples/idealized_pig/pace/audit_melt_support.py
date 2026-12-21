"""Offline attribution of time-aligned melt error in the 48-member PIG study.

Run in the PIG Icepack environment with the example on PYTHONPATH. Supply
the project directory, the directory containing paired-<seed>-17447366.json,
and a fresh output CSV. Reference fields never enter the simulation.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

MELT = "basal_melt_field"
NODES = 54123


def rms(x):
    return float(np.sqrt(np.mean(x**2)))


def attribute(melt, target, profile, margin):
    """Hold either amplitude or melt activity at its reference value.

    The two counterfactual RMSEs need not add to the measured RMSE. The
    ensemble may have correlated amplitude and mask errors.
    """
    amplitudes = melt.max(axis=0)
    maximum = target.max()
    active = melt > 0
    observed = target > 0
    if (not np.isfinite(margin).all() or np.any(amplitudes <= 0) or maximum <= 0
            or not np.allclose(melt, profile[:, None]*active*amplitudes, rtol=0, atol=1e-7)
            or not np.allclose(target, profile*observed*maximum, rtol=0, atol=1e-7)):
        raise ValueError("Unverified fixed-depth amplitude or activity")
    mixed = active.any(axis=1) & ~active.all(axis=1)
    probability = active.mean(axis=1)
    error = (melt.mean(axis=1) - target)**2
    total = error.sum()
    if total <= 0:
        raise ValueError("Cannot partition zero squared error")

    def share(mask):
        return float(error[mask].sum()/total)

    result = dict(truth_amplitude=maximum, mean_amplitude=amplitudes.mean(),
                  amplitude_sd=amplitudes.std(ddof=1), mixed_nodes=int(mixed.sum()),
                  mixed_error_fraction=share(mixed),
                  error_on_inactive_truth_fraction=share(~observed),
                  error_on_full_depth_fraction=share(profile >= 1-1e-10),
                  actual_rmse=np.sqrt(error.mean()),
                  activity_only_rmse=maximum*rms(profile*(probability-observed)),
                  amplitude_only_rmse=rms(profile*observed*(amplitudes.mean()-maximum)))
    for cm in (10, 25, 50, 100):
        near = (profile > 0) & (np.abs(margin) <= cm/100)
        result[f"nodes_within_{cm}cm"] = int(near.sum())
        result[f"error_within_{cm}cm"] = share(near)
    return result


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def geometry(case):
    import firedrake as fd
    import icepack
    import modelfunc as mf
    initial = case / "inputs/extended_beta1000yrs_compact_idx20000.h5"
    with fd.CheckpointFile(str(initial), "r", comm=fd.COMM_SELF) as src:
        mesh = src.load_mesh()
        bed, h, s = [src.load_function(mesh, name) for name in ("bed", "thickness", "surface")]
    Q = fd.FunctionSpace(mesh, "CG", 1)
    coords = np.column_stack([fd.Function(Q).interpolate(c).dat.data_ro.copy()
                              for c in fd.SpatialCoordinate(mesh)])
    encoded = np.ascontiguousarray(np.round(coords, 3), dtype=np.float64)
    sha = hashlib.sha256(encoded.tobytes())
    sha.update(str(encoded.shape).encode())
    fingerprint = "coords-sha256:" + sha.hexdigest()[:32]
    profile = np.clip((h.dat.data_ro-s.dat.data_ro-450.)/50., 0., 1.)
    zf = mf.flotationHeight(bed, Q)
    surface = fd.Function(Q)

    def margin(values):
        surface.dat.data[:] = values
        # Same smoothed field and -1 m threshold as modelfunc/flotationMask.py.
        smooth = mf.firedrakeSmooth(icepack.interpolate(surface-zf, Q), alpha=100)
        return smooth.dat.data_ro.copy()+1.

    return fingerprint, profile, margin


def read_run(meta, item, year, fingerprint):
    root = Path(meta["root"]) / "output"
    step = year*20-1
    directory = root / "_mode3_state_history/steps" / f"checkpoint_{step:08d}"
    file = directory / "manifest.json"
    if digest(file) != item["manifest_sha256"]:
        raise ValueError("Manifest changed")
    m = json.loads(file.read_text())
    diag = json.loads((root / f"_analysis_diagnostics/analysis_{step:08d}.json").read_text())
    if (m["run_id"] != diag["run_id"] or m["run_id"] != meta["run_id"]
            or diag["truth_available"] or diag["model_time"] != year
            or m["metadata"]["model_time"] != year or not m["metadata"]["did_analysis"]
            or sorted(j for sh in m["shards"] for j in sh["member_ids"]) != list(range(48))):
        raise ValueError("Inconsistent checkpoint")
    fields = {k: np.empty((NODES, 48), dtype="<f8") for k in ("h", "s", MELT)}
    for shard in m["shards"]:
        if shard["layout_fingerprint"] != fingerprint:
            raise ValueError("Inconsistent coordinate order")
        with h5py.File(directory / shard["file"]) as src:
            for j in shard["member_ids"]:
                for k, values in fields.items():
                    values[:, j] = src[f"member_{j}/{k}"][:]
    for k, field in fields.items():
        if [hashlib.sha256(field).hexdigest()] != diag["stages"]["balanced_analysis"][k]["owned_digests"]:
            raise ValueError("Analysis values changed")
    return fields, diag


def audit(storage, reports):
    sources = {seed: json.loads((reports/f"paired-{seed}-17447366.json").read_text())
               for seed in (137, 211)}
    path = storage / "pig82-fixed-reference-20261217/data/true_nurged_states.h5"
    truth_sha = digest(path)
    obs = set()
    for seed, source in sources.items():
        if (source["status"] != "passed" or source["truth_sha256"] != truth_sha
                or source["study"] != dict(seed=seed, variant="moderate-rtpp")
                or [r["year"] for r in source["results"]] != list(range(15, 66, 2))):
            raise ValueError("Unexpected score provenance")
        obs.update(source["runs"][key]["observation_sha256"] for key in ("paired_enkf", "candidate"))
    if len(obs) != 1:
        raise ValueError("Inconsistent observations")
    case = storage / "pig82-long-75f7925-137-moderate-rtpp"
    fingerprint, profile, margin = geometry(case)
    layout = storage / "pig82-paired48-20261217/enkf/full/output/_mode3_state_history/reference_layout.h5"
    with h5py.File(layout) as f:
        if any(f.attrs["run_id"] != a["runs"]["baseline"]["run_id"] for a in sources.values()):
            raise ValueError("Wrong reference layout")
        maps = {k: f["fields/"+k][:] for k in ("s", MELT)}
        if not all(np.array_equal(np.sort(v), np.arange(NODES)) for v in maps.values()):
            raise ValueError("Invalid reference permutation")
    with h5py.File(path) as f:
        state = f["true_state"]
        for i, year in enumerate(range(15, 66, 2)):
            col = year*20
            surface, target = np.empty(NODES), np.empty(NODES)
            surface[maps["s"]] = state[3*NODES:4*NODES, col]
            target[maps[MELT]] = state[4*NODES:5*NODES, col+1]
            gap = margin(surface)
            if not np.array_equal((gap < 0) & (profile > 0), target > 0):
                raise ValueError(f"Reference flotation test failed for year {year}")
            for seed, report in sources.items():
                for run in ("paired_enkf", "candidate"):
                    meta = report["runs"][run]
                    item = report["results"][i][run]
                    fields, diag = read_run(meta, item, year, fingerprint)
                    result = attribute(fields[MELT], target, profile, gap)
                    if not np.isclose(result["actual_rmse"], item["updates"][MELT]["analysis_rmse"],
                                      rtol=1e-10, atol=1e-12):
                        raise ValueError("Scoring discrepancy")
                    if year == 53:
                        for j in range(48):
                            predicted = (margin(fields["s"][:, j]) < 0) & (profile > 0)
                            if not np.array_equal(predicted, fields[MELT][:, j] > 0):
                                raise ValueError(f"Member mask discrepancy for {seed}, {run}, {j}")
                    active = fields[MELT] > 0
                    mixed = active.any(axis=1) & ~active.all(axis=1)
                    for name, values in fields.items():
                        v = values.var(axis=1, ddof=1)
                        result[name+"_mixed_variance_fraction"] = v[mixed].sum()/v.sum()
                        for stage, stats in diag["stages"].items():
                            result[name+"_"+stage+"_sd"] = stats[name]["rms_member_sd"]
                    yield dict(seed=seed, filter=meta["filter"], year=year, **result)
            print("Checked year", year, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("storage", "reports", "output"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    rows = list(audit(a.storage.resolve(), a.reports))
    with a.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
