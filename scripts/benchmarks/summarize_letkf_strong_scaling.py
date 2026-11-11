"""Validate fixed-workload LETKF rank sweeps and calculate paper scaling metrics.

Run on PACE after all listed jobs finish::

    python summarize_letkf_strong_scaling.py --replay REPLAY \
        --output strong-scaling-summary.json RUN_DIR [RUN_DIR ...]

The summary keeps individual job times and state differences. A figure is
paper-ready only with three independent jobs at each of 1, 2, 4, and 8 ranks,
one benchmark revision and PACE partition, and numerical state agreement.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics

import h5py
import numpy as np


RANKS = (1, 2, 4, 8)
RTOL = 1e-10
ATOL = 1e-8


def _sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for slab in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(slab)
    return digest.hexdigest()


def _state_difference(reference: Path, candidate: Path, expected_shape: tuple[int, int]) -> dict:
    different = count = 0
    max_absolute = max_scaled = squared = 0.0
    within_tolerance = True
    with h5py.File(reference, "r") as left, h5py.File(candidate, "r") as right:
        a, b = left["analysis"], right["analysis"]
        if a.shape != expected_shape or b.shape != expected_shape:
            raise ValueError(f"analysis shape disagrees with replay: {candidate}")
        for start in range(0, expected_shape[0], 4096):
            x = np.asarray(a[start:start + 4096, :], dtype=np.float64)
            y = np.asarray(b[start:start + 4096, :], dtype=np.float64)
            if not np.isfinite(x).all() or not np.isfinite(y).all():
                raise ValueError(f"nonfinite analyzed state: {candidate}")
            delta = np.abs(x - y)
            count += x.size
            different += int(np.count_nonzero(x != y))
            max_absolute = max(max_absolute, float(np.max(delta, initial=0.0)))
            max_scaled = max(max_scaled, float(np.max(
                delta / np.maximum(np.abs(x), 1.0), initial=0.0)))
            squared += float(np.sum(delta * delta))
            within_tolerance &= bool(np.allclose(x, y, rtol=RTOL, atol=ATOL))
    return {
        "values_compared": count, "different_values": different,
        "max_absolute_difference": max_absolute,
        "max_scaled_difference": max_scaled,
        "scaled_denominator": "max(abs(one_rank_reference), 1)",
        "rms_difference": math.sqrt(squared / count),
        "exact": different == 0, "within_tolerance": within_tolerance,
    }


def summarize(replay: Path, run_dirs: list[Path]) -> dict:
    replay = replay.resolve()
    manifest = json.loads((replay / "manifest.json").read_text())
    if (manifest["format"] != "icesee-letkf-real-case-replay-v1" or
            _sha(replay / "replay.h5") != manifest["replay_hdf5_sha256"]):
        raise ValueError("invalid or changed replay dataset")
    case = manifest["case"]
    jobs = []
    for directory in run_dirs:
        directory = directory.resolve()
        if (directory / "exit-status").read_text().strip() != "0":
            raise ValueError(f"scaling job did not complete: {directory}")
        report = json.loads((directory / "result/report.json").read_text())
        if (report["format"] != "icesee-letkf-strong-scaling-run-v1" or
                report["case"] != case or
                report["replay_hdf5_sha256"] != manifest["replay_hdf5_sha256"] or
                int(report["nodes_per_field"]) != int(manifest["nodes_per_field"]) or
                int(report["members"]) != int(manifest["members"]) or
                report["fields"] != manifest["field_order"] or
                int(report["observation_rows"]) != int(manifest["observation_rows"]) or
                int(report["target_chunk_size"]) != int(manifest["target_chunk_size"]) or
                int(report["observation_chunk_size"]) != int(manifest["observation_chunk_size"]) or
                report["timed_scope"] != manifest["timed_scope"] or
                report["source_commit"] != manifest["source_commit"]):
            raise ValueError(f"scaling job changed the fixed workload: {directory}")
        ranks = int(report["ranks"])
        if ranks not in RANKS or int(report["spatial_ranks"]) != ranks or int(report["ensemble_groups"]) != 1:
            raise ValueError(f"unsupported scaling topology: {directory}")
        repetitions = [float(t) for t in report["repeat_slowest_rank_s"]]
        rank_times = report["repeat_rank_times_s"]
        if (not repetitions or len(rank_times) != len(repetitions) or
                any(len(row) != ranks for row in rank_times) or
                any(not math.isfinite(t) or t <= 0 for t in repetitions) or
                any(not math.isfinite(float(t)) or float(t) <= 0
                    for row in rank_times for t in row) or
                any(abs(max(row) - t) > 1e-6 for row, t in zip(rank_times, repetitions))):
            raise ValueError(f"invalid rank timing record: {directory}")
        analysis_file = directory / "result/analysis.h5"
        if _sha(analysis_file) != report["analysis_hdf5_sha256"]:
            raise ValueError(f"analyzed state hash changed: {directory}")
        peak_rss = [int(value) for value in report["rank_peak_rss_bytes"]]
        if len(peak_rss) != ranks or any(value <= 0 for value in peak_rss):
            raise ValueError(f"invalid per-rank RSS record: {directory}")
        slurm = report.get("slurm", {})
        jobs.append({
            "directory": str(directory),
            "job_id": slurm.get("SLURM_JOB_ID") or directory.name.rsplit("-", 1)[-1],
            "ranks": ranks, "source_commit": (directory / "source-commit.txt").read_text().strip(),
            "slurm": slurm, "rank_hosts": report.get("rank_hosts", []),
            "rank_cpu_models": report.get("rank_cpu_models", []),
            "repeat_slowest_rank_s": repetitions,
            "repetition_count": len(repetitions),
            "median_slowest_rank_s": statistics.median(repetitions),
            "max_rank_peak_rss_bytes": max(peak_rss),
            "analysis_hdf5_sha256": report["analysis_hdf5_sha256"],
            "analysis_file": str(analysis_file),
        })
    if not jobs:
        raise ValueError("no scaling jobs supplied")
    one_rank = next((job for job in jobs if job["ranks"] == 1), None)
    if one_rank is None:
        raise ValueError("one-rank state reference is required")
    shape = (int(manifest["nodes_per_field"]) * len(manifest["field_order"]),
             int(manifest["members"]))
    for job in jobs:
        job["state_parity"] = _state_difference(
            Path(one_rank["analysis_file"]), Path(job["analysis_file"]), shape)
    grouped = {ranks: [job for job in jobs if job["ranks"] == ranks] for ranks in RANKS}
    baseline = statistics.median(job["median_slowest_rank_s"] for job in grouped[1])
    scaling = {}
    for ranks in RANKS:
        group = grouped[ranks]
        if not group:
            continue
        elapsed = statistics.median(job["median_slowest_rank_s"] for job in group)
        scaling[str(ranks)] = {
            "independent_jobs": len(group),
            "median_of_job_median_slowest_rank_s": elapsed,
            "job_median_range_s": [min(job["median_slowest_rank_s"] for job in group),
                                   max(job["median_slowest_rank_s"] for job in group)],
            "speedup_vs_one_rank": baseline / elapsed,
            "parallel_efficiency": baseline / (ranks * elapsed),
            "rank_seconds": ranks * elapsed,
            "median_job_max_rank_peak_rss_bytes": statistics.median(
                job["max_rank_peak_rss_bytes"] for job in group),
        }
    source_commits = sorted({job["source_commit"] for job in jobs})
    partitions = sorted({job["slurm"].get("SLURM_JOB_PARTITION")
                         for job in jobs if job["slurm"].get("SLURM_JOB_PARTITION")})
    cpu_models = sorted({model for job in jobs for model in job["rank_cpu_models"]})
    placement_consistent = all(
        job["slurm"].get("SLURM_JOB_PARTITION") == "cpu-small"
        and job["slurm"].get("SLURM_JOB_NUM_NODES") == "1"
        and job["slurm"].get("SLURM_CPUS_PER_TASK") == "1"
        and len(job["rank_hosts"]) == job["ranks"]
        and len(set(job["rank_hosts"])) == 1
        and len(job["rank_cpu_models"]) == job["ranks"]
        and len(set(job["rank_cpu_models"])) == 1
        and job["repetition_count"] >= 2
        for job in jobs) and len(cpu_models) == 1
    allocations = {}
    for job in jobs:
        allocations.setdefault(job["job_id"], []).append(job)
    complete_sweeps = sorted(job_id for job_id, group in allocations.items()
                             if sorted(job["ranks"] for job in group) == list(RANKS)
                             and len({host for job in group for host in job["rank_hosts"]}) == 1)
    all_within_tolerance = all(job["state_parity"]["within_tolerance"] for job in jobs)
    ready = (all_within_tolerance and len(complete_sweeps) >= 3
             and len(complete_sweeps) == len(allocations)
             and len(source_commits) == 1 and placement_consistent)
    for job in jobs:
        del job["analysis_file"]
    return {
        "format": "icesee-letkf-strong-scaling-summary-v1", "case": case,
        "replay": str(replay), "replay_hdf5_sha256": manifest["replay_hdf5_sha256"],
        "fixed_workload": {key: manifest[key] for key in (
            "nodes_per_field", "field_order", "members", "observation_rows",
            "localization_radius_m", "target_chunk_size", "observation_chunk_size")},
        "timed_scope": manifest["timed_scope"],
        "state_tolerance": {"rtol": RTOL, "atol": ATOL},
        "state_reference_job": one_rank["job_id"],
        "all_within_tolerance": all_within_tolerance,
        "benchmark_source_commits": source_commits,
        "slurm_partitions": partitions,
        "cpu_models": cpu_models,
        "placement_consistent": placement_consistent,
        "complete_sweep_allocations": complete_sweeps,
        "paper_ready": ready,
        "paper_readiness_rule": "3 independent complete 1,2,4,8 sweeps on one cpu-small node per sweep; two repetitions per rank; one benchmark commit and CPU model; one bound CPU per rank; all analyses within tolerance",
        "scaling": scaling, "jobs": jobs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("preserving existing scaling summary")
    result = summarize(args.replay, args.runs)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"case": result["case"], "paper_ready": result["paper_ready"],
                      "all_within_tolerance": result["all_within_tolerance"],
                      "scaling": result["scaling"]}, indent=2))
