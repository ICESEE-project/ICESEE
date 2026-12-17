"""Create the paper's LETKF analysis-only strong-scaling figure and data table.

Both input summaries must have passed the fixed-workload, placement and
numerical-parity gates in summarize_letkf_strong_scaling.py. Outputs are SVG,
PDF, PNG and CSV at the requested prefix.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


RANKS = (1, 2, 4, 8)


def _load(path: Path, case: str) -> dict:
    record = json.loads(path.read_text())
    if (record["format"] != "icesee-letkf-strong-scaling-summary-v1" or
            record["case"] != case or not record["paper_ready"] or
            not record["all_within_tolerance"] or
            sorted(int(rank) for rank in record["scaling"]) != list(RANKS)):
        raise ValueError(f"paper scaling/parity gates do not pass: {path}")
    return record


def create(pig: dict, issm: dict, output_prefix: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5,
        "axes.titlesize": 9.5, "axes.labelsize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "pdf.fonttype": 42,
        "svg.fonttype": "none", "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.0), sharex="col",
                             height_ratios=(1.2, 1.0), constrained_layout=True)
    table = []
    for col, (case, title, record, color) in enumerate((
        ("pig", "Icepack / Pine Island Glacier", pig, "#007F86"),
        ("issm", "ISSM / ISMIP-Choi", issm, "#7551A8"),
    )):
        rows = [record["scaling"][str(rank)] for rank in RANKS]
        ranks = np.asarray(RANKS, dtype=float)
        time = np.asarray([row["median_of_job_median_slowest_rank_s"] for row in rows])
        low = np.asarray([row["job_median_range_s"][0] for row in rows])
        high = np.asarray([row["job_median_range_s"][1] for row in rows])
        efficiency = 100 * np.asarray([row["parallel_efficiency"] for row in rows])
        top, bottom = axes[:, col]
        top.errorbar(ranks, time, yerr=np.vstack((time - low, high - time)),
                     color=color, marker="o", lw=1.8, ms=5, capsize=3,
                     label="Measured median; job range")
        top.plot(ranks, time[0] / ranks, color="#555B61", ls="--", lw=1.2,
                 label="Ideal linear scaling")
        top.set_title(title)
        top.set_ylabel("Analysis time (s)")
        top.set_xscale("log", base=2)
        top.set_xticks(ranks)
        top.set_xticklabels([str(rank) for rank in RANKS])
        top.grid(True, alpha=0.2)
        if col == 0:
            top.legend(loc="upper right", frameon=False)
        bottom.plot(ranks, efficiency, color=color, marker="o", lw=1.8, ms=5)
        bottom.axhline(100, color="#555B61", ls="--", lw=1.2)
        bottom.set_ylim(0, 108)
        bottom.set_ylabel("Parallel efficiency (%)")
        bottom.set_xlabel("Spatial MPI ranks")
        bottom.set_xscale("log", base=2)
        bottom.set_xticks(ranks)
        bottom.set_xticklabels([str(rank) for rank in RANKS])
        bottom.grid(True, alpha=0.2)
        for rank, row in zip(RANKS, rows):
            table.append({
                "case": case, "spatial_ranks": rank,
                "independent_allocations": row["independent_jobs"],
                "median_analysis_s": row["median_of_job_median_slowest_rank_s"],
                "min_job_median_s": row["job_median_range_s"][0],
                "max_job_median_s": row["job_median_range_s"][1],
                "speedup": row["speedup_vs_one_rank"],
                "parallel_efficiency": row["parallel_efficiency"],
                "rank_seconds": row["rank_seconds"],
            })
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("svg", "pdf", "png"):
        fig.savefig(output_prefix.with_suffix("." + suffix), dpi=300,
                    facecolor="white")
    plt.close(fig)
    svg = output_prefix.with_suffix(".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    with output_prefix.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pig", type=Path, required=True)
    parser.add_argument("--issm", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    args = parser.parse_args()
    create(_load(args.pig, "pig"), _load(args.issm, "issm"), args.output_prefix)
