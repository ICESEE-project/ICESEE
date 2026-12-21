"""Plot time-aligned error and where the two-seed 60% relaxation runs disagree."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


PAPER = Path(__file__).resolve().parents[2] / "docs/paper"


def plot_attribution():
    with (PAPER / "evidence/pig-rtpp60-melt-partition.csv").open() as src:
        rows = list(csv.DictReader(src))
    years = list(range(15, 66, 2))
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.65), sharex=True)
    fig.subplots_adjust(left=.048, right=.986, top=.72, bottom=.2, wspace=.25)
    ink = "#163246"
    fig.text(.02, .917, "Pine Island Glacier   /   Basal melt after assimilation",
             fontsize=18, weight="bold", color=ink)
    fig.text(.02, .838, "48 members per run    ·    Seeds 137 and 211    ·    Vertical lines mark year 53",
             color="#475d70", fontsize=11.5)
    for label, marker, color in (("EnKF", "o", "#00698a"), ("LETKF", "^", "#bb5018")):
        samples = [[r for r in rows if r["filter"] == label and int(r["seed"]) == seed]
                   for seed in (137, 211)]
        if not all([int(x["year"]) for x in s] == years for s in samples):
            raise ValueError("Incomplete or unsorted survey dates")

        def arrays(name):
            return np.array([[float(r[name]) for r in s] for s in samples])

        error2 = arrays("analysis_rmse")**2
        mixed = arrays("mixed_mse_fraction")
        metrics = [np.sqrt(error2.mean(axis=0)), 100*arrays("mixed_nodes").mean(axis=0)/54123,
                   100*(mixed*error2).sum(axis=0)/error2.sum(axis=0)]
        for ax, values in zip(axes, metrics):
            ax.plot(years, values, lw=2, marker=marker, ms=4, color=color, label=label)
    for ax, title in zip(axes, ("Melt RMSE (m/yr)", "Nodes with melt disagreement (%)",
                                "Squared error at those nodes (%)")):
        ax.set_title(title, loc="left", fontsize=12, color=ink, weight="bold", pad=12)
        ax.axvline(53, ls=":", lw=1.25, color="#6b7c89", zorder=0)
        ax.set_xlim(14, 66)
        ax.set_xticks([15, 25, 35, 45, 53, 65])
        ax.set_ylim(bottom=0)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#b0c2cf")
        ax.tick_params(length=0, pad=5, labelsize=10, colors="#486171")
        ax.grid(axis="y", lw=.75, color="#d7e3ea")
    axes[-1].set_ylim(0, 106)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=2, loc="upper right",
               bbox_to_anchor=(.99, .991), frameon=False, fontsize=12)
    fig.supxlabel("Model year", fontsize=11, color=ink, y=.065)
    return fig


if __name__ == "__main__":
    fig = plot_attribution()
    for ext in ("png", "pdf"):
        fig.savefig(PAPER/f"figures/pig-rtpp60-melt-attribution.{ext}", dpi=140,
                    bbox_inches="tight", pad_inches=.17)
