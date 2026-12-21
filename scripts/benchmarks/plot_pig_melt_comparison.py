"""Plot archived uniform-node PIG errors and spread for the 48-member pair."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


PAPER = Path(__file__).resolve().parents[2] / "docs/paper"
RUNS = [
    ("baseline", "Original EnKF", "#677482", "s", "--"),
    ("paired_enkf", "Revised EnKF", "#00678F", "o", "-"),
    ("candidate", "LETKF", "#B84C17", "^", "-"),
]
FIELDS = [("h", "Thickness (m)"), ("s", "Surface elevation (m)"),
          ("basal_melt_field", "Basal melt (m/yr)")]


def main():
    record = json.loads((PAPER / "evidence/pig-paired-y82-17395118.json").read_text())
    rows = record["results"]
    years = [r["year"] for r in rows]
    if (record["status"] != "passed" or record["weighting"] != "uniform nodes"
            or years != [*range(15, 66, 2), 70, 75, 80, 82]
            or [record["runs"][key]["filter"].lower() for key, *_ in RUNS]
            != ["enkf", "enkf", "letkf"]):
        raise ValueError("Expected the verified 82-year paired PIG results")

    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False,
                         "axes.edgecolor": "#98A5AF", "text.color": "#1B3244",
                         "axes.labelcolor": "#1B3244", "ytick.color": "#42596A",
                         "xtick.color": "#42596A"})
    fig, axes = plt.subplots(2, 3, sharex=True, figsize=(8.4, 5.25))
    fig.subplots_adjust(left=.086, right=.985, top=.82, bottom=.12, wspace=.25, hspace=.21)
    for col, (field, label) in enumerate(FIELDS):
        upper, lower = axes[:, col]
        upper.set_title(label, loc="left", fontsize=9, fontweight="bold")
        for ax in (upper, lower):
            ax.set_yscale("log")
            ax.set_xlim(14, 83)
            ax.axvspan(65, 83, color="#E6EFF3", zorder=0)
            ax.grid(axis="y", color="#D8DFE5", lw=.55)
            ax.tick_params(axis="both", which="both", length=0)
            ax.set_xticks([15, 25, 35, 45, 55, 65, 82])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
            ax.minorticks_off()
        lower.axhline(1, color="#526572", linestyle=":", lw=1.2)
        for key, title, color, marker, style in RUNS:
            stats = [row[key]["fields"][field] for row in rows]
            error = np.array([s["ensemble_mean_rmse"] for s in stats])
            spread = np.array([s["rms_member_sd"] for s in stats])
            if not np.all(np.isfinite([error, spread]) & (np.array([error, spread]) > 0)):
                raise ValueError("Log axes require finite, positive values")
            for ax, data in [(upper, error), (lower, spread / error)]:
                ax.plot(years, data, color=color, label=title, marker=marker,
                        markersize=2.6, lw=1.1, linestyle=style)
    for col, ticks in enumerate(([.1, .3, 1, 3, 10, 30, 100],
                                 [.1, .3, 1, 3, 10, 30], [.3, 1, 3, 10, 30])):
        axes[0, col].set_yticks(ticks)
    for ax in axes[1]:
        ax.set_yticks([.01, .03, .1, .3, 1, 3, 10, 30])
        ax.set_ylim(.006, 70)
    axes[0, 0].set_ylabel("Ensemble mean RMSE")
    axes[1, 0].set_ylabel("RMS spread / RMSE")
    fig.text(.086, .96, "Pine Island Glacier  /  48 members", weight="bold", fontsize=11)
    fig.text(.086, .907, "Shading marks the free forecast after year 65. Dotted lines mark spread equal to error.")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper right",
               ncol=3, frameon=False, bbox_to_anchor=(.992, .998), columnspacing=1.2)
    fig.text(.535, .032, "Model year", ha="center")
    for ext in ("png", "pdf"):
        fig.savefig(PAPER / f"figures/pig-melt-comparison.{ext}", dpi=240,
                    metadata={"CreationDate": None} if ext == "pdf" else {})
    plt.close(fig)


if __name__ == "__main__":
    main()
