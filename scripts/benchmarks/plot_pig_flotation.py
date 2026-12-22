"""Plot the paired PIG relaxation study from the checked-in scores.

Use --reports PROJECT_ROOT to rebuild the time series from six scored cases.
Run without arguments to regenerate all figures from the archived CSV files.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import StrMethodFormatter

PAPER = Path(__file__).resolve().parents[2] / "docs/paper"
SUMMARY = PAPER / "evidence/pig-thickness-flotation.csv"
SERIES = PAPER / "evidence/pig-flotation-series.csv"
YEARS = [*range(15, 66, 2), 70, 75, 80, 82]
FIELDS = {"h": "Thickness (m)", "s": "Surface elevation (m)", "basal_melt_field": "Basal melt (m/yr)"}
FILTERS = ("EnKF", "LETKF")
SEEDS = (137, 211)
STYLES = {
    "moderate-rtpp": ("60% control", "#647487", "s", "--"),
    "thickness-rtpp": ("35% thickness", "#007493", "o", "-"),
    "flotation-rtpp": ("35% + flotation adjustment", "#BB4A12", "^", "-"),
}
INK, SUB = "#162F42", "#435C6E"


def extract(project):
    """Validate the paired reports against the archived comparison before export."""
    from applications.icepack_model.examples.idealized_pig.pace.pig_flotation_summary import summarize

    with SUMMARY.open() as src:
        saved = list(csv.DictReader(src))
    rebuilt = summarize(project, "ff7a13a")
    if len(rebuilt) != len(saved):
        raise ValueError("Incomplete comparison")
    for new, old in zip(rebuilt, saved):
        for key, value in new.items():
            if isinstance(value, float):
                if math.isclose(value, float(old[key]), rel_tol=1e-11, abs_tol=1e-13):
                    continue
            if old[key] != ("" if value is None else str(value)):
                raise ValueError(f"Comparison mismatch for {key}")
    records = []
    for seed in SEEDS:
        for variant in STYLES:
            tag = "long-75f7925" if variant == "moderate-rtpp" else "float-ff7a13a"
            case = project / f"pig82-{tag}-{seed}-{variant}"
            results = json.loads((case / "scores-letkf.json").read_text())["results"]
            for key, label in (("paired_enkf", "EnKF"), ("candidate", "LETKF")):
                for event in results:
                    year, row = event["year"], event[key]
                    melt = row["current_melt_partition"]["melt_rmse"] if year < 82 else ""
                    records.append((label, variant, seed, year,
                                    row["fields"]["h"]["ensemble_mean_rmse"],
                                    row["fields"]["s"]["ensemble_mean_rmse"], melt))
    with SERIES.open("w", newline="") as dst:
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(["filter", "variant", "seed", "year", *FIELDS])
        writer.writerows(records)


def _rms(values):
    return np.sqrt(np.mean(np.square(values), axis=0))


def _curves():
    with SERIES.open() as src:
        rows = list(csv.DictReader(src))
    curves = {}
    for alg in FILTERS:
        for variant in STYLES:
            for field in FIELDS:
                dates = YEARS[:-1] if field == "basal_melt_field" else YEARS
                pair = []
                for seed in SEEDS:
                    sample = [r for r in rows if r["filter"] == alg and r["variant"] == variant
                              and int(r["seed"]) == seed and r[field]]
                    if [int(r["year"]) for r in sample] != dates:
                        raise ValueError(f"Unmatched dates for {alg}, {variant}, {field}, {seed}")
                    pair.append([float(r[field]) for r in sample])
                if not np.isfinite(pair).all() or np.min(pair) < 0:
                    raise ValueError("Invalid RMSE")
                curves[alg, variant, field] = np.array(dates), _rms(pair)
    return curves


def _heading(fig, title, subtitle):
    fig.text(.032, .93, title, fontsize=19, weight="bold", color=INK)
    fig.text(.032, .871, subtitle, fontsize=11.6, color=SUB)
    handles = [Line2D([], [], color=color, marker=marker, ls=ls, lw=2.3, ms=6, label=label)
               for label, color, marker, ls in STYLES.values()]
    fig.legend(handles=handles, ncol=3, frameon=False, loc="center left",
               bbox_to_anchor=(.025, .81), fontsize=11.6, labelcolor=INK, columnspacing=2.1)


def _panels(forecast):
    curves = _curves()
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.1), sharey="col")
    fig.subplots_adjust(left=.105, right=.979, top=.706, bottom=.129, wspace=.25, hspace=.3)
    if forecast:
        _heading(fig, "Pine Island Glacier   /   Error after the last survey",
                 "Year 65 includes the last update. Later points show the free forecast. Lower RMSE is better.")
        limits = [(3, 1), (.5, .1), (1.8, .4)]
    else:
        _heading(fig, "Pine Island Glacier   /   Error after each observation update",
                 "Each point shows ensemble mean RMSE after a surface survey. All 26 surveys are shown.")
        limits = [(.65, .2), (.22, .05), (1.3, .4)]
    for i, alg in enumerate(FILTERS):
        for j, (field, title) in enumerate(FIELDS.items()):
            ax = axes[i, j]
            if i == 0:
                ax.set_title(title, loc="left", fontsize=13, color=INK, weight="bold", pad=9)
            if j == 0:
                ax.set_ylabel(alg, color=INK, weight="bold", fontsize=13, labelpad=13)
            for variant, (label, color, marker, ls) in STYLES.items():
                x, y = curves[alg, variant, field]
                keep = x >= 65 if forecast else x <= 65
                ax.plot(x[keep], y[keep], color=color, marker=marker, ls=ls,
                        ms=5.7 if forecast else 3.9, lw=2.1 if forecast else 1.8,
                        label=label, markeredgewidth=.5, markeredgecolor="white")
            top, step = limits[j]
            ax.set_yticks(np.arange(0, top + .001, step))
            ax.set_ylim(0, top)
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
            if forecast:
                ticks = [65, 70, 75, 80] if j == 2 else [65, 70, 75, 80, 82]
                ax.set_xlim(64.6, ticks[-1]+.45)
            else:
                ticks = [15, 25, 35, 45, 55, 65]
                ax.set_xlim(14, 66)
            ax.set_xticks(ticks)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#D9E2E8", lw=.85)
            ax.tick_params(length=0, pad=5, labelsize=10.5, colors=SUB)
            ax.spines[:].set_visible(False)
            ax.spines["bottom"].set_visible(True)
            ax.spines["bottom"].set_color("#95A9B6")
    note = "Model year    ·    48 members per run    ·    RMSE pooled over seeds 137 and 211"
    if forecast:
        note += "    ·    Time-aligned melt ends at year 80"
    fig.text(.5, .028, note, color=SUB, ha="center", fontsize=10.8)
    return fig


def plot_forecast():
    return _panels(True)


def plot_analysis():
    return _panels(False)


def plot_calibration():
    with SUMMARY.open() as src:
        rows = [r for r in csv.DictReader(src) if r["period"] == "forecast"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 5.4), sharey=True)
    fig.subplots_adjust(left=.105, right=.979, top=.676, bottom=.16, wspace=.12)
    _heading(fig, "Pine Island Glacier   /   Forecast spread relative to error",
             "A ratio of 1 means spread equals RMSE. Above 1, the ensemble is wider than the observed error.")
    for ax, field in zip(axes, FIELDS):
        ax.set_title(FIELDS[field].split(" (")[0], loc="left", color=INK, fontsize=13, weight="bold", pad=10)
        for i, alg in enumerate(FILTERS):
            for j, (variant, (_, color, _, _)) in enumerate(STYLES.items()):
                pair = [r for r in rows if r["filter"] == alg and r["variant"] == variant and r["field"] == field]
                if sorted(int(r["seed"]) for r in pair) != list(SEEDS):
                    raise ValueError("Missing forecast seed")
                ratio = _rms([float(r["rms_spread"]) for r in pair]) / _rms([float(r["rmse"]) for r in pair])
                y = 4*(1-i)+1-j
                ax.barh(y, ratio, height=.75, color=color)
                ax.text(ratio+.09, y, f"{ratio:.2f}", va="center", fontsize=11, color=INK)
        ax.set_xlim(0, 6.2)
        ax.set_xticks(range(7))
        ax.set_yticks([4, 0], FILTERS, weight="bold", color=INK, fontsize=13)
        ax.axvline(1, color=INK, ls=(0, (2, 2)), lw=1.6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#D9E2E8", lw=.85)
        ax.tick_params(length=0, pad=7)
        ax.tick_params(axis="x", labelsize=10.5, colors=SUB)
        ax.spines[:].set_visible(False)
    fig.text(.5, .03, "RMS spread / RMSE    ·    Pooled across two seeds and forecast years 70, 75, 80 and 82    ·    Melt through year 80",
             ha="center", color=SUB, fontsize=10.8)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path)
    args = parser.parse_args()
    if args.reports:
        import sys
        sys.path.insert(0, str(PAPER.parents[1]))
        extract(args.reports)
    for name, plot in (("forecast", plot_forecast), ("analysis", plot_analysis), ("calibration", plot_calibration)):
        fig = plot()
        for ext in ("png", "pdf"):
            fig.savefig(PAPER / f"figures/pig-flotation-{name}.{ext}", dpi=160)
        plt.close(fig)
