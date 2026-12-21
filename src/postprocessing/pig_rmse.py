"""Paired 48-member PIG analysis and forecast errors with 60% prior perturbation weight."""
import csv
from pathlib import Path

import numpy as np


SCORES = Path(__file__).resolve().parents[2] / "docs/paper/evidence/pig-rtpp60-y65.csv"
FIELDS = {"h": "Thickness (m)", "s": "Surface elevation (m)", "basal_melt_field": "Basal melt (m/yr)"}
YEARS = np.arange(15, 66, 2)
FILTERS = {"EnKF": ("#00698a", "o"), "LETKF": ("#bb5018", "^")}
SEEDS = (137, 211)
METRICS = ("forecast_rmse", "analysis_rmse", "rms_spread")


def load_errors(path=SCORES):
    """Keep seed, survey date, then metric as distinct axes for each filter and field."""
    values = {(f, var): np.full((len(SEEDS), len(YEARS), len(METRICS)), np.nan)
              for f in FILTERS for var in FIELDS}
    with Path(path).open(newline="") as src:
        for row in csv.DictReader(src):
            seed, year = int(row["seed"]), int(row["year"])
            key = row["filter"], row["field"]
            if key not in values or seed not in SEEDS or year not in YEARS:
                raise ValueError("Unknown PIG field, filter, seed or year")
            entry = values[key][SEEDS.index(seed), (year-15)//2]
            if np.isfinite(entry).any():
                raise ValueError("Duplicate PIG score")
            entry[:] = [float(row[k]) for k in METRICS]
            if not np.isfinite(entry).all() or (entry < 0).any():
                raise ValueError("Invalid error or spread")
    if any(not np.isfinite(v).all() for v in values.values()):
        raise ValueError("Incomplete paired PIG series")
    for var in FIELDS:
        if not np.allclose(values["EnKF", var][:, 0, 0], values["LETKF", var][:, 0, 0],
                           rtol=1e-11, atol=1e-12):
            raise ValueError("First forecast RMSE differs between filters")
    return values


def pooled(values):
    """RMS across seeds, preserving the dates and keeping the filters separate."""
    return np.sqrt(np.mean(np.square(values), axis=0))


def _panels(title, rows=1, *, updates=False):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    ink = "#152f42"
    fig, axes = plt.subplots(rows, 3, figsize=(13.2, 4.75 if rows == 1 else 7.25),
                             sharex=True, squeeze=False)
    fig.subplots_adjust(left=.055, right=.986, bottom=.168 if rows == 1 else .112,
                        top=.745 if rows == 1 else .815, wspace=.225, hspace=.32)
    fig.text(.033, .932 if rows == 1 else .95, title, color=ink, weight="bold", fontsize=18)
    fig.text(.033, .857 if rows == 1 else .897,
             "Pine Island Glacier    /    48 members    /    Seeds 137 and 211", fontsize=11.7, color="#486171")
    if updates:
        handles = [Line2D([], [], lw=2, color="#556b7c", ls="--", label="Before update"),
                   Line2D([], [], lw=2, color=ink, marker="o", ms=4, label="After update")]
    else:
        handles = [Line2D([], [], color=c, marker=m, lw=2, ms=5, label=f)
                   for f, (c, m) in FILTERS.items()]
    fig.legend(handles=handles, loc="center right", bbox_to_anchor=(.986, .887 if rows == 1 else .921),
               ncol=2, frameon=False, fontsize=12, labelcolor=ink, handlelength=2.7, columnspacing=1.7)
    for i, ax in enumerate(axes.flat):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#b4c4ce")
        ax.grid(axis="y", color="#d3dfe5", lw=.8)
        ax.tick_params(axis="both", length=0, pad=5, colors="#466071", labelsize=10.5)
        ax.set_xlim(14, 66)
        ax.set_xticks([15, 25, 35, 45, 55, 65])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
        ax.set_axisbelow(True)
        name = list(FIELDS.values())[i % 3]
        if updates:
            name = list(FILTERS)[i//3] + "  ·  " + name
        elif i >= 3:
            name = name.split(" (")[0] + "  ·  spread / RMSE"
        ax.set_title(name, fontsize=12.5, weight="bold", loc="left", color=ink, pad=10)
    fig.supxlabel("Model year", y=.025, color=ink, fontsize=12)
    return fig, axes


def _line(ax, field, y):
    color, marker = FILTERS[field]
    ax.plot(YEARS, y, color=color, marker=marker, ms=4.7, lw=2.1, label=field)
    ax.set_ylim(bottom=0, auto=True)


def plot_rmse(data):
    """Analysis errors using a linear axis with a zero origin for each field."""
    fig, axes = _panels("Ensemble mean RMSE after assimilation")
    for ax, var in zip(axes[0], FIELDS):
        for f in FILTERS:
            _line(ax, f, pooled(data[f, var])[..., 1])
        ax.set_ylim(bottom=0)
    return fig


def plot_updates(data):
    """Use common vertical limits within each column for comparisons between filters."""
    fig, axes = _panels("RMSE before and after each observation update", 2, updates=True)
    for column, var in zip(axes.T, FIELDS):
        for ax, f in zip(column, FILTERS):
            before, after, _ = pooled(data[f, var]).T
            ax.plot(YEARS, before, ls="--", lw=1.9, color="#556b7c")
            _line(ax, f, after)
        high = max(ax.get_ylim()[1] for ax in column)
        for ax in column:
            ax.set_ylim(0, high)
    return fig


def plot_spread(data):
    """Spread and spread divided by error for each field, both pooled over seeds."""
    fig, axes = _panels("Ensemble spread after assimilation", 2)
    for (top, bottom), var in zip(axes.T, FIELDS):
        bottom.axhline(1., ls=":", lw=2., color="#455766")
        for f in FILTERS:
            _, error, spread = pooled(data[f, var]).T
            ratio = np.divide(spread, error, out=np.full_like(spread, np.nan), where=error > 0)
            _line(top, f, spread)
            _line(bottom, f, ratio)
        top.set_ylim(bottom=0)
        bottom.set_ylim(bottom=0)
    return fig
