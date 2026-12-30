"""Four separate diagnostics for the 100 m PIG stress test, on linear scales."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from ICESEE.scripts.benchmarks.plot_pig_background import ARMS, EVIDENCE, INK, SUB, PAPER

SEEDS = (137, 211)
WINDOWS = (range(15, 26, 2), range(35, 46, 2), range(55, 66, 2))
SCHEMES = {"biennial": ("Every 2 years", "#657587", "s"),
           "annual-11": ("Annual, 10-year trend", "#007B70", "o"),
           "annual-6": ("Annual, 5-year trend", "#AC4D15", "^")}


def _load(path, arm):
    data = {}
    with path.open() as src:
        for r in csv.DictReader(src):
            if arm is None:
                if r["experiment"] != "stress" or r["arm"] == "open":
                    continue
                key = r["arm"]
            else:
                if r["arm"] != arm:
                    continue
                key = r["cadence"]
            idx = (key, int(r["seed"]), int(r["year"]))
            if idx in data:
                raise ValueError(f"Duplicate survey score {idx}")
            data[idx] = r
    return data


def _pool(data, key, years, field):
    values = np.array([[float(data[key, s, y][field]) for y in years] for s in SEEDS])
    if not np.isfinite(values).all():
        raise ValueError(f"Missing {key} {field}")
    return np.sqrt(np.mean(values**2))


def _bars(ax, style, scores, labels):
    x = np.arange(len(labels))
    width = .77/len(style)
    for i, (key, (_, color, _)) in enumerate(style.items()):
        bars = ax.bar(x+(i-(len(style)-1)/2)*width, scores[key], width*.89, color=color)
        ax.bar_label(bars, fmt="%.2f", padding=4, color=INK, fontsize=10)
    ax.set_xticks(x, labels)
    ax.margins(y=.24)


def plot_targets(arm=None, path=None):
    """Compare the archived filters, or all three survey policies for one filter."""
    if arm not in (None, "enkf", "letkf"):
        raise ValueError("Select enkf, letkf, or the biennial baseline")
    if arm is None:
        style = {k: ARMS[k][:3] for k in ("enkf", "letkf")}
        title, filename = "Surveys every two years", "pig-background-physics.csv"
    else:
        style = SCHEMES
        title, filename = ARMS[arm][0]+" schedules", "pig-cadence-series.csv"
    data = _load(Path(path) if path else EVIDENCE/filename, arm)
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2))
    fig.subplots_adjust(left=.079, right=.975, top=.815, bottom=.135, hspace=.60, wspace=.23)
    fig.text(.045, .944, "Pine Island Glacier   /   "+title, size=20, color=INK, weight="bold")
    fig.text(.045, .897, "100 m initial displacement test   ·   48 members   ·   Two seeds   ·   Lower values are better",
             size=12, color=SUB)
    handles = [Line2D([], [], label=name, color=c, marker=m, lw=2, markersize=7)
               for name, c, m in style.values()]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(.986, .989), ncol=len(style),
               frameon=False, fontsize=10.5, columnspacing=1.3, handlelength=1.8)
    captions = ("Thickness error during assimilation", "Thickness error near the last survey",
                "Thickness error without further surveys", "Melt amplitude error")
    for i, (ax, caption) in enumerate(zip(axes.flat, captions)):
        ax.set_title(caption, loc="left", fontsize=13.5, weight="bold", color=INK, pad=12)
        ax.set_ylabel("RMSE (m/yr)" if i == 3 else "RMSE (m)", color=SUB, fontsize=11)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#D7E1E6", linewidth=.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#96AAB4")
        ax.tick_params(length=0, pad=7, colors=SUB, labelsize=10.5)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    _bars(axes[0, 0], style, {k: [_pool(data, k, years, "h_rmse") for years in WINDOWS]
                              for k in style}, ["Years 15–25", "35–45", "55–65"])
    for ax, dates in ((axes[0, 1], WINDOWS[-1]), (axes[1, 0], range(66, 83))):
        for key, (_, color, marker) in style.items():
            ax.plot(dates, [_pool(data, key, [year], "h_rmse") for year in dates],
                    color=color, marker=marker, lw=2, ms=5.5)
        ax.set_xticks(dates if dates.start == 55 else dates[::4])
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Model year", color=SUB)
    _bars(axes[1, 1], style,
          {k: [_pool(data, k, years, "amplitude_bias") for years in (WINDOWS[-1], range(66, 82))]
           for k in style}, ["Last surveys, 55–65", "Free forecast, 66–81"])
    fig.text(.045, .035, "During assimilation, only shared survey years are scored after each update. "
             "Melt has no matching reference in year 82.", size=10.5, color=SUB)
    return fig


def plot_forecast_seeds(path=EVIDENCE/"pig-cadence-series.csv"):
    """Display matched changes by seed so the pooled effect cannot hide a reversal."""
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), sharey=True)
    fig.subplots_adjust(left=.082, right=.965, bottom=.225, top=.715, wspace=.13)
    fig.text(.038, .905, "Forecast thickness error by starting ensemble",
             fontsize=17, weight="bold", color=INK)
    fig.text(.038, .832, "Years 66–82 without observations   /   48 members   /   100 m stress test",
             fontsize=11, color=SUB)
    for ax, arm in zip(axes, ("enkf", "letkf")):
        data = _load(path, arm)
        for i, seed in enumerate(SEEDS):
            for j, name in enumerate(("biennial", "annual-11")):
                error = [float(data[name, seed, y]["h_rmse"]) for y in range(66, 83)]
                if not np.isfinite(error).all():
                    raise ValueError("Incomplete forecast")
                value = np.sqrt(np.mean(np.square(error)))
                label, color, _ = SCHEMES[name]
                x = i+(j-.5)*.32
                ax.bar(x, value, width=.29, color=color, label=label if i == 0 else None)
                ax.text(x, value+.12, f"{value:.2f}", ha="center", color=INK, size=11)
        ax.set_title(ARMS[arm][0], loc="left", size=13, color=INK, weight="bold")
        ax.set_xticks([0, 1], [f"Seed {s}" for s in SEEDS])
        ax.set_ylim(0, 6.2)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#D7E1E6", linewidth=.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#96AAB4")
        ax.tick_params(colors=SUB, length=0, pad=6)
    axes[0].set_ylabel("Thickness RMSE (m)", color=SUB)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right",
               bbox_to_anchor=(.985, .99), frameon=False, fontsize=11)
    fig.text(.038, .055, "Each pair starts from the same ensemble. Both schedules use ten years of melt history once available.",
             color=SUB, size=10)
    return fig


def plot_early():
    """Compare the prespecified ten-year history with the original schedule."""
    data = _load(EVIDENCE/"pig-background-physics.csv", None)
    with (EVIDENCE/"pig-cadence-year25.csv").open() as stream:
        for r in csv.DictReader(stream):
            if int(r["window"]) == 11:
                key = ("annual-" + r["arm"], int(r["seed"]), int(r["year"]))
                if key in data:
                    raise ValueError(f"Duplicate early result {key}")
                data[key] = r
    years = WINDOWS[0]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    fig.subplots_adjust(left=.075, right=.975, bottom=.23, top=.74, wspace=.12)
    fig.text(.035, .91, "Thickness error after each shared survey", color=INK, weight="bold", size=17)
    fig.text(.035, .835, "Pine Island Glacier   /   100 m stress test   /   48 members, two seeds", size=11, color=SUB)
    for ax, arm in zip(axes, ("enkf", "letkf")):
        for key, scheme in ((arm, "biennial"), ("annual-"+arm, "annual-11")):
            name, color, marker = SCHEMES[scheme]
            values = [_pool(data, key, [y], "h_rmse") for y in years]
            ax.plot(years, values, label=name, marker=marker, color=color, linewidth=2.1,
                    linestyle="--" if scheme == "biennial" else "-")
        ax.set_title(ARMS[arm][0], loc="left", size=13, color=INK, weight="bold")
        ax.set_xticks(years)
        ax.set_ylim(0, 11)
        ax.set_xlabel("Model year", color=SUB)
        ax.tick_params(colors=SUB, length=0, pad=6)
        ax.grid(axis="y", color="#D7E1E6", linewidth=.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#96AAB4")
    axes[0].set_ylabel("Thickness RMSE (m)", color=SUB)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right",
               bbox_to_anchor=(.985, .99), frameon=False, fontsize=11)
    fig.text(.035, .035, "Both schedules use the same first survey. Annual runs add measurements in even years.",
             color=SUB, size=10)
    return fig


if __name__ == "__main__":
    for label, draw in (("year25", plot_early), ("baseline", plot_targets),
                        ("enkf", lambda: plot_targets("enkf")),
                        ("letkf", lambda: plot_targets("letkf")),
                        ("seeds", plot_forecast_seeds)):
        fig = draw()
        fig.savefig(PAPER / f"figures/pig-cadence-{label}.png", dpi=150)
        if label == "seeds":
            fig.savefig(PAPER / "figures/pig-cadence-seeds.pdf",
                        metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)
