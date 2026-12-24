"""Plot matched open-loop and assimilated PIG forecasts from annual checkpoints."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np

PAPER = Path(__file__).resolve().parents[2] / "docs/paper"
EVIDENCE = PAPER / "evidence"
ARMS = {"open": ("No assimilation", "#667989", "s", "--"),
        "enkf": ("EnKF", "#006B90", "o", "-"),
        "letkf": ("LETKF", "#C24C10", "^", "-")}
CASES = {"displaced": "10 m", "stress": "100 m"}
FIELDS = {"h": "Thickness (m)", "s": "Surface elevation (m)", "speed": "Speed (m/yr)",
          "melt": "Basal melt (m/yr)"}
INK, SUB, SHADE = "#153447", "#496479", "#E8F1F4"


def read_data(path=EVIDENCE/"pig-background-physics.csv"):
    data = {}
    with path.open() as src:
        for r in csv.DictReader(src):
            ex = r["experiment"]
            if ex not in CASES:
                continue
            key = ex, int(r["seed"]), r["arm"], int(r["year"])
            if key in data:
                raise ValueError(f"Duplicate score {key}")
            data[key] = r
    for ex in CASES:
        seeds = included(data, ex)
        if seeds not in ((137, 211), (211,)) or (ex == "displaced" and len(seeds) != 2):
            raise ValueError(f"Incomplete ensemble comparison for {ex}")
        keys = {(ex, seed, a, y) for seed in seeds for a in ARMS for y in range(83)}
        if keys != {k for k in data if k[0] == ex}:
            raise ValueError(f"Incomplete paired time series for {ex}")
    for col in ("observations", "truth"):
        if len({r[col] for r in data.values()}) != 1:
            raise ValueError(f"Mixed {col}")
    return data


def included(data, ex):
    return tuple(sorted({k[1] for k in data if k[0] == ex}))


def series(data, ex, arm, field, years, seeds=None, *, mean=False):
    seeds = included(data, ex) if seeds is None else seeds
    x = np.array([[float(data[ex, seed, arm, int(y)][field]) for y in years] for seed in seeds])
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite series")
    return x.mean(axis=0) if mean else np.sqrt(np.mean(x**2, axis=0))


def forecast_table(data):
    """Pool squares before taking ratios. Retain signed skill against the open loop."""
    for ex in CASES:
        group = included(data, ex)
        for seeds in [(seed,) for seed in group]+([group] if len(group) > 1 else []):
            for name in (*FIELDS, "velocity", "gl"):
                years = range(66, 82 if name == "melt" else 83)
                key = "gl_distance_m" if name == "gl" else name+"_rmse"
                values = {}
                for arm in ARMS:
                    scores = series(data, ex, arm, key, years, seeds, mean=name == "gl")
                    values[arm] = np.mean(scores) if name == "gl" else np.sqrt(np.mean(scores**2))
                for arm in ARMS:
                    yield dict(background=CASES[ex], seeds="+".join(map(str, seeds)), arm=arm,
                               metric=key, first=years.start, last=years.stop-1, value=values[arm],
                               skill=1-values[arm]/values["open"] if arm != "open" else None)


def _handles(arms):
    return [Line2D([], [], label=label, color=color, marker=marker, ls=ls, lw=2, ms=5.5)
            for label, color, marker, ls in (ARMS[a] for a in arms)]


def _canvas(title, note, arms, *, ncols=4, size=(15.6, 7.6)):
    fig, axes = plt.subplots(2, ncols, figsize=size, squeeze=False)
    fig.subplots_adjust(left=.072, right=.984, bottom=.10, top=.79, wspace=.31, hspace=.44)
    fig.text(.035, .932, title, size=19, weight="bold", color=INK)
    fig.legend(handles=_handles(arms), loc="upper right", bbox_to_anchor=(.99,.982),
               ncol=len(arms), frameon=False, fontsize=11, labelcolor=INK, columnspacing=1.4)
    fig.text(.035, .873, note, fontsize=11.5, color=SUB)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#D8E1E7", lw=.8)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=SUB, which="both", length=0, pad=5, labelsize=10)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    fig.text(.52, .019, "Model year", color=INK, ha="center", size=11)
    return fig, axes


def _line(ax, arm, years, values, every=1):
    _, color, marker, style = ARMS[arm]
    ax.plot(years, values, lw=1.9, ls=style, color=color, marker=marker,
            markersize=4, markevery=every, clip_on=False)


def _label(data, ex):
    seeds = included(data, ex)
    return CASES[ex] + " start\n" + ("Two seeds" if len(seeds) == 2 else f"Seed {seeds[0]}")


def plot_history(data=None):
    data = read_data() if data is None else data
    fig, axes = _canvas("How much error remains after assimilation?",
                        "Ensemble-mean RMSE on log scales. Surveys start in year 15. Shading marks the free forecast after year 65.",
                        ARMS)
    for i, ex in enumerate(CASES):
        axes[i, 0].set_ylabel(_label(data, ex), color=INK, labelpad=8, fontsize=11, weight="bold")
        for j, (name, label) in enumerate(FIELDS.items()):
            ax = axes[i, j]
            ax.set_title(label, color=INK, weight="bold", fontsize=12, loc="left", pad=9)
            ax.axvspan(65, 82, color=SHADE)
            ax.axvline(15, lw=.9, color=SUB, ls=":")
            years = np.arange(82 if name == "melt" else 83)
            for arm in ARMS:
                y = years if arm == "open" else years[14:]
                _line(ax, arm, y, series(data, ex, arm, name+"_rmse", y), 5)
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:g}"))
            ax.set(xticks=[0, 15, 30, 45, 65, 82], xlim=(0, 82))
    return fig


def plot_forecast(data=None):
    data = read_data() if data is None else data
    fig, axes = _canvas("Error growth after the last survey",
                        "Ensemble-mean RMSE on linear scales. Year 65 is the final analysis. The last aligned melt rate is at year 81.",
                        ("enkf", "letkf"))
    for i, ex in enumerate(CASES):
        axes[i, 0].set_ylabel(_label(data, ex), color=INK, labelpad=8, fontsize=11, weight="bold")
        for j, (name, label) in enumerate(FIELDS.items()):
            ax = axes[i, j]
            ax.set_title(label, color=INK, weight="bold", fontsize=12, loc="left", pad=9)
            years = np.arange(65, 82 if name == "melt" else 83)
            for arm in ("enkf", "letkf"):
                _line(ax, arm, years, series(data, ex, arm, name+"_rmse", years))
            ax.set(xticks=[65, 69, 73, 77, 81 if name == "melt" else 82], xlim=(64.8, years[-1]+.2))
            ax.set_ylim(bottom=0)
    for col in axes.T:
        top = max(ax.get_ylim()[1] for ax in col)
        for ax in col:
            ax.set_ylim(top=top)
    return fig


def plot_physics(data=None):
    data = read_data() if data is None else data
    fig, axes = _canvas("Where does the forecast lose accuracy?",
                        "The first panel compares flotation contours. The two melt tests replace one modeled quantity at a time during scoring.",
                        ("enkf", "letkf"), ncols=3, size=(14.3, 7.6))
    for i, ex in enumerate(CASES):
        axes[i, 0].set_ylabel(_label(data, ex), color=INK, labelpad=8, fontsize=11, weight="bold")
        for j, (key, label) in enumerate([("gl_distance_m", "Mean contour distance (m)"),
                ("activity_only_rmse", "Melt RMSE with true amplitude (m/yr)"),
                ("amplitude_only_rmse", "Melt RMSE with true mask (m/yr)")]):
            ax = axes[i, j]
            ax.set_title(label, color=INK, weight="bold", fontsize=11.4, loc="left", pad=9)
            years = np.arange(65, 82 if j else 83)
            for arm in ("enkf", "letkf"):
                _line(ax, arm, years, series(data, ex, arm, key, years, mean=j == 0))
            ax.set(xticks=[65, 69, 73, 77, years[-1]], xlim=(64.8, years[-1]+.2))
    for col in (axes[:, :1], axes[:, 1:]):
        top = max(ax.get_ylim()[1] for ax in col.flat)
        for ax in col.flat:
            ax.set_ylim(0, top)
    return fig


def save():
    data = read_data()
    results = list(forecast_table(data))
    with (EVIDENCE/"pig-background-skill.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for label, plot in (("history", plot_history), ("forecast", plot_forecast), ("physics", plot_physics)):
        fig = plot(data)
        for ext in ("png", "pdf"):
            fig.savefig(PAPER/f"figures/pig-background-{label}.{ext}", dpi=175)
        plt.close(fig)


if __name__ == "__main__":
    save()
