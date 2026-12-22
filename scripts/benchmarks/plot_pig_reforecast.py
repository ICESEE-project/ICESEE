"""Figures and pooled estimates for the paired Pine Island Glacier forecasts."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
import numpy as np

PAPER = Path(__file__).resolve().parents[2] / "docs/paper"
AUDIT = PAPER / "evidence/pig-reforecast.csv"
ANNUAL = PAPER / "evidence/pig-reforecast-annual.csv"
SEEDS = (137, 211)
FILTERS = {"enkf": "EnKF", "letkf": "LETKF"}
MELT = "basal_melt_field"
FIELDS = {"h": "Thickness (m)", "s": "Surface elevation (m)", MELT: "Basal melt (m/yr)"}
STYLES = {
    "replay": ("Original forecast", "#627487", "s", "--"),
    "reduced": ("Quarter noise", "#08749E", "o", "-"),
    "stationary": ("Bounded noise", "#BC550C", "^", "-"),
    "fitted": ("One fitted trend", "#7240A3", "D", "-"),
    "trend": ("Member trends", "#008264", "v", "--"),
}
INK, SUB = "#162F42", "#435C6E"


def read_scores(path, *, annual=False):
    """Require complete, paired series. The final melt forcing aligns with year 81.95."""
    records = {}
    with path.open() as src:
        for row in csv.DictReader(src):
            key = (row["filter"], row["field"], row["policy"], int(row["seed"]), int(row["year"]))
            if key in records:
                raise ValueError(f"Duplicate score {key}")
            metrics = ["rmse", "spread", "bias"]
            if not annual:
                metrics += ["crps", "coverage90", "width90", "constant_fraction"]
            data = {k: float(row[k]) for k in metrics}
            if any(not np.isfinite(v) or (k != "bias" and v < 0) for k, v in data.items()):
                raise ValueError(f"Invalid score {key}")
            records[key] = data
    years = range(66, 83) if annual else (70, 75, 80, 82)
    expected = {(a, f, p, s, y) for a in FILTERS for f in FIELDS for p in STYLES
                for s in SEEDS for y in years if y != 82 or f != MELT}
    if annual:
        expected.update((a, f, "analysis", s, 65) for a in FILTERS for f in FIELDS for s in SEEDS)
    if records.keys() != expected:
        raise ValueError(f"Unmatched score or date in {path}")
    return records


def pooled(records, alg, field, policy, seeds=SEEDS):
    data = [v for (a, f, p, s, _), v in records.items()
            if (a, f, p) == (alg, field, policy) and s in seeds]
    result = {}
    for key in data[0]:
        values = np.array([row[key] for row in data])
        result[key] = np.sqrt(np.mean(values**2)) if key in ("rmse", "spread") else values.mean()
    result["ratio"] = result["spread"] / result["rmse"]
    return result


def _heading(fig, title, subtitle):
    fig.text(.032, .935, title, fontsize=19, weight="bold", color=INK)
    fig.text(.032, .876, subtitle, fontsize=11.5, color=SUB)
    handles = [Line2D([], [], color=color, marker=m, ls=ls, lw=2.1, ms=6, label=label)
               for label, color, m, ls in STYLES.values()]
    fig.legend(handles=handles, ncol=5, frameon=False, loc="center left",
               bbox_to_anchor=(.023, .818), fontsize=11.5, labelcolor=INK, columnspacing=1.55)


def _axes(ax, axis):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, labelsize=10, colors=SUB, pad=6)
    ax.grid(axis=axis, color="#D9E2E8", lw=.8)
    ax.set_axisbelow(True)


def plot_annual():
    """Annual RMSE from the common last analysis for each filter."""
    records = read_scores(ANNUAL, annual=True)
    fig, axes = plt.subplots(2, 3, figsize=(13.4, 7.5), sharey="col")
    fig.subplots_adjust(left=.097, right=.974, top=.715, bottom=.127, wspace=.22, hspace=.31)
    _heading(fig, "Pine Island Glacier   /   Forecast error after the last survey",
             "Annual RMSE of the ensemble mean across two seeds. Compare each row with its own original forecast.")
    for j, (field, title) in enumerate(FIELDS.items()):
        years = np.arange(65, 82 if field == MELT else 83)
        for i, (alg, name) in enumerate(FILTERS.items()):
            ax = axes[i, j]
            _axes(ax, "y")
            if i == 0:
                ax.set_title(title, loc="left", fontsize=13, color=INK, weight="bold", pad=10)
            if j == 0:
                ax.set_ylabel(name, color=INK, weight="bold", fontsize=13, labelpad=12)
            for policy, (label, color, marker, style) in STYLES.items():
                errors = [[records[alg, field, "analysis" if y == 65 else policy, seed, y]["rmse"]
                           for y in years] for seed in SEEDS]
                curve = np.sqrt(np.mean(np.square(errors), axis=0))
                ax.plot(years, curve, color=color, lw=2.1, ls=style, label=label, marker=marker,
                        markevery=[int(k) for k in np.where(np.isin(years, [70, 75, 80, 82]))[0]],
                        ms=5.6, markeredgewidth=.45, markeredgecolor="white")
            ax.scatter(65, curve[0], s=26, color=INK, zorder=5)
            ax.set_xticks([65, 70, 75, 80] + ([] if field == MELT else [82]))
            ax.set_xlim(64.6, 82.5)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
        axes[0, j].set_ylim(bottom=0)
    fig.text(.097, .033, "Model year", color=INK, weight="bold", fontsize=11)
    fig.text(.235, .033, "Year 65 is the final analysis. The last annual reference for melt is year 81.",
             color=SUB, fontsize=10.6)
    return fig


def plot_comparison(metric):
    """Show two seed estimates and the pooled estimate at the selected dates."""
    title, note = {
        "rmse": ("Ensemble mean error", "Lower RMSE is better."),
        "crps": ("Forecast distribution error", "Lower continuous ranked probability score (CRPS) is better."),
        "ratio": ("Ensemble spread relative to error",
                  "The dotted line marks equal spread and RMSE. A large ratio can also arise from a small RMSE."),
    }[metric]
    scores = read_scores(AUDIT)
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 6.5), sharey=True)
    fig.subplots_adjust(left=.092, right=.98, top=.70, bottom=.15, wspace=.155)
    _heading(fig, "Pine Island Glacier   /   " + title, note)
    for ax, (field, label) in zip(axes, FIELDS.items()):
        _axes(ax, "x")
        ax.set_title(label.split(" (")[0] if metric == "ratio" else label,
                     fontsize=13, weight="bold", color=INK, loc="left", pad=10)
        ax.axhline(0, lw=.8, color="#BAC9D1")
        if metric == "ratio":
            ax.axvline(1, ls=":", color=INK, lw=1.7)
        limit = 0.
        values = []
        for i, alg in enumerate(FILTERS):
            for j, (policy, (_, color, marker, _)) in enumerate(STYLES.items()):
                y = len(STYLES) - (len(STYLES)+1)*i - j
                pair = [pooled(scores, alg, field, policy, (seed,))[metric] for seed in SEEDS]
                value = pooled(scores, alg, field, policy)[metric]
                limit = max(limit, *pair, value)
                ax.plot(pair, [y, y], color=color, lw=1.7, marker="|", ms=7)
                ax.scatter(value, y, s=55, color=color, marker=marker, zorder=3, ec="white", lw=.55)
                values.append((max(*pair, value), y, value))
        for right, y, value in values:
            ax.text(right+.035*limit, y, f"{value:.2f}" if metric == "ratio" else f"{value:.3f}",
                    va="center", color=INK, fontsize=10.4)
        ax.set_xlim(0, limit*1.29)
        ax.set_ylim(-len(STYLES)-.7, len(STYLES)+.7)
        ax.set_yticks([(len(STYLES)+1)/2, -(len(STYLES)+1)/2], FILTERS.values(), weight="bold", color=INK, fontsize=12)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    fig.text(.039, .038, "Markers pool both seeds. Lines span the two seed estimates. Scored years are 70, 75, 80 and 82 for geometry, and 70, 75 and 80 for melt.",
             color=SUB, fontsize=10.5)
    return fig


def plot_melt_coverage():
    """Assess melt interval coverage on identical positive-reference nodes."""
    with (PAPER / "evidence/pig-reforecast-melt-regions.csv").open() as src:
        records = [r for r in csv.DictReader(src) if r["region"] == "active"]
    indices = {(r["filter"], r["policy"], int(r["seed"]), int(r["year"])) for r in records}
    expected = {(a, p, s, y) for a in FILTERS for p in STYLES for s in SEEDS for y in (70, 75, 80)}
    if indices != expected or len(records) != len(expected):
        raise ValueError("Unmatched regional melt scores")
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 6.5), sharey=True)
    fig.subplots_adjust(left=.092, right=.979, top=.70, bottom=.15, wspace=.16)
    _heading(fig, "Pine Island Glacier   /   Uncertainty where melting occurs",
             "Only locations with positive reference melt are included. The dotted line marks nominal 90% coverage.")
    for j, (ax, title) in enumerate(zip(axes, ("Coverage (%)", "Interval width (m/yr)", "Mean bias (m/yr)"))):
        _axes(ax, "x")
        ax.set_title(title, fontsize=13, weight="bold", color=INK, loc="left", pad=10)
        ax.axhline(0, lw=.8, color="#BAC9D1")
        if j != 1:
            ax.axvline(90 if j == 0 else 0, ls=":", color=INK, lw=1.6)
        for i, alg in enumerate(FILTERS):
            for k, (policy, (_, color, marker, _)) in enumerate(STYLES.items()):
                y = len(STYLES) - (len(STYLES)+1)*i - k
                field = ("coverage90", "width90", "bias")[j]
                rows = [r for r in records if r["filter"] == alg and r["policy"] == policy]

                def mean(sample):
                    value = np.average([float(r[field]) for r in sample], weights=[int(r["nodes"]) for r in sample])
                    return value*100 if j == 0 else value

                value = mean(rows)
                pair = [mean([r for r in rows if int(r["seed"]) == s]) for s in SEEDS]
                ax.plot(pair, [y, y], color=color, lw=1.7, marker="|", ms=7)
                ax.scatter(value, y, s=55, color=color, marker=marker, zorder=3, ec="white", lw=.55)
                ax.text(max(*pair, value)+(4, .8, .02)[j], y, f"{value:.1f}" if j == 0 else f"{value:.2f}",
                        va="center", color=INK, fontsize=10)
        ax.set_xlim(*[(-2, 132), (0, 28), (-.55, .23)][j])
        ax.set_ylim(-len(STYLES)-.7, len(STYLES)+.7)
        ax.set_yticks([(len(STYLES)+1)/2, -(len(STYLES)+1)/2], FILTERS.values(),
                      color=INK, weight="bold", fontsize=12)
        ax.set_xticks([[0, 25, 50, 75, 100], [0, 5, 10, 15, 20, 25], [-.5, -.3, -.1, 0, .2]][j])
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    fig.text(.039, .038, "Markers pool active nodes in years 70, 75 and 80. Lines span the two seed estimates. Negative bias means melt is underestimated.",
             color=SUB, fontsize=10.5)
    return fig


if __name__ == "__main__":
    for key in ("annual", "rmse", "ratio", "crps", "coverage"):
        fig = {"annual": plot_annual, "coverage": plot_melt_coverage}.get(key, lambda: plot_comparison(key))()
        for ext in ("png", "pdf"):
            fig.savefig(PAPER / f"figures/pig-reforecast-{key}.{ext}", dpi=170,
                        metadata={"CreationDate": None} if ext == "pdf" else {})
        plt.close(fig)
