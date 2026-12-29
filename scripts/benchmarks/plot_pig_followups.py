"""Visual comparisons of paired PIG experiments using archived scores."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PAPER = Path(__file__).resolve().parents[2]/"docs/paper"
INK, TEXT, LIGHT = "#163344", "#425E70", "#D9E4E9"
STYLES = {"enkf": ("EnKF", "#006B90", "o"), "letkf": ("LETKF", "#C24C10", "^")}
GROUPS = [(sd, seed, arm) for sd in ("10", "100") for seed in ("137", "211") for arm in STYLES]


def read(file):
    with (PAPER/"evidence"/file).open() as stream:
        return list(csv.DictReader(stream))


def graphic(title, caption, change, metrics, pairs):
    """Show each same-seed change as a line from an open to a filled marker."""
    fig, axes = plt.subplots(1, len(metrics), figsize=(15, 6.2))
    fig.subplots_adjust(left=.152, right=.977, top=.716, bottom=.102, wspace=.26)
    fig.text(.03, .91, title, fontsize=18, weight="bold", color=INK)
    fig.text(.03, .829, caption, fontsize=11.8, color=TEXT)
    legend = [Line2D([], [], color=c, marker=m, ls="none", ms=8, label=name)
              for name, c, m in STYLES.values()]
    legend += [Line2D([], [], color=INK, marker="o", ls="none", ms=7, mec=INK, mew=1.7,
                      mfc=face, label=label) for face, label in (("white", "Original"), (INK, change))]
    fig.legend(handles=legend, loc="upper right", bbox_to_anchor=(.99, .973), ncol=4, frameon=False,
               handletextpad=.12, columnspacing=.9, labelcolor=INK, fontsize=11)
    ypos = [8, 7.25, 6, 5.25, 3.75, 3, 1.75, 1]
    for j, (ax, (name, heading, target)) in enumerate(zip(axes, metrics)):
        ax.set_title(heading, loc="left", color=INK, fontsize=12, weight="bold", pad=11)
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(LIGHT)
        ax.set_ylim(.42, 8.63)
        ax.set_yticks([])
        ax.tick_params(axis="x", colors=TEXT, labelsize=10, length=0, pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=LIGHT, lw=.82)
        ax.axhspan(.42, 4.5, color="#F1F6F8", zorder=-2)
        for y in (2.36, 6.64):
            ax.axhline(y, lw=.7, c=LIGHT, zorder=0)
        if target is not None:
            ax.axvline(target, lw=1.55, c=TEXT, ls=(0, (2, 2)), zorder=1)
        for y, group in zip(ypos, GROUPS):
            sd, seed, arm = group
            label, color, marker = STYLES[arm]
            before, after = pairs[group][name]
            ax.plot([before, after], [y, y], lw=1.85, color=color, zorder=2)
            ax.scatter(before, y, marker=marker, s=92, facecolor="white", edgecolor=color, lw=1.6, zorder=3)
            ax.scatter(after, y, marker=marker, s=39, facecolor=color, edgecolor="none", zorder=4)
            if j == 0:
                ax.text(-.042, y, label, ha="right", va="center", color=color,
                        transform=ax.get_yaxis_transform(), fontsize=10.7, weight="bold")
                if arm == "enkf":
                    ax.text(-.36, y-.375, sd+" m\nSeed "+seed, ha="center", va="center",
                            transform=ax.get_yaxis_transform(), color=TEXT, fontsize=10.6)
        ax.margins(x=.105)
        if name.endswith("coverage90"):
            ax.set_xlim(max(-3, ax.get_xlim()[0]), 102)
        elif name.endswith("rmse") or name.endswith("crps") or name.endswith("ratio"):
            ax.set_xlim(left=min(0, ax.get_xlim()[0]))
        ax.locator_params(axis="x", nbins=5)
    return fig


def matched(file="pig-matched-summary.csv", treatment="trend"):
    data = {(r["sd"], r["seed"], r["arm"], r["policy"]): r
            for r in read(file)}
    return {group: {k: tuple(float(data[(*group, p)][k]) * (100 if k.endswith("coverage90") else 1)
                              for p in ("original", treatment))
                    for k in ("h_rmse", "s_rmse", "speed_rmse", "melt_rmse", "h_crps", "h_ratio",
                              "h_coverage90", "active_coverage90", "active_crps", "active_ratio")}
            for group in GROUPS}


def plot_errors():
    return graphic("Forecast error after the final survey",
                   "Ensemble-mean RMSE over years 66–82, with melt through year 81. Each line connects forecasts from one year-65 analysis.",
                   "Member trends",
                   [("h_rmse", "Thickness (m)", None), ("s_rmse", "Elevation (m)", None),
                    ("speed_rmse", "Speed (m/yr)", None), ("melt_rmse", "Melt (m/yr)", None)], matched())


def plot_uncertainty():
    return graphic("How reliable are the forecasts?",
                   "Lower CRPS is better. Dotted lines mark 90% coverage. Melt scores include only nodes with positive reference melt through year 81.",
                   "Member trends",
                   [("h_crps", "Thickness CRPS (m)", None), ("h_coverage90", "Thickness coverage (%)", 90),
                    ("active_crps", "Active melt CRPS (m/yr)", None),
                    ("active_coverage90", "Active melt coverage (%)", 90)], matched())


def plot_first():
    incoming = {(r["sd"], r["seed"], r["arm"]): r for r in read("pig-arriving-surveys.csv") if r["year"] == "17"}
    old = {(sd, r["seed"], r["arm"], r["year"]): r for r in read("pig-background-physics.csv")
           for sd, ex in (("10", "displaced"), ("100", "stress")) if r["experiment"] == ex}
    new = {(r["sd"], r["seed"], r["arm"], r["year"]): r for r in read("pig-first-melt.csv")
           if r["policy"] == "defer"}
    pairs = {}
    for group in GROUPS:
        pairs[group] = {label: tuple(float(t[(*group, year)][field]) for t in (old, new))
                        for label, year, field in (("melt_rmse", "15", "melt_rmse"),
                                                   ("prior_h_rmse", "17", "prior_h_rmse"),
                                                   ("year25", "25", "prior_h_rmse"))}
        pairs[group]["survey"] = tuple(float(incoming[group][p+"_rmse"]) for p in ("original", "defer"))
    return graphic("Effect of delaying one melt update",
                   "RMSE at the first analysis and before later surveys. Elevation is scored against the incoming observation. Other panels use the reference.",
                   "Deferred",
                   [("melt_rmse", "Melt at 15 (m/yr)", None), ("prior_h_rmse", "Thickness at 17 (m)", None),
                    ("survey", "Elevation at 17 (m)", None), ("year25", "Thickness at 25 (m)", None)], pairs)


def plot_bounded():
    return graphic("Five years after the final elevation survey",
                   "Years 66–70. Both runs use identical random forcing. Filled markers apply a one-time constraint to thickness at year 65.",
                   "Constrained",
                   [("h_rmse", "Thickness (m)", None), ("s_rmse", "Elevation (m)", None),
                    ("speed_rmse", "Speed (m/yr)", None), ("melt_rmse", "Melt (m/yr)", None)],
                   matched("pig-bounded-summary.csv", "bounded_surface"))


def replication_pairs():
    """Pair the four EnKF starts against their own untreated forecasts."""
    old = {(r["seed"], r["year"]): r for r in read("pig-background-physics.csv")
           if r["experiment"] == "stress" and r["arm"] == "enkf"}
    new = {(r["seed"], r["year"]): r for r in read("pig-first-melt.csv")
           if r["sd"] == "100" and r["arm"] == "enkf" and r["policy"] == "defer"}
    for r in read("pig-enkf-replication.csv"):
        target = {"replay": old, "defer": new}[r["policy"]]
        target[r["seed"], r["year"]] = r
    return old, new


def plot_replication():
    before, after = replication_pairs()
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.55))
    fig.subplots_adjust(left=.135, right=.98, bottom=.15, top=.665, wspace=.25)
    fig.text(.026, .89, "EnKF  /  Delaying the first melt update", color=INK, weight="bold", fontsize=17)
    fig.text(.026, .786, "Forecast RMSE just before the next two surveys. All four 100 m starts use the same observations. Lower values are better.",
             color=TEXT, fontsize=11.5)
    color = STYLES["enkf"][1]
    fig.legend(handles=[Line2D([], [], color=color, marker="o", ls="none", ms=8, mec=color,
                               mfc=face, mew=1.6, label=label)
                        for face, label in (("white", "Joint update"), (color, "Deferred melt"))],
               loc="upper right", bbox_to_anchor=(.986, .97), ncol=2, frameon=False,
               labelcolor=INK, fontsize=11)
    for j, ax in enumerate(axes):
        year = "17" if j % 2 == 0 else "19"
        metric, name = ("prior_h_rmse", "Thickness (m)") if j < 2 else ("prior_melt_rmse", "Melt (m/yr)")
        ax.set_title(f"{name}  ·  Year {year}", loc="left", color=INK, fontsize=11.5, weight="bold", pad=12)
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(LIGHT)
        ax.set_yticks([])
        ax.tick_params(axis="x", colors=TEXT, labelsize=10, length=0, pad=8)
        ax.grid(axis="x", color=LIGHT)
        ax.axhspan(-.5, 1.5, color="#EEF5F8", zorder=-2)
        ax.set_ylim(-.5, 3.5)
        for seed, y in zip(("137", "211", "307", "401"), (3, 2, 1, 0)):
            x, z = (float(t[seed, year][metric]) for t in (before, after))
            ax.plot([x, z], [y, y], c=color, lw=1.9, zorder=2)
            ax.scatter(x, y, s=91, fc="white", ec=color, lw=1.8, zorder=3)
            ax.scatter(z, y, s=45, fc=color, ec="none", zorder=4)
            if j == 0:
                label = ("Original" if y > 1 else "Repeat") + "  ·  " + seed
                ax.text(-.055, y, label, ha="right", va="center", color=TEXT,
                        transform=ax.get_yaxis_transform(), fontsize=10.8)
        if j % 2:
            left = axes[j-1]
            limit = max(left.get_xlim()[1], ax.get_xlim()[1]) * 1.04
            for panel in (left, ax):
                panel.set_xlim(0, limit)
                panel.locator_params(axis="x", nbins=5)
    return fig


if __name__ == "__main__":
    for label, draw in (("first", plot_first), ("errors", plot_errors), ("uncertainty", plot_uncertainty),
                        ("replication", plot_replication), ("bounded", plot_bounded)):
        figure = draw()
        for fmt in ("pdf", "png"):
            figure.savefig(PAPER/f"figures/pig-followup-{label}.{fmt}", dpi=165)
        plt.close(figure)
