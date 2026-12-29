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


def plot_long():
    """Show the annual errors without counting the five repeated years twice."""
    records = read("pig-long-annual.csv")
    lookup = {(r["sd"], r["seed"], r["arm"], r["policy"], int(r["year"])): float(r["h_rmse"])
              for r in records}
    if len(lookup) != len(records) or len(records) != 272:
        raise ValueError("Expected the eight complete paired forecasts")
    fig, axes = plt.subplots(2, 4, figsize=(15, 7.3), sharex=True, sharey="row")
    fig.subplots_adjust(left=.08, right=.978, top=.775, bottom=.137, hspace=.29, wspace=.145)
    fig.text(.025, .919, "Thickness after the last survey", fontsize=19, color=INK, weight="bold")
    fig.text(.025, .855, "Ensemble-mean RMSE in metres. Shading marks the five years tested first. The following 12 years show whether the gain lasts.",
             fontsize=11.7, color=TEXT)
    fig.legend(handles=[Line2D([], [], color=c, marker=m, lw=2, ms=6, label=label)
                        for label, c, m in STYLES.values()] +
               [Line2D([], [], color=INK, lw=2, label=name, ls=style)
                for name, style in (("Original", "--"), ("Constrained", "-"))],
               bbox_to_anchor=(.991, .977), loc="upper right", ncol=4, frameon=False,
               labelcolor=INK, fontsize=11.5, columnspacing=1.15)
    years = list(range(66, 83))
    for i, sd in enumerate(("10", "100")):
        for j, (seed, arm) in enumerate((s, a) for s in ("137", "211") for a in STYLES):
            label, color, marker = STYLES[arm]
            ax = axes[i, j]
            if i == 0:
                ax.set_title(f"{label}   /   Seed {seed}", fontsize=12.5, color=color, weight="bold", pad=12)
            if j == 0:
                ax.set_ylabel(f"{sd} m start\nRMSE (m)", color=INK, fontsize=11.5, labelpad=9)
            ax.axvspan(65.6, 70.5, color="#E9F1F5", zorder=-1)
            for policy in ("original", "bounded_long"):
                original = policy == "original"
                ax.plot(years, [lookup[sd, seed, arm, policy, y] for y in years],
                        c=color, lw=1.95, ls="--" if original else "-", marker=marker, ms=5,
                        mfc="white" if original else color, markevery=2, alpha=.83 if original else 1.)
            ax.set_xlim(65.6, 82.6)
            ax.set_ylim(0, 1.09 * max(v for k, v in lookup.items() if k[0] == sd))
            ax.set_xticks([66, 70, 74, 78, 82])
            ax.grid(axis="y", lw=.72, color=LIGHT)
            ax.tick_params(axis="both", color=LIGHT, labelsize=10, labelcolor=TEXT)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.spines["bottom"].set_color(LIGHT)
    fig.text(.53, .041, "Model year", ha="center", fontsize=12, color=INK)
    return fig


def plot_site():
    """Resolve local thickness, the remaining mesh and signed volume error."""
    from math import sqrt
    data = read("pig-long-site.csv")
    by_key = {(r["seed"], r["policy"], int(r["year"])): r for r in data}
    if len(data) != 68 or len(by_key) != 68:
        raise ValueError("Expected two complete pairs of fixed-site forecasts")
    fig, axes = plt.subplots(2, 3, figsize=(14.7, 7.2), sharex=True)
    fig.subplots_adjust(left=.104, right=.976, top=.773, bottom=.124, hspace=.25, wspace=.26)
    fig.text(.023, .919, "Where did the thickness error change?", fontsize=18, color=INK, weight="bold")
    fig.text(.023, .851, "100 m LETKF starts. The middle column excludes vertex 30879 and its six neighbors. Volume includes the full mesh.",
             fontsize=11.7, color=TEXT)
    legend = []
    years = list(range(66, 83))
    for i, seed in enumerate(("137", "211")):
        for j, heading in enumerate(("Thickness at 30879 (m)", "Remaining mesh RMSE (m)", "Volume error (km³)")):
            ax = axes[i, j]
            if i == 0:
                ax.set_title(heading, fontsize=12.5, loc="left", pad=13, color=INK, weight="bold")
            if j == 0:
                ax.set_ylabel(f"Seed {seed}", labelpad=11, fontsize=12, weight="bold", color=INK)
                truth = [float(by_key[seed, "original", y]["site_ref"]) for y in years]
                ref, = ax.plot(years, truth, color="#207567", lw=4.2, label="Reference")
                if i == 0:
                    legend.append(ref)
            if j == 2:
                ax.axhline(0, c=TEXT, lw=1.15, ls=(0, (2, 2)))
            for policy, label, color, marker in (("original", "Original", "#465E76", "o"),
                                                  ("bounded_long", "Constrained", "#BA460A", "^")):
                values = []
                for y in years:
                    r = by_key[seed, policy, y]
                    outside = sqrt(float(r["outside_sse"])/(54123 - 1 - int(r["neighbors"])))
                    values.append((float(r["site_h"]), outside, float(r["volume_bias_km3"]))[j])
                line, = ax.plot(years, values, label=label, color=color, lw=1.85, marker=marker, ms=5.7,
                                mfc="white" if policy == "original" else color,
                                markevery=(0 if policy == "original" else 1, 2),
                                ls="--" if policy == "original" else "-")
                if i == 0 and j == 0:
                    legend.append(line)
            ax.set_xlim(65.6, 82.6)
            if j == 0 and i == 0:
                ax.set_ylim(0, 700)
            if j == 0 and i == 1:
                ax.ticklabel_format(axis="y", useOffset=False)
            if j == 1:
                ax.set_ylim(bottom=0)
            ax.locator_params(axis="y", nbins=5)
            ax.set_xticks([66, 70, 74, 78, 82])
            ax.grid(axis="y", lw=.8, color=LIGHT)
            ax.tick_params(colors=TEXT, labelsize=10, length=0, pad=6)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.spines["bottom"].set_color(LIGHT)
    fig.legend(handles=legend, bbox_to_anchor=(.988, .978), loc="upper right", ncol=3, frameon=False,
               labelcolor=INK, fontsize=11.5)
    fig.text(.54, .037, "Model year", ha="center", color=INK, fontsize=12)
    return fig


if __name__ == "__main__":
    for label, draw in (("first", plot_first), ("errors", plot_errors), ("uncertainty", plot_uncertainty),
                        ("replication", plot_replication), ("bounded", plot_bounded),
                        ("long", plot_long), ("site", plot_site)):
        figure = draw()
        for fmt in ("pdf", "png"):
            figure.savefig(PAPER/f"figures/pig-followup-{label}.{fmt}", dpi=165)
        plt.close(figure)
