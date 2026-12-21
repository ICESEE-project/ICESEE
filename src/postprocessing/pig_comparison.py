"""Uniform-node diagnostics from the paired 48-member PIG checkpoint scores."""
import json
from pathlib import Path

import numpy as np


FIELDS = {"h": "Thickness (m)", "s": "Surface elevation (m)", "basal_melt_field": "Basal melt (m/yr)"}
RUNS = {"baseline": "Original EnKF", "paired_enkf": "Revised EnKF", "candidate": "LETKF"}
PAIR = ("paired_enkf", "candidate")
YEARS = [*range(15, 66, 2), 70, 75, 80, 82]
ARCHIVE = Path(__file__).resolve().parents[2] / "docs/paper/evidence/pig-paired-y82-17395118.json"


def validate_record(record):
    """Reject partial, swapped or unpaired results before comparing the filters."""
    try:
        runs = record["runs"]
        rows = record["results"]
        if (record["status"] != "passed" or record["weighting"] != "uniform nodes"
                or record["through_year"] != 82 or record["full_horizon"] is not True
                or record["analysis_events_scored"] != 26 or not record["truth_sha256"]
                or [row["year"] for row in rows] != YEARS):
            raise ValueError("Expected the complete 82-year uniform-node PIG scores")
        if [runs[key]["filter"] for key in RUNS] != ["EnKF", "EnKF", "LETKF"]:
            raise ValueError("Expected original and revised EnKF and paired LETKF")
        obs = runs["paired_enkf"]["observation_sha256"]
        if not obs or obs != runs["candidate"]["observation_sha256"]:
            raise ValueError("Mismatched observations between filters")
        for row in rows:
            for key in RUNS:
                if row[key]["did_analysis"] is not (row["year"] <= 65):
                    raise ValueError("Mismatched analysis dates")
                for name in FIELDS:
                    metrics = row[key]["fields"][name]
                    error, spread, bias = (metrics[k] for k in
                                           ("ensemble_mean_rmse", "rms_member_sd", "ensemble_mean_bias"))
                    if not np.isfinite([error, spread, bias]).all() or error <= 0 or spread < 0:
                        raise ValueError(f"Invalid {name} metrics for {key} at year {row['year']}")
    except (KeyError, TypeError) as exc:
        raise ValueError("Malformed PIG comparison") from exc


def load_scores(path=ARCHIVE):
    record = json.loads(Path(path).read_text())
    validate_record(record)
    return record


def _series(record, key, field, metric="ensemble_mean_rmse"):
    return np.array([row[key]["fields"][field][metric] for row in record["results"]])


def rmse_summary(record):
    """Report reductions with explicit denominators, using unrounded errors."""
    validate_record(record)
    lines = ["Year  Field                      Original EnKF   Revised EnKF    LETKF   Original → revised   Revised → LETKF"]
    for year in (65, 82):
        for field, label in FIELDS.items():
            original, revised, local = (_series(record, key, field)[YEARS.index(year)] for key in RUNS)
            lines.append(f"{year:4}  {label:26} {original:12.3f} {revised:14.3f} {local:8.3f}"
                         f" {100 * (1 - revised / original):17.1f}% {100 * (1 - local / revised):16.1f}%")
    lines.append("\nLower RMSE over 26 analysis dates        Revised EnKF    LETKF    Ties")
    for field, label in FIELDS.items():
        a, b = (_series(record, key, field)[:26] for key in PAIR)
        lines.append(f"{label:40} {sum(a < b):12} {sum(b < a):8} {sum(a == b):7}")
    return "\n".join(lines)


def plot_scores(record, run=None):
    """Compare the revised pair, or show one filter's errors, spread and bias."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    validate_record(record)
    if run is not None and run not in PAIR:
        raise ValueError(f"Choose a revised filter from {PAIR}")
    both = run is None
    styles = {"paired_enkf": ("#006D91", "o"), "candidate": ("#B94715", "^")}
    ink = "#1B3244"
    fig, axes = plt.subplots(2, 3, sharex=True, figsize=(12, 6.3))
    fig.subplots_adjust(left=.078, right=.986, top=.80, bottom=.105, wspace=.22, hspace=.2)
    heading = "Revised EnKF and LETKF" if both else RUNS[run]
    fig.text(.078, .938, f"Pine Island Glacier   /   {heading}", color=ink, weight="bold", fontsize=15)
    note = ("Dotted line marks spread equal to RMSE." if both else
            "Positive bias means the ensemble mean exceeds the reference.")
    fig.text(.078, .878, "Shading marks the free forecast after year 65.  " + note, color=ink, fontsize=10)
    for col, (field, label) in enumerate(FIELDS.items()):
        upper, lower = axes[:, col]
        upper.set_title(label, loc="left", fontsize=11, weight="bold", color=ink)
        for ax in (upper, lower):
            ax.set_xlim(14, 83)
            ax.set_xticks([15, 25, 35, 45, 55, 65, 82])
            ax.axvspan(65, 83, color="#E7F0F4", zorder=0)
            ax.grid(axis="y", color="#D4DFE5", lw=.65)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color("#99AAB4")
            ax.tick_params(which="both", length=0, colors="#384F60")
        upper.set_ylim(bottom=0, auto=True)
        lower.axhline(1 if both else 0, color="#465B6B", ls=":", lw=1.5)
        errors = {k: _series(record, k, field) for k in PAIR}
        spreads = {k: _series(record, k, field, "rms_member_sd") for k in PAIR}
        biases = {k: _series(record, k, field, "ensemble_mean_bias") for k in PAIR}

        def line(axis, series, name, color, marker, style="-"):
            axis.plot(YEARS, series, label=name, color=color, marker=marker,
                      markersize=4, linewidth=1.65, linestyle=style)

        if both:
            for key in PAIR:
                line(upper, errors[key], RUNS[key], *styles[key])
                line(lower, spreads[key] / errors[key], RUNS[key], *styles[key])
            ratios = np.array([spreads[k] / errors[k] for k in PAIR])
            if ratios.min() > 0:
                lower.set_yscale("log")
                lower.set_yticks([1, 2, 5, 10, 20, 50])
                lower.set_ylim(min(.8, .9 * ratios.min()), max(2.5, 1.2 * ratios.max()))
                lower.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
                lower.minorticks_off()
            limit = max(e.max() for e in errors.values())
        else:
            line(upper, errors[run], "RMSE", *styles[run])
            line(upper, spreads[run], "RMS spread", "#616D7E", "s", "--")
            line(lower, biases[run], "Mean bias", *styles[run])
            # Use identical limits for the two standalone figures in each field.
            limit = max(v.max() for v in (*errors.values(), *spreads.values()))
            extent = max(np.abs(b).max() for b in biases.values()) or 1
            lower.set_ylim(-1.12 * extent, 1.12 * extent)
        upper.set_ylim(0, limit * 1.1)
    axes[0, 0].set_ylabel("Ensemble mean RMSE" if both else "RMSE and RMS spread", color=ink)
    axes[1, 0].set_ylabel("Spread / RMSE" if both else "Mean bias", color=ink)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, ncol=2,
               loc="upper right", bbox_to_anchor=(.995, .99), labelcolor=ink)
    fig.text(.53, .025, "Model year", ha="center", color=ink)
    return fig
