"""Uniform-node diagnostics from the paired 48-member PIG checkpoint scores."""
import csv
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


def load_original(record, directory=ARCHIVE.parent):
    """Align original forecasts and accepted updates with verified checkpoint scores."""
    validate_record(record)
    directory = Path(directory)
    partial = json.loads((directory / "pig-original-letkf-y35.json").read_text())
    if (partial["status"] != "verified_partial" or partial["weighting"] != record["weighting"]
            or partial["truth_sha256"] != record["truth_sha256"]
            or partial["runs"]["enkf"]["params_sha256"] != record["runs"]["baseline"]["params_sha256"]
            or partial["first_forecast_matched"] is not True or partial["radius_km"] != 50
            or partial["rejected_year"] != 37 or partial["last_analysis_year"] != 35
            or [row["year"] for row in partial["results"]] != YEARS[:11]):
        raise ValueError("Expected original 50 km LETKF scores through year 35")
    rows = {"enkf": [r["baseline"] for r in record["results"]], "letkf": partial["results"]}
    with (directory / "pig-original-analyses.csv").open(newline="") as source:
        events = list(csv.DictReader(source))
    out = {}
    for name, saved in rows.items():
        years = YEARS[:len(saved)]
        analysis = [year for year, row in zip(years, saved) if row["did_analysis"]]
        if analysis != [y for y in years if y <= 65]:
            raise ValueError("Unexpected original observation schedule")
        out[name] = {}
        for field in FIELDS:
            data = [r for r in events if r["filter"] == name and r["field"] == field]
            if [int(r["year"]) for r in data] != analysis:
                raise ValueError("Missing or duplicated original analysis")
            series = {"years": years, "analysis_years": analysis}
            for label, metric in (("rmse", "ensemble_mean_rmse"), ("rms_sd", "rms_member_sd")):
                values = np.array([r["fields"][field][metric] for r in saved])
                balanced = np.array([float(r["analysis_" + label]) for r in data])
                prior = np.array([float(r["prior_" + label]) for r in data])
                if (not np.allclose(values[:len(data)], balanced, rtol=1e-10, atol=1e-12)
                        or any(not np.isfinite(x).all() or (x <= 0).any() for x in (values, prior))):
                    raise ValueError("Original diagnostics disagree with the checkpoint scores")
                series[label], series["prior_" + label] = values, prior
            out[name][field] = series
    return out


def plot_original(record, original, run=None):
    """Four trajectories or one original run with its pre-update forecasts."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator

    if run not in (None, "enkf", "letkf"):
        raise ValueError("Expected enkf or letkf")
    partial = run == "letkf"
    ink = "#1B3244"
    title = {None: "Original and revised runs", "enkf": "Original EnKF",
             "letkf": "Original LETKF   /   50 km"}[run]
    caption = ("The year-37 update was rejected. The last accepted analysis was year 35."
               if partial else "Shading marks the free forecast after year 65.")
    if run is None:
        caption += "  The original LETKF stops at year 35 before its rejected year-37 update."
    fig, axes = plt.subplots(2, 3, sharex=True, figsize=(12, 6.5))
    fig.subplots_adjust(left=.078, right=.986, top=.765, bottom=.105, wspace=.23, hspace=.2)
    fig.text(.078, .945, title, color=ink, weight="bold", fontsize=15)
    fig.text(.078, .889, caption, color=ink, fontsize=10)
    for col, (field, label) in enumerate(FIELDS.items()):
        upper, lower = axes[:, col]
        upper.set_title(label, loc="left", fontsize=11, color=ink, weight="bold")
        for ax in (upper, lower):
            if partial:
                ax.set_xlim(14.5, 37.5)
                ax.set_xticks([15, 19, 23, 27, 31, 35, 37])
                ax.axvline(37, color="#9A3840", ls="--", lw=1)
            else:
                ax.set_xlim(14, 83)
                ax.set_xticks([15, 25, 35, 45, 55, 65, 82])
                ax.axvspan(65, 83, color="#E7F0F4", zorder=0)
            ax.grid(axis="y", color="#D4DFE5", lw=.65)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color("#99AAB4")
            ax.tick_params(which="both", length=0, colors="#384F60")
            if ax is lower and partial:
                ax.set_yticks([.2, .4, .6, .8, 1., 1.2, 1.4, 1.6])
                ax.set_ylim(.15, 1.7)
            elif ax is lower or run is None:
                ax.set_yscale("log")
                ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5), numticks=20))
                ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
                ax.minorticks_off()
        lower.axhline(1, color="#465B6B", ls=":", lw=1.5)
        def draw(years, error, spread, name, color, marker, style):
            for ax, data in ((upper, error), (lower, spread / error)):
                ax.plot(years, data, label=name, color=color, marker=marker,
                        markersize=4, linewidth=1.6, linestyle=style)

        if run is None:
            for key, name, color, marker in [("enkf", "Original EnKF", "#64748B", "s"),
                                              ("letkf", "Original LETKF", "#82458C", "D")]:
                d = original[key][field]
                draw(d["years"], d["rmse"], d["rms_sd"], name, color, marker, "--")
            for key, color, marker in [("paired_enkf", "#006D91", "o"), ("candidate", "#B94715", "^")]:
                draw(YEARS, _series(record, key, field), _series(record, key, field, "rms_member_sd"),
                     "Revised LETKF" if key == "candidate" else RUNS[key], color, marker, "-")
        else:
            d = original[run][field]
            years = d["analysis_years"]
            n = len(years)
            draw(years, d["prior_rmse"], d["prior_rms_sd"], "Prior forecast", "#607487", "s", "--")
            draw(years, d["rmse"][:n], d["rms_sd"][:n], "Accepted analysis",
                 "#82458C" if partial else "#006D91", "o", "-")
            if not partial:
                # The year-65 analysis initializes the unobserved forecast.
                for ax, series in ((upper, d["rmse"]), (lower, d["rms_sd"] / d["rmse"])):
                    ax.plot(d["years"][n-1:n+1], series[n-1:n+1], color="#B94715", lw=1.6)
                draw(d["years"][n:], d["rmse"][n:], d["rms_sd"][n:], "Free forecast", "#B94715", "^", "-")
            upper.set_ylim(bottom=0)
    axes[0, 0].set_ylabel("Ensemble mean RMSE", color=ink)
    axes[1, 0].set_ylabel("Spread / RMSE", color=ink)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, ncol=4, loc="upper left",
               bbox_to_anchor=(.067, .875), labelcolor=ink)
    fig.text(.53, .025, "Model year", ha="center", color=ink)
    return fig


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


def plot_melt_support(record, path=ARCHIVE.parent / "pig-melt-timing.csv"):
    """Show melt activity disagreement and its contribution to spatial error."""
    import matplotlib.pyplot as plt

    validate_record(record)
    with Path(path).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 2 * len(YEARS):
        raise ValueError("Expected one row per filter and date")
    fig, axes = plt.subplots(2, 2, figsize=(12, 6.6), sharex=True, layout="constrained")
    for key, label, color, marker in (("paired_enkf", "EnKF", "#006990", "o"),
                                      ("candidate", "LETKF", "#b74711", "^")):
        data = [r for r in rows if r["filter"] == label]
        if ([int(r["year"]) for r in data] != YEARS or data[-1]["melt_rmse"]
                or not np.allclose([float(r["saved_melt_rmse"]) for r in data],
                                   _series(record, key, "basal_melt_field"), rtol=1e-10, atol=1e-12)):
            raise ValueError("Melt audit and archived results disagree")
        current = data[:-1]  # The reference has no forcing sample after year 82.
        fraction = np.array([int(r["mixed_nodes"]) / int(r["nodes"]) for r in current])
        rmse = np.array([float(r["melt_rmse"]) for r in current])
        share = np.array([float(r["melt_mixed_mse_fraction"]) for r in current])
        h_share = np.array([float(r["h_mixed_mse_fraction"]) for r in current])
        if not all(np.all((v >= 0) & (v <= 1)) for v in (fraction, share, h_share)):
            raise ValueError("Invalid error partition")
        for ax, y in zip(axes.flat, (100*fraction, rmse, 100*share, 100*h_share)):
            ax.plot(YEARS[:-1], y, label=RUNS[key], color=color, marker=marker, ms=4, lw=1.7)
    for i, (ax, title) in enumerate(zip(axes.flat, (
            "Nodes with disagreement on melt activity (%)", "Time-aligned melt RMSE (m/yr)",
            "Share of melt squared error at those nodes (%)", "Share of thickness squared error there (%)"))):
        ax.set_title(title, loc="left", fontsize=11, weight="bold")
        ax.axvspan(65, 80, facecolor="#e5eff3", zorder=-2)
        ax.grid(axis="y", color="#d5dfe4", lw=.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticks([15, 25, 35, 45, 55, 65, 75, 80])
        ax.set_xlim(14, 81)
        ax.set_ylim(bottom=0, top=105 if i >= 2 else None)
    axes[0, 0].legend(frameon=False, loc="upper left", fontsize=9)
    fig.supxlabel("Model year     ·     Shading marks the free forecast after year 65", fontsize=11)
    return fig


def surface_innovations(path=ARCHIVE.parent / "pig-surface-innovations-y63.csv"):
    """Matched pre-update RMS surface residuals at 25 dates across eight runs."""
    years = np.arange(15, 64, 2)
    series = {(f, seed, weight): np.full(len(years), np.nan)
              for f in ("EnKF", "LETKF") for seed in (137, 211) for weight in (.9, .6)}
    jobs = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["filter"], int(row["seed"]), float(row["prior_weight"])
            y, value = int(row["year"]), float(row["rms_innovation_m"])
            if (key not in series or y not in years or int(row["n_nodes"]) != 54123
                    or not np.isfinite(value) or value < 0
                    or jobs.setdefault(key, row["job"]) != row["job"]):
                raise ValueError("Invalid PIG surface diagnostic")
            idx = (y - 15) // 2
            if np.isfinite(series[key][idx]):
                raise ValueError("Duplicate surface observation date")
            series[key][idx] = value
    if len(set(jobs.values())) != len(series) or not all(np.isfinite(a).all() for a in series.values()):
        raise ValueError("Expected complete matched observations through year 63")
    for seed in (137, 211):
        if len({a[0] for (_, s, _), a in series.items() if s == seed}) != 1:
            raise ValueError("Year-15 surface forecasts differ for the same seed")
    return years, series


def plot_surface_innovations():
    """Compare both prior perturbation weights on common dates after the first update."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator

    years, series = surface_innovations()
    # Both treatments enter year 15 with the very same pre-update forecast.
    times = years[1:]
    ink, muted, rule = "#132f43", "#4c6374", "#d4dfe5"
    colors = {0.9: "#697587", 0.6: "#007966"}
    styles = {0.9: dict(ls=(0, (4, 2.4)), marker="s", ms=4.0, lw=1.7),
              0.6: dict(ls="-", marker="o", ms=4.6, lw=2.1)}
    fig = plt.figure(figsize=(13.2, 8.7), facecolor="white")
    fig.text(.026, .95, "Surface elevation forecasts at Pine Island Glacier",
             color=ink, fontsize=21, weight="bold")
    fig.text(.027, .906, "48 members   /   RMS difference from observations before each update   /   Lower is better",
             color=muted, fontsize=12.5)
    for w, x, label in ((.9, .028, "90% prior weight  ·  control"), (.6, .276, "60% prior weight  ·  experiment")):
        fig.add_artist(Line2D([x, x+.018, x+.036], [.855]*3, color=colors[w],
                              transform=fig.transFigure, **styles[w]))
        fig.text(x+.046, .855, label, color=colors[w], fontsize=11.5, va="center", weight="bold")
    columns = [.700, .805, .934]
    for x, label in zip(columns, ("Years 17–39", "Years 41–63", "Change")):
        fig.text(x, .812, label, ha="center", color=ink, fontsize=11, weight="bold")
    fig.text(.143, .812, "Surface difference (m)", color=ink, fontsize=11, weight="bold")
    starts = [.66, .486, .312, .138]
    for i, ((name, seed), bottom) in enumerate(zip(
            (("EnKF", 137), ("EnKF", 211), ("LETKF", 137), ("LETKF", 211)), starts)):
        ax = fig.add_axes([.143, bottom, .494, .133])
        ax.axvspan(40, 64, color="#edf4f7", zorder=-5)
        ax.axvline(40, color="#b0c3ce", lw=.9, zorder=-2)
        ax.set(xlim=(16, 64), ylim=(0, 1.2), yticks=(0, .5, 1.0), yticklabels=("0", "0.5", "1.0"))
        ax.xaxis.set_major_locator(FixedLocator([17, 23, 29, 35, 41, 47, 53, 59, 63]))
        ax.tick_params(axis="both", labelsize=10, colors=muted, length=0, pad=5)
        ax.tick_params(axis="x", labelbottom=i == 3)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#b1c4cf")
        ax.grid(axis="y", color=rule, lw=.7)
        fig.text(.026, bottom+.075, name, color=ink, fontsize=14, weight="bold")
        fig.text(.026, bottom+.045, f"Seed {seed}", color=muted, fontsize=11)
        if i:
            fig.add_artist(Line2D([.026, .977], [bottom+.154]*2, color=rule,
                                  lw=1.2 if i == 2 else .7, transform=fig.transFigure))
        for weight, offset in ((.9, .093), (.6, .038)):
            residuals = series[name, seed, weight][1:]
            ax.plot(times, residuals, color=colors[weight], **styles[weight])
            early, late = np.sqrt(np.mean(residuals.reshape(2, 12)**2, axis=1))
            labels = [f"{early:.3f}", f"{late:.3f}", f"{100*(late/early-1):+.1f}%".replace("-", "−")]
            for x, label in zip(columns, labels):
                fig.text(x, bottom+offset, label, ha="center", va="center", fontsize=13,
                         weight="bold" if weight == .6 else "normal", color=colors[weight])
    ax.set_xlabel("Model year", fontsize=11, color=muted, labelpad=5)
    fig.text(.027, .029, "Each period pools 12 observation dates. Change compares the later period with the earlier one for the same run.",
             color=muted, fontsize=11.5)
    return fig
