"""Join eight annual PACE score files with the archived 100 m PIG controls."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
if __package__:
    from .archive_pig_background import check, match, read
else:
    sys.path.insert(0, str(ROOT))
    from archive_pig_background import check, match, read

if __package__ and __package__.startswith("ICESEE."):
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
        pig_cadence_summary, prepare_pig_annual as annual,
    )
else:
    from applications.icepack_model.examples.idealized_pig.pace import (
        pig_cadence_summary, prepare_pig_annual as annual,
    )

EVIDENCE = ROOT / "docs/paper/evidence"
TRUTH = "b043c19f4d3b9600e3a85f8e69270489d4111f992573c71cccb21acc26cf5e19"
BIENNIAL = "49678f2217bb24abdfd516af4b7682f32513c02d4bf7d3a7501d1ac4b6b25867"
YEARS = range(15, 83)
FIELDS = ("h", "s", "speed", "melt")
SCALES = tuple(f+"_ref_rms" for f in FIELDS)
SCORES = tuple(f+"_rmse" for f in FIELDS) + ("gl_distance_m", "reference_amplitude", "amplitude_bias")
BIASES = tuple(f+"_bias" for f in FIELDS) + ("forecast_amplitude",)
PRIORS = ("prior_h_rmse", "prior_s_rmse", "prior_melt_rmse")
DIAGNOSTICS = ("h_p1_rmse", "h_coverage90", "h_crps", "h_spread", "melt_spread",
               "h_peak_node", "h_peak_error", "h_peak_ref", "h_peak_mean",
               "h_peak_share", "gl_h_mse_fraction")
META = ("year", "updates", "did_analysis", "manifest", "truth", "observations")


def _jobs(directory):
    jobs = {}
    for line in (directory/"score-jobs.txt").read_text().splitlines():
        sd, seed, window, arm, job = line.split()
        key = int(seed), int(window), arm
        check(sd == "100" and key not in jobs and job.isdecimal() and int(job) > 0
              and job not in jobs.values(), f"Invalid or duplicate job {line}")
        jobs[key] = job
    check(jobs.keys() == set(product(annual.bg.SEEDS, annual.WINDOWS, annual.FILTERS)),
          "Incomplete or unexpected score jobs")
    return jobs


def _verify(row, cadence, references):
    y, arm = int(row["year"]), row["arm"]
    active = cadence.startswith("annual")
    dates = annual.YEARS if active else (() if arm == "open" else pig_cadence_summary.SURVEYS)
    label = f"{cadence} {arm} seed {row['seed']} year {y}"
    check(row["truth"] == TRUTH and row["observations"] == (annual.ANNUAL_SHA256 if active else BIENNIAL)
          and re.fullmatch("[0-9a-f]{64}", row["manifest"]), f"Invalid inputs or manifest {label}")
    check(int(row["updates"]) == sum(t <= y for t in dates)
          and row["did_analysis"] == str(y in dates), f"Invalid schedule {label}")
    # The archived controls predate reference RMS output. Use only scales
    # agreed by all annual reads of the same frozen truth at this date.
    ref = references.setdefault(y, {k: row.get(k, "") for k in (*SCALES, "reference_amplitude")})
    for k, value in ref.items():
        if not active and k in SCALES:
            row.setdefault(k, value)
        check(k in row, f"Missing {k} {label}")
        match(value, row[k], f"{k} {label}")
    for k in SCORES + SCALES + PRIORS + BIASES:
        v = row.get(k, "")
        absent = (k in PRIORS and y not in dates) or (y == 82 and ("melt" in k or "amplitude" in k))
        if absent:
            check(v == "", f"Unaligned {k} {label}")
        elif v or k not in BIASES:
            check(bool(v) and math.isfinite(float(v)) and (k.endswith("_bias") or float(v) >= 0),
                  f"Invalid {k} {label}")


def archive(directory, evidence=EVIDENCE):
    """Validate every series before writing either CSV. Return series and summaries."""
    groups = {}
    for (seed, window, arm), job in sorted(_jobs(directory).items()):
        rows = read(directory/f"scores-{job}.csv")
        check(all((int(r["seed"]), int(r["window"]), r["arm"]) == (seed, window, arm)
                  for r in rows), f"Mismatched score file for job {job}")
        groups[seed, arm, f"annual-{window}"] = job, rows

    for seed, arm in product(annual.bg.SEEDS, annual.bg.ARMS):
        groups[seed, arm, "open" if arm == "open" else "biennial"] = "", []
    for r in read(evidence/"pig-background-physics.csv"):
        if r["experiment"] == "stress" and int(r["year"]) >= 15:
            key = int(r["seed"]), r["arm"], "open" if r["arm"] == "open" else "biennial"
            check(key in groups, f"Unknown control {key}")
            groups[key][1].append(r)

    # The biennial area and ensemble scores were calculated in a separate
    # read of the same forecasts. Require the checkpoint digest before joining.
    control = {}
    for r in read(evidence/"pig-matched-annual.csv"):
        if r["sd"] == "100" and r["policy"] == "original":
            key = int(r["seed"]), r["arm"], int(r["year"])
            check(key not in control, f"Duplicate control forecast {key}")
            control[key] = r
    check(control.keys() == set(product(annual.bg.SEEDS, annual.FILTERS, range(66, 83))),
          "Incomplete control forecast diagnostics")

    series, summary, references = [], [], {}
    for (seed, arm, cadence), (job, rows) in groups.items():
        identity = dict(arm=arm, seed=seed, cadence=cadence)
        rows.sort(key=lambda r: int(r["year"]))
        check([int(r["year"]) for r in rows] == list(YEARS), f"Missing or duplicate years {identity}")
        for r in rows:
            _verify(r, cadence, references)
            scores = {k: r.get(k, "") for k in META + SCORES + SCALES + BIASES + PRIORS}
            year = int(r["year"])
            source = r if job else None
            if cadence == "biennial" and year >= 66:
                source = control[seed, arm, year]
                check(all(source[k] == r[k] for k in ("manifest", "truth", "observations")),
                      "Control forecast identity changed")
                match(source["h_rmse"], r["h_rmse"], "control thickness")
            for k in DIAGNOSTICS:
                value = source.get(k, "") if source else ""
                if source and not (year == 82 and k == "melt_spread"):
                    check(bool(value) and math.isfinite(float(value)), f"Missing diagnostic {k}")
                    if k in ("h_coverage90", "h_peak_share", "gl_h_mse_fraction"):
                        check(0 <= float(value) <= 1, f"Out of range {k}")
                scores[k] = value
            series.append(dict(**identity, score_job=job, **scores))
        summary.extend(dict(**identity, **s) for s in pig_cadence_summary.summarize(rows))

    for r in series:
        if r["year"] == "15" and r["arm"] != "open":
            baseline = groups[r["seed"], "open", "open"][1][0]
            for key in PRIORS:
                match(r[key], baseline[key[6:]], f"Unmatched first forecast {key}")

    for name, data in (("series", series), ("summary", summary)):
        with (evidence/f"pig-cadence-{name}.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    return series, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    archive(parser.parse_args().directory)
