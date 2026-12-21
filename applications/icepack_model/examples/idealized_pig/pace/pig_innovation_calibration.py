"""Offline surface forecast consistency. CSV sigma is a supplied assumption."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean

YEARS = tuple(range(15, 66, 2))
NODES = 54123


def _rows(path, filter_name, sigma):
    if path.is_file():
        with path.open(newline="") as source:
            for row in csv.DictReader(source):
                if row["filter"] == filter_name:
                    yield int(row["year"]), row
        return

    import h5py
    import numpy as np

    if path.name != "full" or path.parent.name != filter_name:
        raise ValueError("Expected <case>/<filter>/full")
    with h5py.File(path.parents[1] / "observation-values-only.h5", "r") as obs:
        if (obs.attrs["R_quantity"] != "standard_deviation"
                or json.loads(obs.attrs["observed_fields"]) != ["s"]
                or json.loads(obs.attrs["observed_field_layout"]) !=
                ["h", "u", "v", "s", "basal_melt_field"]
                or not np.array_equal(obs["obs_t"][:], YEARS)
                or obs["R"].shape != (len(YEARS), 5 * NODES)
                or not (obs["R"][:, 3*NODES:4*NODES] == sigma).all()):
            raise ValueError("Observation schedule or constant surface sigma differs")
    ids = set()
    for file in sorted((path / "output/_analysis_diagnostics").glob("analysis_*.json")):
        record = json.loads(file.read_text())
        ids.add(record["run_id"])
        year = record["model_time"]
        if (len(ids) != 1 or record["number_of_members"] != 48
                or record["timestep"] != year * 20 - 1):
            raise ValueError("Inconsistent forecast diagnostics")
        yield year, record["stages"]["forecast"]["s"]["innovations"]


def calibrate(path, filter_name, sigma):
    """Fit mean(d²) = multiplier * mean(var(Hx)) + sigma² on years 15–39."""
    if filter_name not in ("enkf", "letkf") or not 0 < sigma < math.inf:
        raise ValueError("Expected enkf or letkf and positive finite sigma")
    r = sigma * sigma
    data = {}
    for year, row in _rows(Path(path), filter_name, sigma):
        d, v = float(row["rms_innovation"]), float(row["rms_expected"])
        if (year in data or float(row["rows"]) != NODES or float(row["nonfinite_rows"])
                or d < 0 or v < sigma or not math.isfinite(d*d + v*v)):
            raise ValueError(f"Invalid or duplicate diagnostics at year {year}")
        data[year] = d*d, v*v - r
    if sorted(data) != list(YEARS):
        raise ValueError("Expected all analyses from years 15 through 65")

    train, test = YEARS[:13], YEARS[13:]
    excess = mean(data[y][0] for y in train) - r
    forecast = mean(data[y][1] for y in train)
    if min(excess, forecast) <= 0 or not math.isfinite(excess / forecast):
        raise ValueError("No identifiable positive forecast variance multiplier")
    multiplier = excess / forecast
    observed, predicted = (mean(data[y][i] for y in test) for i in (0, 1))
    return dict(filter=filter_name, sigma=sigma, sigma_verified=Path(path).is_dir(),
                forecast_variance_multiplier=multiplier,
                heldout_consistency_before=math.sqrt(observed / (predicted + r)),
                heldout_consistency_after=math.sqrt(observed / (multiplier * predicted + r)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--filter", choices=("enkf", "letkf"), required=True)
    parser.add_argument("--sigma", type=float, required=True)
    args = parser.parse_args()
    print(json.dumps(calibrate(args.path, args.filter, args.sigma), indent=2, allow_nan=False))
