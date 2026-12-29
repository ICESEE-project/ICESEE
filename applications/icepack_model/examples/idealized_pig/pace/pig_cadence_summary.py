"""Compare survey cadences at identical model years, one run at a time.

Each common date has equal weight. RRMSE is a fraction of the pooled
reference RMS. The slope describes error growth within a window and must
be interpreted alongside error magnitude and the no-update benchmark.
"""
import math
from statistics import mean


SURVEYS = tuple(range(15, 66, 2))
REQUIRED = SURVEYS + tuple(range(66, 83))
UNITS = {"h": "m", "s": "m", "speed": "m/yr", "gl": "m", "melt": "m/yr", "amplitude": "m/yr"}


def _value(row, key):
    try:
        value = float(row[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Missing {key} in year {row['year']}") from exc
    if not math.isfinite(value) or (value < 0 and key != "amplitude_bias"):
        raise ValueError(f"Invalid {key} in year {row['year']}")
    return abs(value)


def _rms(values):
    return math.sqrt(mean(v*v for v in values))


def _slope(years, errors):
    center = mean(years)
    return (sum((y-center)*e for y, e in zip(years, errors))
            / sum((y-center)**2 for y in years))


def summarize(rows):
    """Return one dictionary per field and window for a complete CSV series.

    Prior scores, if supplied for a field, must cover all common surveys.
    The last aligned year is 81 for melt and amplitude, 82 otherwise.
    """
    series = {}
    for row in rows:
        year = int(str(row["year"]))
        if year in series or not 0 <= year <= 82:
            raise ValueError(f"Duplicate or invalid year {year}")
        series[year] = row
    missing = sorted(set(REQUIRED) - series.keys())
    if missing:
        raise ValueError(f"Missing years {missing}")

    result = []
    for field, unit in UNITS.items():
        end = 81 if field in ("melt", "amplitude") else 82
        key = {"gl": "gl_distance_m", "amplitude": "amplitude_bias"}.get(field, field+"_rmse")
        ref = "reference_amplitude" if field == "amplitude" else field+"_ref_rms"
        prior = "prior_"+key
        errors = {y: _value(series[y], key) for y in REQUIRED if y <= end}
        scale = {y: _value(series[y], ref) for y in errors} if field != "gl" else {}
        before = {}
        if field in ("h", "s", "melt") and any(series[y].get(prior) not in ("", None) for y in SURVEYS):
            before = {y: _value(series[y], prior) for y in SURVEYS}

        windows = {"early": range(15, 26, 2), "middle": range(35, 46, 2),
                   "late": range(55, 66, 2), "free": range(66, end+1),
                   "y65": [65], "last": [end]}
        for name, years in windows.items():
            values = [errors[y] for y in years]
            error = mean(values) if field == "gl" else _rms(values)
            reference = _rms([scale[y] for y in years]) if scale else None
            pre = _rms([before[y] for y in years]) if years[0] in before else None
            result.append(dict(
                field=field, window=name, first_year=years[0], last_year=years[-1],
                dates=len(years), unit=unit, metric="mean_distance" if field == "gl" else "rmse",
                error=error, rrmse=error/reference if reference else None, prior_rmse=pre,
                prior_rrmse=pre/reference if pre is not None and reference else None,
                slope_per_year=_slope(years, values) if name in ("late", "free") else None,
            ))
    return result
