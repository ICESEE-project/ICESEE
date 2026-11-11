"""Validate the worker-v1 owned-vertex export from a small ISSM case.

This reader reconstructs complete fields only for acceptance diagnostics. The
production transport consumes each rank's owned rows without that assembly.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import struct

import h5py
import numpy as np


FIELDS = ("Thickness", "Surface", "Vx", "Vy", "bed", "coefficient")
HEADER = struct.Struct("<8sIIIId")
FIELD_HEADER = struct.Struct("<24sII")


def _read_file(path: Path) -> dict:
    with path.open("rb") as stream:
        raw = stream.read(HEADER.size)
        if len(raw) != HEADER.size:
            raise ValueError(f"truncated worker header: {path}")
        magic, version, rank, nranks, count, time_years = HEADER.unpack(raw)
        if (magic, version) not in ((b"ICEROW01", 1), (b"ICEROW02", 2)) or count != len(FIELDS):
            raise ValueError(f"unsupported worker field format: {path}")
        seconds_per_year = None
        if version == 2:
            raw = stream.read(8)
            if len(raw) != 8:
                raise ValueError(f"truncated worker time units: {path}")
            seconds_per_year = struct.unpack("<d", raw)[0]
            if not np.isfinite(seconds_per_year) or seconds_per_year <= 0:
                raise ValueError(f"invalid worker time units: {path}")
        fields = {}
        for expected_name in FIELDS:
            raw = stream.read(FIELD_HEADER.size)
            if len(raw) != FIELD_HEADER.size:
                raise ValueError(f"truncated field header: {path}")
            encoded, global_size, local_size = FIELD_HEADER.unpack(raw)
            name = encoded.split(b"\0", 1)[0].decode("ascii")
            if name != expected_name:
                raise ValueError(f"unexpected field {name!r} in {path}")
            indices = np.frombuffer(stream.read(local_size * 4), dtype="<i4").copy()
            values = np.frombuffer(stream.read(local_size * 8), dtype="<f8").copy()
            if indices.size != local_size or values.size != local_size:
                raise ValueError(f"truncated field rows: {path}")
            fields[name] = (global_size, indices, values)
        if stream.read(1):
            raise ValueError(f"trailing bytes in worker export: {path}")
    return {"rank": rank, "nranks": nranks, "time_years": time_years,
            "seconds_per_year": seconds_per_year,
            "fields": fields}


def validate(prefix: Path, *, expected_time: float | None = None,
             reference_h5: Path | None = None) -> dict:
    files = sorted(prefix.parent.glob(prefix.name + ".rank*.icesee"))
    if not files:
        raise FileNotFoundError(f"no owned-field exports match {prefix}")
    shards = [_read_file(path) for path in files]
    nranks = shards[0]["nranks"]
    if len(shards) != nranks or sorted(shard["rank"] for shard in shards) != list(range(nranks)):
        raise ValueError("worker export is missing or repeats a rank")
    times = [shard["time_years"] for shard in shards]
    year_units = {shard["seconds_per_year"] for shard in shards}
    if len(year_units) != 1:
        raise ValueError("worker ranks disagree on seconds per year")
    seconds_per_year = year_units.pop()
    if not np.allclose(times, times[0], rtol=0, atol=1e-12):
        raise ValueError("worker ranks disagree on physical time")
    if expected_time is not None and not np.isclose(times[0], expected_time, rtol=0, atol=1e-12):
        raise ValueError("worker export has the wrong physical time")
    report = {"format": "icesee-issm-owned-fields-validation-v2",
              "physical_time_years": times[0], "rank_count": nranks,
              "seconds_per_year": seconds_per_year,
              "files": [str(path) for path in files], "fields": {}}
    with h5py.File(reference_h5, "r") if reference_h5 else _NullContext() as reference:
        for name in FIELDS:
            sizes = {shard["fields"][name][0] for shard in shards}
            if len(sizes) != 1:
                raise ValueError(f"worker ranks disagree on {name} size")
            size = sizes.pop()
            values = np.empty(size, dtype=np.float64)
            covered = np.zeros(size, dtype=bool)
            for shard in shards:
                _, indices, owned = shard["fields"][name]
                if indices.size and (indices.min() < 0 or indices.max() >= size):
                    raise ValueError(f"{name} has an out-of-range vertex ID")
                if np.unique(indices).size != indices.size:
                    raise ValueError(f"{name} repeats a vertex within one rank")
                if np.any(covered[indices]):
                    raise ValueError(f"{name} has duplicate vertex owners")
                values[indices] = owned
                covered[indices] = True
            if not covered.all() or not np.isfinite(values).all():
                raise ValueError(f"{name} is missing or nonfinite")
            physical = (
                values * seconds_per_year
                if name in ("Vx", "Vy") and seconds_per_year is not None
                else values
            )
            field = {"rows": size, "min": float(physical.min()),
                     "max": float(physical.max()),
                     "units": "m/yr" if name in ("Vx", "Vy") and seconds_per_year is not None
                     else "native"}
            if reference is not None:
                expected = np.asarray(reference[name]).ravel()
                if expected.shape != physical.shape:
                    raise ValueError(f"{name} reference layout differs")
                difference = np.abs(physical - expected)
                field["max_abs_error"] = float(difference.max())
                field["max_rel_error"] = float(
                    np.max(difference / np.maximum(np.abs(expected), 1.0))
                )
                field["median_ratio_to_reference"] = float(
                    np.median(physical[np.abs(expected) > 1e-12] /
                              expected[np.abs(expected) > 1e-12])
                )
            report["fields"][name] = field
    if report["fields"]["Thickness"]["min"] <= 0 or report["fields"]["coefficient"]["min"] <= 0:
        raise ValueError("worker export has nonpositive thickness or friction")
    return report


class _NullContext:
    def __enter__(self):
        return None

    def __exit__(self, *_):
        return False


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--expected-time", type=float)
    parser.add_argument("--reference-h5", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = validate(args.prefix, expected_time=args.expected_time,
                      reference_h5=args.reference_h5)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
