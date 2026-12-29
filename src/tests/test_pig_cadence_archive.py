"""Verify the cadence import against archived stress controls and mock annual files."""
import csv
from itertools import product
import shutil

import pytest

from ICESEE.scripts.benchmarks import archive_pig_cadence as study


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def archive_inputs(tmp_path):
    controls = tmp_path/"pig-background-physics.csv"
    shutil.copyfile(study.EVIDENCE/controls.name, controls)
    records = study.read(controls)
    jobs = []
    for job, (seed, window, arm) in enumerate(product(("137", "211"), (6, 11), ("enkf", "letkf")), 1):
        jobs.append(f"100 {seed} {window} {arm} {job}\n")
        rows = []
        for r in records:
            year = int(r["year"])
            if (r["experiment"], r["seed"], r["arm"]) != ("stress", seed, arm) or year < 15:
                continue
            row = dict(r, window=window, observations=study.annual.ANNUAL_SHA256,
                       did_analysis=year <= 65, updates=min(51, year-14))
            for k in study.SCALES:
                row[k] = "" if year == 82 and k == "melt_ref_rms" else year+1
            if year <= 65 and year % 2 == 0:
                row.update(dict.fromkeys(study.PRIORS, 1))
            rows.append(row)
        write(tmp_path/f"scores-{job}.csv", rows)
    (tmp_path/"score-jobs.txt").write_text("".join(jobs))
    return tmp_path


def test_archive_common_years_and_reference_scales(archive_inputs):
    root = archive_inputs
    series, summary = study.archive(root, root)
    assert len(series) == len(study.read(root/"pig-cadence-series.csv")) == 14*68
    assert len(summary) == len(study.read(root/"pig-cadence-summary.csv")) == 14*36
    assert {r["cadence"] for r in summary} == {"open", "annual-6", "annual-11", "biennial"}
    for r in summary:
        if r["field"] == "h" and r["window"] == "last":
            assert r["rrmse"] == pytest.approx(r["error"]/83)


def test_reject_wrong_job_or_series_before_writing(archive_inputs):
    root = archive_inputs
    path = root/"scores-8.csv"
    data = study.read(path)
    for key, value in (("seed", 137), ("window", 6), ("arm", "enkf"), ("observations", study.BIENNIAL),
                       ("truth", "a"*64), ("did_analysis", "False"), ("updates", 1), ("s_ref_rms", 1),
                       ("prior_melt_rmse", ""), ("year", 15)):
        write(path, [data[0], dict(data[1], **{key: value}), *data[2:]])
        with pytest.raises(ValueError):
            study.archive(root, root)
    write(path, data[:-1])
    with pytest.raises(ValueError, match="years"):
        study.archive(root, root)
    jobs = root/"score-jobs.txt"
    jobs.write_text(jobs.read_text().replace("letkf 8", "letkf 7"))
    with pytest.raises(ValueError, match="duplicate job"):
        study.archive(root, root)
    assert not list(root.glob("pig-cadence-*.csv"))
