"""Reproduce and corrupt the annual matched-forecast design without simulation outputs."""
from hashlib import sha256
import math

import pytest

from ICESEE.scripts.benchmarks import archive_pig_paired as study


@pytest.fixture(scope="module")
def fixture(tmp_path_factory):
    source = tmp_path_factory.mktemp("scores")
    old, shared = study.parents()
    metrics, terminal = study.schema(shared)
    ids = []
    for job, case in enumerate(study.JOBS, 1):
        ids.append(" ".join((*case, str(job))))
        data = []
        for sd, seed, arm, policy, year in sorted(study.grid(*case)):
            r = old[sd, seed, arm, year]
            row = dict(sd=sd, seed=seed, arm=arm, policy=policy, year=year,
                       truth=r["truth"], observations=r["observations"],
                       anchor=old[sd, seed, arm, "65"]["manifest"], manifest=r["manifest"])
            if policy != "original":
                row["manifest"] = sha256((r["manifest"]+policy).encode()).hexdigest()
            for name in metrics:
                row[name] = "" if year == "82" and name in terminal else r.get(name, "1")
            if case[2] == "replay":
                row.update(dict.fromkeys(study.DELTAS, "0" if policy == "replay" else ""))
            data.append(row)
        study.write(source/f"scores-{job}.csv", data)
    (source/"score-ids.txt").write_text("\n".join(ids))
    (source/"scores-999.csv").write_text("Unlisted pilot, never ingest")
    return source


def test_annual_round_trip(fixture, tmp_path):
    annual = study.collect(fixture)
    assert len(annual) == 306
    study.write(tmp_path/study.ANNUAL, annual)
    summary = study.summarize(study.read(tmp_path/study.ANNUAL))
    assert len(summary) == 26
    for r in summary:
        if r["policy"] == "replay":
            assert r["seed"] == "137" and r["max_delta_h"] == 0
        else:
            assert r["max_delta_h"] == ""
        assert r["active_nodes"] == (32 if r["seed"] == "pooled" else 16)
    pooled = next(r for r in summary if r["seed"] == "pooled" and r["sd"] == "100"
                  and r["arm"] == "enkf" and r["policy"] == "original")
    assert pooled["h_rmse"] == pytest.approx(2.2593, abs=.0001)


@pytest.mark.parametrize("change", [
    dict(year="65"), dict(manifest="f"*64), dict(anchor="f"*64),
    dict(truth="f"*64), dict(active_nodes="0"), dict(h_rmse="10"),
    dict(h_coverage90="1.2"), dict(active_bias="nan"), dict(melt_crps="inf"),
    dict(h_p1_rmse="1"), dict(gl_distance_m="1"), dict(max_delta_h="0"),
])
def test_reject_invalid_scores(fixture, change):
    rows = study.collect(fixture)
    original = next(r for r in rows if r["policy"] == "original" and r["year"] == "66")
    original.update(change)
    with pytest.raises(ValueError):
        study.verify(rows)


def test_no_unaligned_melt(fixture):
    rows = study.collect(fixture)
    terminal = next(r for r in rows if r["year"] == "82")
    terminal["melt_rmse"] = "0"
    with pytest.raises(ValueError, match="melt_rmse"):
        study.verify(rows)


def test_duplicate_control_must_agree(fixture, tmp_path):
    import shutil
    folder = tmp_path/"bad"
    shutil.copytree(fixture, folder)
    last = folder/"scores-5.csv"
    rows = study.read(last)
    next(r for r in rows if r["policy"] == "original")["h_coverage90"] = "0.2"
    study.write(last, rows)
    with pytest.raises(ValueError, match="Repeated control"):
        study.collect(folder)


def test_active_pooling(fixture):
    a, b = [r for r in study.collect(fixture) if r["year"] != "82" and r["policy"] == "trend"][:2]
    a.update(active_nodes="1", active_rmse="1", active_spread="2", active_coverage90="0")
    b.update(active_nodes="3", active_rmse="3", active_spread="4", active_coverage90="1")
    out = study.aggregate([a, b])
    assert out["active_rmse"] == pytest.approx(math.sqrt(7))
    assert out["active_ratio"] == pytest.approx(math.sqrt(13/7))
    assert out["active_coverage90"] == .75


def test_archive_when_available():
    path = study.EVIDENCE/study.ANNUAL
    if not path.is_file():
        pytest.skip("The follow-up jobs have yet to be archived")
    rows = study.summarize(study.read(path))
    assert [{k: str(v) for k, v in r.items()} for r in rows] == study.read(study.EVIDENCE/study.SUMMARY)
