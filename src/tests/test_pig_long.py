"""Use temporary score files to check the two long LETKF forecast windows."""
import hashlib
import math

import pytest

from ICESEE.scripts.benchmarks import archive_pig_long as study


@pytest.fixture
def scores(tmp_path, monkeypatch):
    paired = study.paired
    monkeypatch.setattr(study, "ANNUAL", tmp_path/"annual.csv")
    monkeypatch.setattr(study, "SUMMARY", tmp_path/"summary.csv")
    source = paired.read(paired.EVIDENCE/paired.ANNUAL)
    with (tmp_path/"score-ids.txt").open("w") as jobs:
        for job, seed in enumerate(paired.SEEDS, 1):
            print("100", seed, "bounded_long", job, file=jobs)
            rows = []
            for r in source:
                if (r["sd"], r["seed"], r["arm"]) != ("100", seed, "letkf") or r["policy"] == "replay":
                    continue
                row = {k: v for k, v in r.items() if k not in paired.DELTAS}
                if r["policy"] == "trend":
                    row.update(policy="bounded_long", manifest=hashlib.sha256(r["manifest"].encode()).hexdigest())
                rows.append(row)
            paired.write(tmp_path/f"scores-{job}.csv", rows)
    return tmp_path


def test_long_both_windows_and_terminal_melt(scores):
    study.main(scores)
    study.main()
    rows = study.paired.read(study.ANNUAL)
    summaries = study.paired.read(study.SUMMARY)
    assert len(rows) == 68 and len(summaries) == 12
    for s in summaries:
        start = int(s["window"].split("-")[0])
        sample = [r for r in rows if int(r["year"]) >= start and r["policy"] == s["policy"]
                  and s["seed"] in ("pooled", r["seed"])]
        for key in ("h_rmse", "melt_rmse"):
            data = [float(r[key]) for r in sample if key != "melt_rmse" or r["year"] != "82"]
            assert float(s[key]) == pytest.approx(math.sqrt(sum(v*v for v in data)/len(data)))
        assert int(s["active_nodes"]) == sum(int(r["active_nodes"]) for r in sample if r["year"] != "82")
    summaries[0]["h_rmse"] = "0"
    study.paired.write(study.SUMMARY, summaries)
    with pytest.raises(ValueError, match="summary differs"):
        study.main()


def test_long_refuses_mixed_archives(scores):
    rows = study.collect(scores)
    with pytest.raises(ValueError, match="duplicate"):
        study.verify(rows[:-1] + [rows[0]])
    for policy, year, changes in (
        ("original", "66", dict(h_crps="0")),
        ("bounded_long", "66", dict(anchor="f"*64)),
        ("bounded_long", "71", dict(h_coverage90="1.1")),
        ("bounded_long", "71", dict(h_rmse="nan")),
        ("bounded_long", "71", dict(active_nodes="1")),
        ("bounded_long", "82", dict(melt_rmse="0")),
    ):
        with pytest.raises(ValueError):
            study.verify([dict(r, **changes) if (r["policy"], r["year"]) == (policy, year) else r for r in rows])
    (scores/"score-ids.txt").write_text("100 137 bounded_long 1\n100 211 bounded_long 1\n")
    with pytest.raises(ValueError, match="Unexpected scoring job"):
        study.collect(scores)
