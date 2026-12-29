"""Use temporary score files to check the two long forecast windows for both filters."""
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
    with (tmp_path/"all-scores.txt").open("w") as jobs:
        for job, (sd, seed, arm) in enumerate(study.STARTS, 1):
            print(sd, seed, "bounded_long", arm, job, file=jobs)
            rows = []
            for r in source:
                if (r["sd"], r["seed"], r["arm"]) != (sd, seed, arm) or r["policy"] == "replay":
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
    assert len(rows) == 272 and len(summaries) == 48
    for s in summaries:
        start = int(s["window"].split("-")[0])
        sample = [r for r in rows if int(r["year"]) >= start and r["policy"] == s["policy"]
                  and s["sd"] == r["sd"] and s["arm"] == r["arm"] and s["seed"] in ("pooled", r["seed"])]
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
    (scores/"all-scores.txt").write_text("100 137 bounded_long enkf 1\n100 211 bounded_long letkf 1\n")
    with pytest.raises(ValueError, match="Unexpected scoring job"):
        study.collect(scores)


def test_long_rejects_relabeling_earlier_runs(scores):
    rows = study.collect(scores)
    old = study.paired.read(study.paired.EVIDENCE/study.paired.ANNUAL)
    for r in rows:
        if r["policy"] == "bounded_long":
            r["manifest"] = next(o["manifest"] for o in old if o["policy"] == "trend")
            break
    with pytest.raises(ValueError, match="Reused earlier forecast"):
        study.verify(rows)
    jobs = scores/"all-scores.txt"
    lines = jobs.read_text().splitlines()
    jobs.write_text("\n".join(lines[:-1]))
    with pytest.raises(ValueError, match="Missing scoring job"):
        study.collect(scores)
    lines[0] = lines[0].replace("enkf", "letkf")
    lines[1] = lines[1].replace("letkf", "enkf")
    jobs.write_text("\n".join(lines))
    with pytest.raises(ValueError, match="Unmatched scores"):
        study.collect(scores)


def test_published_long_run_manifests_and_error_partition():
    from ICESEE.scripts.benchmarks import archive_pig_consistency as audit

    audit.main()
    rows = study.paired.read(study.ANNUAL)
    overlap = study.paired.read(audit.OVERLAP)
    site = study.paired.read(audit.SITE)
    with pytest.raises(ValueError, match="Unmatched overlap"):
        audit.check_overlap(rows, [dict(overlap[0], short_manifest="0"*64), *overlap[1:]])
    with pytest.raises(ValueError, match="nonfinite"):
        audit.check_overlap(rows, [dict(overlap[0], max_delta_h="nan"), *overlap[1:]])
    with pytest.raises(ValueError, match="partition"):
        audit.check_site(rows, [dict(site[0], outside_sse="1e12"), *site[1:]])
    with pytest.raises(ValueError, match="duplicate"):
        audit.check_site(rows, site[1:]+[site[1]])
    volume = study.paired.read(audit.VOLUME)
    with pytest.raises(ValueError, match="Inconsistent volume"):
        audit.check_volume(rows, site, [dict(volume[0], signed_km3="1e6"), *volume[1:]])
