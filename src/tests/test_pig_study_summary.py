import json

import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.summarize_pig_melt_study import summarize
from ICESEE.src.postprocessing.pig_comparison import ARCHIVE


def record(seed, variant="control"):
    data = json.loads(ARCHIVE.read_text())
    data["study"] = {"seed": seed, "variant": variant}
    return data


def test_seed_deltas():
    records = [record(1), record(2), record(2, "no-trend"), record(1, "no-trend")]
    for run, error in zip(records, [1, 3, 2, 2]):
        row = run["results"][-1]
        row["candidate"]["fields"]["h"].update(ensemble_mean_rmse=error, rms_member_sd=2)
        row["paired_enkf"]["fields"]["h"]["ensemble_mean_rmse"] = 1
    rows = summarize(records)["comparisons"]
    assert len(rows) == 24
    control, _, ablation, _ = [r for r in rows if r["year"] == 82 and r["field"] == "h"]
    assert control["mean_rmse_delta"] == 1
    assert control["se_rmse_delta"] == pytest.approx(1)
    assert control["left_spread_skill"] == pytest.approx((8 / 10)**0.5)
    assert ablation["left"] == "no-trend/LETKF"
    assert ablation["right"] == "control/LETKF"
    assert ablation["mean_rmse_delta"] == 0
    assert ablation["se_rmse_delta"] == pytest.approx(1)


@pytest.mark.parametrize("case", ["single", "duplicate", "missing", "truth", "obs", "partial"])
def test_unmatched_study(case):
    records = [record(1), record(2)]
    if case == "single":
        records.pop()
    elif case == "duplicate":
        records.append(record(2))
    elif case == "missing":
        records.append(record(1, "no-trend"))
    elif case == "truth":
        records[1]["truth_sha256"] = "f" * 64
    elif case == "obs":
        for run in records[1]["runs"].values():
            run["observation_sha256"] = "a" * 64
    else:
        records[1]["results"].pop()
    with pytest.raises(ValueError):
        summarize(records)


def test_time_windows_and_prior_analysis_changes_are_distinct():
    records = [record(1), record(2)]
    for i, row in enumerate(records[0]["results"]):
        run = row["candidate"]
        run["fields"]["h"]["ensemble_mean_rmse"] = 1 if i < 13 else (3 if i < 26 else 5)
        if i < 26:
            run["updates"] = {k: dict(forecast_rmse=4., analysis_rmse=1. if i < 13 else 3.)
                              for k in run["fields"]}
    series = summarize(records)["trajectories"]
    item, = (r for r in series if r["filter"] == "LETKF" and r["field"] == "h" and r["seed"] == 1)
    assert item["early_analysis"]["rmse"] == pytest.approx(1.)
    assert item["late_analysis"]["rmse"] == pytest.approx(3.)
    assert item["forecast"]["rmse"] == pytest.approx(5.)
    assert item["same_time_updates"]["improved"] == 26
    assert item["same_time_updates"]["mean_update_reduction"] == 2.
    assert item["same_time_updates"]["mean_between_update_growth"] == pytest.approx(2.04)
    del records[0]["results"][0]["candidate"]["updates"]
    with pytest.raises(ValueError, match="Incomplete"):
        summarize(records)


def test_matched_windows_keep_the_terminal_forecast_out_of_aligned_melt():
    records = [record(1), record(2), record(2, "moderate-rtpp"), record(1, "moderate-rtpp")]
    for run, error in zip(records, (1., 3., 2., 4.)):
        for row in run["results"]:
            entry = row["candidate"]
            entry["fields"]["basal_melt_field"]["ensemble_mean_rmse"] = error
            if row["year"] < 82:
                entry["current_melt_partition"] = dict(
                    nodes=100, mixed_nodes=5, mismatch_nodes=1, melt_rmse=error+.5)
    report = summarize(records)
    item, = (r for r in report["trajectories"] if r["filter"] == "LETKF" and r["seed"] == 2
             and r["variant"] == "moderate-rtpp" and r["field"] == "basal_melt_field")
    assert item["forecast"]["aligned_dates"] == 3
    assert item["forecast"]["aligned_melt_rmse"] == pytest.approx(2.5)
    assert item["forecast"]["mean_mixed_fraction"] == .05
    win, = (r for r in report["window_comparisons"] if r["filter"] == "LETKF"
            and r["field"] == "basal_melt_field" and r["period"] == "late_analysis")
    assert win["rmse_deltas_in_seed_order"] == pytest.approx([3., -1.])
    assert win["mean_rmse_delta"] == pytest.approx(1.)
