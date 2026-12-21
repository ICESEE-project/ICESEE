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
