"""Plot real PIG output layouts without model/MPI imports or full-history reads."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from ICESEE.src.postprocessing.pig import PigResults, extract_datasets_from_h5, export_reference_coordinates

ROOT = Path(__file__).resolve().parents[2]
NOTEBOOK = ROOT / "applications/icepack_model/examples/idealized_pig/read_results.ipynb"


def write_pig(data, *, partial=False, background=False, compact=False):
    data.mkdir(parents=True)
    n, members, steps = 6, 3, 5
    t = np.arange(steps) * .25
    truth = np.arange(5*n*steps).reshape(5*n, steps).astype(float)
    ensemble = truth[:, None, :] + np.arange(members)[None, :, None]
    with h5py.File(data / "icesee_ensemble_data.h5", "w") as f:
        f["ensemble"] = ensemble
        f["ensemble_mean"] = ensemble.mean(axis=1)
        f["t"] = t
        f["planned_obs_index"] = [1, 3, 7] if partial else [1, 3]
        f.attrs.update(format="icesee-ensemble-history-v1", complete=not partial, export_complete=True,
                       requested_steps=8 if partial else steps-1,
                       state_order="serial_reference",
                       blocks=json.dumps([dict(name=name, global_offset=i*n, global_size=n)
                                          for i, name in enumerate(("h", "u", "v", "s", "basal_melt_field"))]))
    with h5py.File(data / "true_nurged_states.h5", "w") as f:
        f["true_state"] = truth
        if background:
            f["nurged_state"] = truth + 10
    with h5py.File(data / "synthetic_obs.h5", "w") as f:
        if compact:
            f["hu_obs_compact"] = truth[18:24, [1, 3]][:, :]
            f["obs_indices"] = np.arange(18, 24)
        else:
            f["hu_obs"] = truth[:, [1, 3]]
    (data.parent / "params.yaml").write_text("enkf-parameters:\n  observed_params: ['s']\n")
    for member in [None, *range(members)]:
        name = "hs_profiles_true.h5" if member is None else f"hs_ensemble_profiles{member}.h5"
        with h5py.File(data / name, "w") as f:
            f["h_profiles"] = np.ones((4, 4)) * (30 if member is None else 31+member)
            f["s_profiles"] = np.ones((4, 4)) * 40
            f["bed_values"] = np.arange(4)
            f["distances"] = np.arange(4)*1000
            f["profile_times"] = [0, .5, 1, 2]
            f["written_steps"] = [0, 2, 4, -1]
    return truth, ensemble


@pytest.mark.parametrize("background,compact,partial", [(False, False, False), (True, True, True)])
def test_point_reads_members_times_observed_rows_and_optional_background(tmp_path, background, compact, partial):
    truth, ensemble = write_pig(tmp_path / "data", partial=partial, background=background, compact=compact)
    with PigResults(tmp_path / "data") as r:
        assert isinstance(r.truth, h5py.Dataset)
        assert isinstance(r.ensemble, h5py.Dataset)
        s = r.point("s", 2, stride=2)
        np.testing.assert_array_equal(s["members"], ensemble[20, :, ::2].T)
        np.testing.assert_array_equal(s["truth"], truth[20, ::2])
        np.testing.assert_array_equal(s["observations"][0], [.25, .75])
        np.testing.assert_array_equal(s["observations"][1], truth[20, [1, 3]])
        h = r.point("h", 2)
        assert h["observations"] is None  # dense zero/unobserved rows must not become observations
        if background:
            np.testing.assert_array_equal(h["background"], truth[2] + 10)
        else:
            assert h["background"] is None and r.background is None
        speed = r.point("speed", 2)
        np.testing.assert_allclose(speed["members"], np.hypot(ensemble[8], ensemble[14]).T)
        assert len(r.t) == 5
        assert bool(r.metadata["warnings"]) == partial


def test_plotting_never_materializes_full_state_or_ensemble_history(tmp_path, monkeypatch):
    write_pig(tmp_path / "data")
    getitem = h5py.Dataset.__getitem__
    reads = []
    def bounded(dataset, key):
        if dataset.name in ("/ensemble", "/ensemble_mean", "/true_state", "/nurged_state"):
            reads.append((dataset.name, key))
            assert isinstance(key, tuple)
            assert any(isinstance(item, (int, np.integer)) for item in key), (dataset.name, key)
        return getitem(dataset, key)
    monkeypatch.setattr(h5py.Dataset, "__getitem__", bounded)
    with PigResults(tmp_path / "data") as r:
        point = r.select_point()
        r.plot_point(point)
        before = len(reads)
        r.plot_point_diagnostics(point)
        assert len(reads) == before  # cached local diagnostics do not reread disk
        fig = r.plot_profiles()
        assert "year 1" in fig._suptitle.get_text()
        r.plot_snapshot(.6)
        assert r.coordinates is None
    plt.close("all")


def test_memory_limits_fail_before_read(tmp_path):
    write_pig(tmp_path / "data")
    with PigResults(tmp_path / "data", max_read_bytes=16) as r:
        with pytest.raises(MemoryError, match="exceeds"):
            r.point("h", 0)
    huge = tmp_path / "huge.h5"
    with h5py.File(huge, "w") as f:
        f.create_dataset("ensemble", (100000, 40, 1641), chunks=(100, 1, 1))
    with pytest.raises(MemoryError, match="metadata"):
        extract_datasets_from_h5(huge)


def test_cached_references_and_missing_coordinates(tmp_path):
    write_pig(tmp_path / "reference")
    data = tmp_path / "case/data"
    data.mkdir(parents=True)
    (data / "icesee_ensemble_data.h5").symlink_to(tmp_path / "reference/icesee_ensemble_data.h5")
    (data.parent / "params.yaml").write_text(
        f"enkf-parameters:\n  observed_params: ['s']\n  reference_data_path: {tmp_path / 'reference'}\n")
    with PigResults(data) as r:
        assert r.truth_path.parent == tmp_path / "reference"
        with pytest.raises(ValueError, match="Physical point"):
            r.select_point(xy_m=(0, 0))
        with pytest.raises(ValueError, match="point_index"):
            r.point("h", 6)


def test_legacy_mode12_aggregate_with_summary_metadata(tmp_path):
    truth, ensemble = write_pig(tmp_path / "data", background=True)
    with h5py.File(tmp_path / "data/icesee_ensemble_data.h5", "a") as handle:
        del handle.attrs["format"]
        del handle.attrs["blocks"]
    with h5py.File(tmp_path / "data/true-wrong-icepack.h5", "w") as handle:
        handle["t"] = np.arange(5) * .25
        handle["obs_index"] = [1, 3]
        handle["obs_max_time"] = [.75]
        handle["run_mode"] = [0]
    with PigResults(tmp_path / "data") as results:
        np.testing.assert_array_equal(results.point("h", 1)["members"], ensemble[1].T)
        np.testing.assert_array_equal(results.point("h", 1)["background"], truth[1] + 10)


def test_coordinate_export_verifies_native_identity_and_reference_permutation(tmp_path):
    write_pig(tmp_path / "data")
    coords = np.arange(12).reshape(6, 2).astype(float)
    digest = hashlib.sha256(coords.tobytes()); digest.update(str(coords.shape).encode())
    fingerprint = "coords-sha256:" + digest.hexdigest()[:32]
    history = tmp_path / "data/_mode3_state_history"
    step = history / "steps/checkpoint_00000003"
    step.mkdir(parents=True)
    manifest = dict(complete=True, run_id="test", layout_id="mesh", shards=[dict(layout_fingerprint=fingerprint)])
    (step / "manifest.json").write_text(json.dumps(manifest))
    with h5py.File(history / "reference_layout.h5", "w") as f:
        f.attrs.update(run_id="test", layout_id="mesh")
        for name in ("h", "u", "v", "s", "basal_melt_field"):
            f[f"fields/{name}"] = np.arange(6)[::-1]
    initial = tmp_path / "initial.h5"
    with h5py.File(initial, "w") as f:
        f["topology/vecs/firedrake_default_coordinates/firedrake_default_coordinates"] = coords.ravel()
    export_reference_coordinates(tmp_path / "data", initial)
    with PigResults(tmp_path / "data") as r:
        np.testing.assert_array_equal(r.coordinates, coords[::-1])
        assert r.select_point(xy_m=(0, 1)) == 5
        r.plot_snapshot()
    with pytest.raises(FileExistsError):
        export_reference_coordinates(tmp_path / "data", initial)
    (tmp_path / "data/dof_coordinates.h5").unlink()
    manifest["shards"][0]["layout_fingerprint"] = "wrong"
    (step / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="fingerprint"):
        export_reference_coordinates(tmp_path / "data", initial)
    assert not (tmp_path / "data/dof_coordinates.h5").exists()
    plt.close("all")


def test_notebook_run_all_with_real_hdf5_datasets(tmp_path, monkeypatch):
    write_pig(tmp_path / "data")
    monkeypatch.setenv("ICESEE_DATA_PATH", str(tmp_path / "data"))
    namespace = {"__name__": "__main__"}
    try:
        for i, cell in enumerate(json.loads(NOTEBOOK.read_text())["cells"]):
            if cell["cell_type"] == "code":
                exec(compile("".join(cell["source"]), f"{NOTEBOOK}:cell{i}", "exec"), namespace)
        assert len(namespace["figures"]) == 5
        assert namespace["ensemble_nurged_state"] is None
        for name, figure in namespace["figures"].items():
            figure.savefig(tmp_path / f"{name}.png")
    finally:
        if "results" in namespace:
            namespace["results"].close()
        if "_ensemble_file" in namespace:
            namespace["_ensemble_file"].close()
        plt.close("all")


def test_reader_import_does_not_initialize_mpi_or_model():
    code = ("import sys; from ICESEE.src.postprocessing.pig import PigResults, extract_datasets_from_h5; "
            "assert 'mpi4py.MPI' not in sys.modules; assert 'firedrake' not in sys.modules; "
            "assert 'ICESEE.config._utility_imports' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True, env=os.environ.copy())


def test_paired_notebook_without_history(tmp_path, monkeypatch):
    monkeypatch.delenv("ICESEE_DATA_PATH", raising=False)
    monkeypatch.setenv("ICESEE_SOURCE_ROOT", str(ROOT))
    monkeypatch.chdir(tmp_path)
    ns = {"__name__": "__main__"}
    try:
        for cell in json.loads(NOTEBOOK.read_text())["cells"]:
            if cell["cell_type"] == "code":
                exec("".join(cell["source"]), ns)
        assert not ns["read_history"] and not ns["figures"]
        figs = ns["comparison_figures"]
        cadence_figs = {"cadence_enkf", "cadence_letkf", "cadence_seeds"}
        assert set(figs) == cadence_figs | {"targets", "history", "free_forecast", "physics", "amplitude",
                             "first", "errors", "uncertainty", "bounded", "replication", "long", "site"}
        from ICESEE.scripts.benchmarks import plot_pig_background as bg
        for i, (arm, pooled, individual) in enumerate((
                ("enkf", [2.2593, .9102, .9343], [2.861, .927, 1.423, .893]),
                ("letkf", [2.9239, 3.9279, 3.8624], [3.8515, 5.4571, 1.5047, 1.0382]))):
            curves = figs["cadence_"+arm].axes[2].lines
            for curve in curves:
                np.testing.assert_array_equal(curve.get_xdata(), np.arange(66, 83))
            np.testing.assert_allclose([np.sqrt(np.mean(line.get_ydata()**2)) for line in curves],
                                       pooled, atol=1e-4)
            bars = figs["cadence_seeds"].axes[i].patches
            np.testing.assert_allclose([bar.get_height() for bar in bars], individual, atol=.001)
        target = figs["targets"]
        np.testing.assert_allclose([bar.get_height() for bar in target.axes[0].patches],
                                   [4.729, .830, .343, 5.338, 1.245, 1.604], atol=.001)
        np.testing.assert_array_equal(target.axes[1].lines[0].get_xdata(), np.arange(55, 66, 2))
        np.testing.assert_array_equal(target.axes[2].lines[0].get_xdata(), np.arange(66, 83))
        amplitude = figs["amplitude"].axes[1]
        assert len(amplitude.collections) == 12
        assert float(amplitude.collections[7].get_offsets()[0, 0]) == pytest.approx(113.88, abs=.01)
        assert float(amplitude.collections[10].get_offsets()[0, 0]) == pytest.approx(2.42, abs=.01)
        data = ns["background_scores"]
        for i, ex in enumerate(bg.CASES):
            seeds = bg.included(data, ex)
            for j, key in enumerate(bg.FIELDS):
                years = range(65, 82 if key == "melt" else 83)
                for alg, line in zip(("enkf", "letkf"), figs["free_forecast"].axes[i*4+j].lines):
                    np.testing.assert_array_equal(line.get_xdata(), list(years))
                    expected = [np.sqrt(np.mean([float(data[ex, s, alg, y][key+"_rmse"])**2
                                                 for s in seeds])) for y in years]
                    np.testing.assert_allclose(line.get_ydata(), expected)
        ns["show_reforecast"] = True
        optional = next(c for c in json.loads(NOTEBOOK.read_text())["cells"]
                        if "".join(c["source"]).startswith("if show_reforecast:"))
        exec("".join(optional["source"]), ns)
        assert {"annual", "rmse", "ratio", "crps", "coverage"} <= set(figs)
        assert sum("image/png" in o.get("data", {}) for c in json.loads(NOTEBOOK.read_text())["cells"]
                   for o in c.get("outputs", [])) == 12 + len(cadence_figs)
        with (ROOT / "docs/paper/evidence/pig-reforecast.csv").open() as source:
            audit = list(csv.DictReader(source))
        assert len(audit) == 220
        for i, algorithm in enumerate(("enkf", "letkf")):
            for j, field in enumerate(("h", "s", "basal_melt_field")):
                annual = figs["annual"].axes[i*3+j]
                for k, policy in enumerate(("replay", "reduced", "stationary", "fitted", "trend")):
                    line = annual.lines[k]
                    np.testing.assert_array_equal(line.get_xdata(), np.arange(65, 82 if j == 2 else 83))
                    assert line.get_ydata()[0] == annual.lines[0].get_ydata()[0]
                    rows = [r for r in audit if r["filter"] == algorithm and r["field"] == field
                            and r["policy"] == policy]
                    assert len(rows) == (6 if j == 2 else 8)
                    dates = [70, 75, 80] if j == 2 else [70, 75, 80, 82]
                    rmse = np.sqrt(np.mean([float(r["rmse"])**2 for r in rows]))
                    spread = np.sqrt(np.mean([float(r["spread"])**2 for r in rows]))
                    crps = np.mean([float(r["crps"]) for r in rows])
                    assert np.mean(line.get_ydata()[np.array(dates)-65]**2) == pytest.approx(rmse**2)
                    for key, value in (("rmse", rmse), ("ratio", spread/rmse), ("crps", crps)):
                        marker = figs[key].axes[j].collections[5*i+k]
                        assert marker.get_offsets()[0, 0] == pytest.approx(value)
        with (ROOT / "docs/paper/evidence/pig-reforecast-melt-regions.csv").open() as source:
            active = [r for r in csv.DictReader(source) if r["region"] == "active"]
        for i, algorithm in enumerate(("enkf", "letkf")):
            for k, policy in enumerate(("replay", "reduced", "stationary", "fitted", "trend")):
                rows = [r for r in active if r["filter"] == algorithm and r["policy"] == policy]
                assert len(rows) == 6 and sum(int(r["nodes"]) for r in rows) == 35824
                for j, field in enumerate(("coverage90", "width90", "bias")):
                    value = np.average([float(r[field]) for r in rows], weights=[int(r["nodes"]) for r in rows])
                    marker = figs["coverage"].axes[j].collections[5*i+k]
                    assert marker.get_offsets()[0, 0] == pytest.approx(value * (100 if j == 0 else 1))
        ns["show_previous_study"] = True
        optional = next(c for c in json.loads(NOTEBOOK.read_text())["cells"]
                        if "".join(c["source"]).startswith("if show_previous_study:"))
        exec("".join(optional["source"]), ns)
        assert [len(figs[k].axes) for k in ("forecast", "analysis", "calibration")] == [6, 6, 3]
        with (ROOT / "docs/paper/evidence/pig-thickness-flotation.csv").open() as source:
            rows = list(csv.DictReader(source))
        for i, algorithm in enumerate(("EnKF", "LETKF")):
            for j, field in enumerate(("h", "s", "basal_melt_field")):
                forecast = figs["forecast"].axes[3*i+j]
                analysis = figs["analysis"].axes[3*i+j]
                ticks = [65, 70, 75, 80] if j == 2 else [65, 70, 75, 80, 82]
                for k, variant in enumerate(("moderate-rtpp", "thickness-rtpp", "flotation-rtpp")):
                    prior, future = analysis.lines[k], forecast.lines[k]
                    np.testing.assert_array_equal(prior.get_xdata(), np.arange(15, 66, 2))
                    np.testing.assert_array_equal(future.get_xdata(), ticks)
                    assert prior.get_ydata()[-1] == future.get_ydata()[0]
                    for period, values in (("analysis", prior.get_ydata()), ("forecast", future.get_ydata()[1:])):
                        pair = [r for r in rows if r["period"] == period and r["field"] == field
                                and r["filter"] == algorithm and r["variant"] == variant]
                        assert sorted(int(r["seed"]) for r in pair) == [137, 211]
                        mse = np.mean([float(r["rmse"])**2 for r in pair])
                        assert np.mean(values**2) == pytest.approx(mse)
                        if period == "forecast":
                            variance = np.mean([float(r["rms_spread"])**2 for r in pair])
                            bar = figs["calibration"].axes[j].patches[3*i+k]
                            assert bar.get_width() == pytest.approx(np.sqrt(variance/mse))
    finally:
        plt.close("all")


def test_archived_comparison_helpers():
    from ICESEE.src.postprocessing.pig_comparison import (
        load_scores, load_original, plot_original, plot_scores, rmse_summary,
    )
    scores = load_scores()
    original = load_original(scores)
    try:
        figs = {"original_vs_revised": plot_original(scores, original),
                "original_enkf": plot_original(scores, original, run="enkf"),
                "original_letkf": plot_original(scores, original, run="letkf"),
                "enkf_vs_letkf": plot_scores(scores),
                "revised_enkf": plot_scores(scores, run="paired_enkf"),
                "letkf": plot_scores(scores, run="candidate")}
        combined = figs["original_vs_revised"].axes[0].lines
        assert [len(line.get_xdata()) for line in combined] == [30, 11, 30, 30]
        assert [line.get_xdata()[-1] for line in combined] == [82, 35, 82, 82]
        assert combined[1].get_ydata()[-1] == pytest.approx(16.2763, abs=.0001)
        for key, last in (("enkf", 65), ("letkf", 35)):
            lines = {line.get_label(): line for line in figs["original_" + key].axes[0].lines}
            assert lines["Prior forecast"].get_xdata()[-1] == last
            assert lines["Prior forecast"].get_ydata()[0] == pytest.approx(9.00114, abs=.00001)
            assert lines["Accepted analysis"].get_xdata()[-1] == last
            if key == "enkf":
                assert list(lines["Free forecast"].get_xdata()) == [70, 75, 80, 82]
            else:
                assert "Free forecast" not in lines
        pair = figs["enkf_vs_letkf"].axes
        assert len(pair) == 6 and pair[3].get_yscale() == "log"
        for i, key in enumerate(["revised_enkf", "letkf"]):
            ax = figs[key].axes
            errors, spread = (line.get_ydata() for line in ax[0].lines)
            np.testing.assert_array_equal(pair[0].lines[i].get_ydata(), errors)
            np.testing.assert_allclose(pair[3].lines[i+1].get_ydata(), spread / errors)
            assert errors[-1] == pytest.approx([5.470, 4.860][i], abs=.0005)
            assert ax[3].lines[1].get_ydata()[-1] == pytest.approx([.012, .081][i], abs=.0005)
        for a, b in zip(figs["revised_enkf"].axes, figs["letkf"].axes):
            assert a.get_ylim() == b.get_ylim()
        summary = rmse_summary(scores)
        for reduction in ("92.6%", "91.5%", "91.3%", "11.2%", "9.0%", "7.3%", "-156.8%"):
            assert reduction in summary
    finally:
        plt.close("all")


def test_malformed_paired_archive():
    from ICESEE.src.postprocessing.pig_comparison import load_scores, validate_record

    data = load_scores()
    data["runs"]["candidate"]["filter"] = "EnKF"
    with pytest.raises(ValueError, match="LETKF"):
        validate_record(data)
    data = load_scores()
    data["runs"]["candidate"]["observation_sha256"] = "different"
    with pytest.raises(ValueError, match="observations"):
        validate_record(data)
    data = load_scores()
    data["results"][-1]["paired_enkf"]["did_analysis"] = True
    with pytest.raises(ValueError, match="dates"):
        validate_record(data)
    data = load_scores()
    data["results"][0]["candidate"]["fields"]["s"]["rms_member_sd"] = np.nan
    with pytest.raises(ValueError, match="Invalid"):
        validate_record(data)


def test_original_pair_refuses_invented_dates_and_changed_metrics(tmp_path):
    from ICESEE.src.postprocessing.pig_comparison import ARCHIVE, load_original, load_scores

    scores = load_scores()
    name = "pig-original-letkf-y35.json"
    original = json.loads((ARCHIVE.parent / name).read_text())
    (tmp_path / name).write_text(json.dumps(dict(original, last_analysis_year=37)))
    with pytest.raises(ValueError, match="year 35"):
        load_original(scores, tmp_path)
    (tmp_path / name).write_text(json.dumps(original))
    name = "pig-original-analyses.csv"
    lines = (ARCHIVE.parent / name).read_text().splitlines()
    (tmp_path / name).write_text("\n".join(lines[:-1]))
    with pytest.raises(ValueError, match="Missing"):
        load_original(scores, tmp_path)
    last = lines[-1].split(",")
    last[5] = "1.0"
    lines[-1] = ",".join(last)
    (tmp_path / name).write_text("\n".join(lines))
    with pytest.raises(ValueError, match="disagree"):
        load_original(scores, tmp_path)


def test_surface_innovation_windows_and_dates(tmp_path):
    from ICESEE.src.postprocessing.pig_comparison import ARCHIVE, surface_innovations
    years, values = surface_innovations()
    np.testing.assert_array_equal(years, np.arange(15, 64, 2))
    for key, expected in zip((("EnKF", 137), ("EnKF", 211), ("LETKF", 137), ("LETKF", 211)),
                             (23., 8.5, 21.5, 20.6)):
        early, late = np.sqrt(np.mean(values[(*key, .6)][1:].reshape(2, 12)**2, axis=1))
        assert round(100 * (1 - late/early), 1) == expected
    lines = (ARCHIVE.parent / "pig-surface-innovations-y63.csv").read_text().splitlines()
    path = tmp_path / "dates.csv"
    path.write_text("\n".join(lines[:-1]))
    with pytest.raises(ValueError, match="complete matched"):
        surface_innovations(path)
    path.write_text("\n".join([*lines, lines[-1]]))
    with pytest.raises(ValueError, match="Duplicate"):
        surface_innovations(path)
