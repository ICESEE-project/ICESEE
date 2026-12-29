"""Score verified annual PIG checkpoints against the offline synthetic reference."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    observation_perturbation_streams,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    build_pig_annual as surveys, prepare_pig_annual as annual,
    score_pig_background as bg, score_pig_paired_forecast as paired_scores,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    MELT, NODES, STEPS, read_json, require, sha256,
)


def verify(project, revision, seed, window, arm, inputs):
    case = project / f"pig82-annual-{revision}-100-{seed}-w{window}"
    full = case / arm / "full"
    path = case / "provenance.json"
    rec = read_json(path)
    require(rec["study"] == dict(seed=seed, variant="annual-100m-v1", window=window)
            and rec["source_commit"].startswith(revision) and rec["ranks"] == annual.RANKS
            and rec["kind"] == "full" and rec["frozen_sha256"] == annual.paired.FROZEN["full"]
            and inputs["digest"] == surveys.TRUTH_SHA256 and inputs["obs"] == surveys.OBS_SHA256,
            "Wrong annual case, truth or original observations")
    for filename, expected in rec["files"].items():
        annual.paired.checked(case / filename, expected)
    for name, info in inputs["physical"].items():
        annual.paired.checked(full / "idealized_pig/data" / name, info["sha256"])
    annual.paired.checked(case / annual.OBS, annual.ANNUAL_SHA256)
    params = full / "params.yaml"
    expected = annual.configuration(inputs["base"], case, arm, seed, window)
    require(yaml.safe_load(params.read_text()) == expected
            and read_json(full / "run-pin.json") == dict(
                source_commit=rec["source_commit"], ranks=annual.RANKS,
                params_sha256=sha256(params), inputs_sha256=sha256(path)),
            "Unmatched solver settings or run pin")
    rid = read_json(bg.at(full, 0) / "manifest.json")["run_id"]
    _, tag = observation_perturbation_streams(expected["enkf-parameters"], len(annual.YEARS))
    require(":external-observations-sha256:" + annual.ANNUAL_SHA256 in rid
            and ":forecast-means-v1" in rid and (":LETKF:" in rid) == (arm == "letkf")
            and tag in rid and not (full / "output/true_nurged_states.h5").exists(),
            "Wrong run identity, perturbation stream, or reference access")
    return full, rid


def scales(target):
    """Return the spatial reference RMS used to normalize each physical field."""
    ref = dict(h=target["h"], s=target["s"], speed=np.hypot(target["u"], target["v"]))
    if MELT in target:
        ref["melt"] = target[MELT]
    return {key+"_ref_rms": float(np.sqrt(np.mean(values**2))) for key, values in ref.items()}


def run(project, revision, seed, window, arm, through=82):
    inputs = bg.resolve_inputs(project, include_cells=True)
    full, rid = verify(project, revision, seed, window, arm, inputs)
    control = project / f"pig82-bg-f1a8b98-{seed}"
    original, original_id = bg.verify_run(control, seed, "open", inputs, "f1a8b98", False, 100)
    # Rank layout differs from the archived control. Compare all physical
    # fields and members at initialization, then the first survey's prior.
    start, _, _ = bg.load(full, 0, rid, arm, inputs, events=annual.YEARS)
    first, _, _ = bg.load(original, 0, original_id, "open", inputs)
    changes = paired_scores.replay_check(start, first)
    print("Maximum initial differences", changes, flush=True)
    for field in bg.FIELDS:
        require(np.allclose(start[field], first[field], rtol=1e-11, atol=1e-10),
                f"Unmatched initial {field}")
    del first, start
    baseline, _, _ = bg.load(original, 15, original_id, "open", inputs)
    prior = {k: v.mean(axis=1) for k, v in baseline.items()}
    del baseline
    area, weights = paired_scores.mesh_weights(inputs["geo"]["coordinates"], inputs["cells"])
    with h5py.File(inputs["truth"]) as ref:
        state = ref["true_state"]
        require(state.shape == (len(bg.FIELDS)*NODES, 82*STEPS+1), "Unexpected truth dimensions")
        for year in range(15, through+1):
            target = {k: state[i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                      for i, k in enumerate(bg.FIELDS) if k != MELT or year < 82}
            fields, meta, digest = bg.load(full, year, rid, arm, inputs, events=annual.YEARS)
            row = dict(seed=seed, window=window, arm=arm, year=year,
                       updates=meta["analysis_events_completed"], did_analysis=meta["did_analysis"],
                       manifest=digest, truth=inputs["digest"], observations=annual.ANNUAL_SHA256)
            row.update(scales(target))
            row.update(paired_scores.summarize(fields, target, inputs, year, area, weights))
            if meta["did_analysis"]:
                row.update(bg.forecast_metrics(full, year, meta, rid, target, inputs["maps"],
                                               prior if year == 15 else None))
            print(seed, window, arm, year, row["h_rmse"], row.get("melt_rmse"), flush=True)
            yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seed", type=int, choices=annual.bg.SEEDS, required=True)
    p.add_argument("--arm", choices=annual.FILTERS, required=True)
    p.add_argument("--window", type=int, choices=annual.WINDOWS, required=True)
    p.add_argument("--revision", default="5f523cb")
    p.add_argument("--through", type=int, choices=range(15, 83), default=82)
    args = p.parse_args()
    rows = list(run(args.project.resolve(), args.revision, args.seed, args.window, args.arm, args.through))
    with args.output.open("x", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
