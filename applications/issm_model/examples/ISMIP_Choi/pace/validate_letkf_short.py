"""Read a completed short ISSM LETKF bridge run without loading full members.

    python pace/validate_letkf_short.py pace_runs/letkf-short-JOBID
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.issm_model.issm_utils._coordinates import (
    get_issm_node_coordinates,
)
from ICESEE.src.parallelization.distributed_checkpoint import (
    validate_distributed_checkpoint,
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def summarize_checkpoint(path: Path, expected_fields: list[str], members: int) -> dict:
    manifest = validate_distributed_checkpoint(path, number_of_members=members, deep=True)
    require(manifest["format"] == "icesee-distributed-block-checkpoint-v2",
            "ISSM bridge checkpoint must preserve named nodal fields")
    require([block["name"] for block in manifest["blocks"]] == expected_fields,
            "checkpoint fields differ from the declared native state layout")
    fields = {name: {"rows": 0, "min": math.inf, "max": -math.inf,
                     "spread_sum": 0.0} for name in expected_fields}
    groups = {}
    for shard in manifest["shards"]:
        path_to_shard = path / shard["file"]
        for block in shard["blocks"]:
            key = (block["name"], int(block["owned_start"]), int(block["owned_stop"]))
            members_for_block = groups.setdefault(key, {})
            for member in shard["member_ids"]:
                require(member not in members_for_block, f"duplicate member {member} in {key}")
                members_for_block[int(member)] = (path_to_shard,
                                                  f"member_{member}/{block['name']}")
    for (name, start, stop), by_member in groups.items():
        require(set(by_member) == set(range(members)),
                f"field {name} rows {start}:{stop} lack member coverage")
        handles = [h5py.File(by_member[m][0], "r") for m in range(members)]
        try:
            datasets = [handles[m][by_member[m][1]] for m in range(members)]
            for offset in range(0, stop - start, 4096):
                upper = min(offset + 4096, stop - start)
                slab = np.stack([dataset[offset:upper] for dataset in datasets], axis=1)
                require(bool(np.isfinite(slab).all()),
                        f"nonfinite {name} rows {start+offset}:{start+upper}")
                fields[name]["rows"] += slab.shape[0]
                fields[name]["min"] = min(fields[name]["min"], float(slab.min()))
                fields[name]["max"] = max(fields[name]["max"], float(slab.max()))
                fields[name]["spread_sum"] += float(np.std(slab, axis=1, ddof=1).sum())
        finally:
            for handle in handles:
                handle.close()
    for block in manifest["blocks"]:
        result = fields[block["name"]]
        require(result["rows"] == int(block["global_size"]),
                f"field {block['name']} does not cover every native node")
        result["mean_sample_spread"] = result.pop("spread_sum") / result["rows"]
    return {"manifest": manifest, "fields": fields}


def validate(run_dir: Path) -> dict:
    run_dir = run_dir.resolve()
    require((run_dir / "exit-status").read_text().strip() == "0", "ISSM job failed")
    config = yaml.safe_load((run_dir / "work/applications/issm_model/examples/ISMIP_Choi/params.yaml").read_text())
    settings = {**config["modeling-parameters"], **config["enkf-parameters"]}
    require(settings["filter_type"] == "LETKF", "wrong filter")
    require(settings["observation_error_model"] == "diagonal", "wrong error model")
    require(settings["letkf_node_coordinates_source"] == "mesh_idxy_0", "wrong coordinate source")
    require(float(settings["timesteps_per_year"]) == 0.2 and float(settings["num_years"]) == 0.4,
            "wrong time grid")
    fields = list(settings["vec_inputs"])
    members = int(settings["Nens"])
    require(members == 2, "this reader expects the reviewed two-member short case")
    output = run_dir / "work/applications/issm_model/examples/ISMIP_Choi/output"
    time_grid = np.array([0.0, 0.2, 0.4], dtype="<f8")
    marker = json.loads((output / "time_grid_contract.json").read_text())
    require(marker.get("time_grid_contract") == "state-columns-v2" and
            marker.get("time_grid_signature") == hashlib.sha256(time_grid.tobytes()).hexdigest(),
            "time-grid contract mismatch")

    coords = get_issm_node_coordinates(dict(
        icesee_path=str(run_dir / "work/applications/issm_model/examples/ISMIP_Choi"),
        data_path="output"))
    require(float(coords[:, 0].min()) >= -1e-6 and
            float(coords[:, 0].max()) <= float(config["physical-parameters"]["Lx"]) + 1e-6 and
            float(coords[:, 1].min()) >= -1e-6 and
            float(coords[:, 1].max()) <= float(config["physical-parameters"]["Ly"]) + 1e-6,
            "ISSM physical mesh leaves the declared meter-scale domain")

    case_dir = run_dir / "work/applications/issm_model/examples/ISMIP_Choi"
    with (h5py.File(output / "ensemble_init_0.h5", "r") as initial,
          h5py.File(output / "ensemble_true_state_0.h5", "r") as forecast,
          h5py.File(output / "true_nurged_states.h5", "r") as truth):
        state = truth["true_state"]
        require(state.shape == (len(coords) * len(fields), 3),
                "truth trajectory has the wrong state/time layout")
        for i, name in enumerate(fields):
            rows = slice(i * len(coords), (i + 1) * len(coords))
            require(np.array_equal(state[rows, 0], np.asarray(initial[name]).ravel()),
                    f"{name} truth time zero differs from the initialized reference")
            for step in (1, 2):
                require(np.array_equal(state[rows, step],
                                       np.asarray(forecast[f"{name}_{step}"]).ravel()),
                        f"{name} truth column {step} differs from ISSM step {step}")
    with h5py.File(case_dir / "bed_kriging_results.h5", "r") as prior:
        bed_ens = prior["bed_ens"][:]
        require(bed_ens.shape == (len(coords), members) and
                bool(np.isfinite(bed_ens).all()),
                "bed prior is incomplete or nonfinite")
        require(float(np.std(bed_ens, axis=1).mean()) > 0.0,
                "bed prior has zero ensemble spread")
    native_jobs = sorted((case_dir / "native_execution").glob("color_*/color_*.bin"))
    require(len(native_jobs) >= members,
            "compiled ISSM inputs were not kept in this job-private directory")
    for model_input in native_jobs:
        require(model_input.with_suffix(".toolkits").is_file() and
                model_input.with_suffix(".outbin").is_file(),
                f"compiled ISSM input or output is incomplete: {model_input}")

    root = output / "_mode3_state_history"
    initial = summarize_checkpoint(root / "initial_condition/checkpoint_00000000", fields, members)
    steps = [summarize_checkpoint(root / f"steps/checkpoint_{k:08d}", fields, members)
             for k in range(2)]
    require(all(item["manifest"]["metadata"].get("did_analysis") for item in steps),
            "both scheduled LETKF analyses must be committed")
    require(all(int(item["manifest"]["metadata"].get("observation_rows", 0)) > 0
                for item in steps), "no observations were assimilated")
    for checkpoint in [initial, *steps]:
        require(all(item["rows"] == len(coords) for item in checkpoint["fields"].values()),
                "state fields and physical mesh disagree")
        require(checkpoint["fields"]["Thickness"]["min"] > 0,
                "nonpositive ice thickness")
        require(checkpoint["fields"]["coefficient"]["min"] > 0,
                "nonpositive basal friction coefficient")

    observation_counts = []
    observed_fields = list(settings["observed_vars"]) + list(
        settings.get("observed_params", [])
    )
    observed_rows = np.concatenate([
        np.arange(fields.index(name) * len(coords),
                  (fields.index(name) + 1) * len(coords), dtype=np.int64)
        for name in observed_fields
    ])
    with h5py.File(output / "synthetic_obs.h5", "r") as f:
        observed = f["hu_obs"]
        sigma = f["R"]
        require(observed.shape[1] == 2 and sigma.shape == observed.shape[::-1],
                "observation time/variance layout differs from the two-cycle preset")
        for cycle in range(2):
            count = 0
            for start in range(0, observed_rows.size, 4096):
                rows = observed_rows[start:start+4096]
                values = observed[rows, cycle]
                errors = sigma[cycle, rows]
                valid = np.isfinite(values)
                require(bool((np.isfinite(errors[valid]) & (errors[valid] > 0)).all()),
                        "accepted ISSM observations lack positive physical standard deviations")
                count += int(valid.sum())
            require(count > 0, f"no finite observations for cycle {cycle}")
            observation_counts.append(count)

    performance = json.loads((output / "performance.json").read_text())
    require(performance["run"]["forecast_steps"] == 2 and
            performance["run"]["analysis_events"] == 2,
            "ISSM performance report lacks two real forecast/analysis steps")
    run_log = (run_dir / "stdout.log").read_text(errors="replace")
    require("Rejecting catastrophic" not in run_log and
            "using persistence" not in run_log,
            "ISSM rejected a member or substituted persistence for a forecast")
    f0 = json.loads((run_dir / "f0-measurement.json").read_text())
    require(f0["measured_command"]["exit_code"] == 0, "F0 wrapper saw a failed command")
    process_names = list(f0["measured_command"]["process_names_peak"])
    require(any("matlab" in name.lower() for name in process_names),
            "F0 sampler never saw the MATLAB bridge process")
    return dict(source_commit=(run_dir / "source-commit.txt").read_text().strip(),
                issm_source_commit=(run_dir / "issm-source-commit.txt").read_text().strip(),
                node_count=len(coords), observation_counts=observation_counts,
                truth_time_columns_verified=True,
                native_jobs=[str(path.relative_to(case_dir)) for path in native_jobs],
                final_fields=steps[-1]["fields"],
                process_names=process_names,
                peak_process_tree_rss_bytes=f0["measured_command"]["process_tree_peak_rss_bytes"],
                peak_cgroup_bytes=f0["measured_command"]["cgroup_peak_bytes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.run_dir), indent=2, sort_keys=True))
