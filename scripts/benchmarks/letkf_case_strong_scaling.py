"""Fixed-workload LETKF analysis replay from real PIG or ISSM checkpoints.

Preparation (PIG: two MPI ranks matching the source mesh partition; ISSM: one):
    srun -n 2 python letkf_case_strong_scaling.py prepare --case pig \
        --source-run RUN --output REPLAY_DIR

Timed analysis (one or more spatial ranks, all fixed ensemble members):
    srun -n P python letkf_case_strong_scaling.py run \
        --replay REPLAY_DIR --output RESULT_DIR --repeats 2

Only ``apply_letkf_local`` is timed. Mesh loading, checkpoint/observation
ingestion, result gathering, and output are reported separately. This is
analysis strong scaling, not an end-to-end forecast or scientific-accuracy
experiment. Every rank uses the same committed state, observations, physical
variances, localization and target batch size.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import statistics
import sys
import time
from types import SimpleNamespace

import h5py
from mpi4py import MPI
import numpy as np
import yaml

from ICESEE.src.parallelization.distributed_adapter import (
    DistributedAnalysisTargets, DistributedBlockStateLayout,
    DistributedObservationCoordinates, DistributedStateBlockLayout,
    validate_block_spatial_partition,
)
from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.src.parallelization.letkf_runtime import apply_letkf_local


def _sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for slab in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(slab)
    return digest.hexdigest()


def _paths(case: str, run: Path) -> tuple[Path, Path, Path]:
    if case == "pig":
        return (run / "params.yaml", run / "data/synthetic_obs.h5",
                run / "data/_mode3_state_history/steps/checkpoint_00000001")
    base = run / "work/applications/issm_model/examples/ISMIP_Choi"
    return (base / "params.yaml", base / "output/synthetic_obs.h5",
            base / "output/_mode3_state_history/steps/checkpoint_00000001")


def _pig_coordinates(settings: dict, comm, source_run: Path) -> tuple[np.ndarray, list[tuple[int, int]]] | None:
    root = Path(__file__).resolve().parents[2]
    pig_root = root / "applications/icepack_model/examples/idealized_pig"
    # The historical PIG model imports its modelfunc package by its top-level
    # name, so its example directory must be importable before loading it.
    sys.path.insert(0, str(pig_root))
    from firedrake import Function, SpatialCoordinate
    from ICESEE.applications.icepack_model.examples.idealized_pig import modelfunc
    from ICESEE.applications.icepack_model.icepack_utils._distributed_fields import scalar_ownership

    original = Path.cwd()
    try:
        os.chdir(source_run)
        # Match initializeMesh without importing the model runner, whose
        # legacy module-level CLI parser interprets this benchmark's command.
        checkpoint_mesh = modelfunc.getMeshFromCheckPoint(settings["initFile"], {"comm": comm})
        mesh, Q, _, _ = modelfunc.setupMesh(
            settings["meshFile"], degree=1, meshOversample=2,
            newMesh=checkpoint_mesh, comm=comm)
        ownership = scalar_ownership(Function(Q))
        x, y = SpatialCoordinate(mesh)
        local = np.stack((np.asarray(Function(Q).interpolate(x).dat.data_ro),
                          np.asarray(Function(Q).interpolate(y).dat.data_ro)), axis=1)
    finally:
        os.chdir(original)
    pieces = comm.gather((ownership.owned_start, ownership.owned_stop, local), root=0)
    if comm.rank:
        return None
    nodes = int(ownership.global_size)
    coordinates = np.full((nodes, 2), np.nan, dtype=np.float64)
    coverage = np.zeros(nodes, dtype=np.uint8)
    for start, stop, values in pieces:
        if values.shape != (stop - start, 2):
            raise ValueError("PIG coordinate ownership disagrees with scalar space")
        coordinates[start:stop] = values
        coverage[start:stop] += 1
    if not np.all(coverage == 1) or not np.isfinite(coordinates).all():
        raise ValueError("PIG coordinate layout is incomplete or nonfinite")
    return coordinates, sorted((int(start), int(stop)) for start, stop, _ in pieces)


def _issm_coordinates(run: Path) -> np.ndarray:
    from ICESEE.applications.issm_model.issm_utils._coordinates import get_issm_node_coordinates
    case = run / "work/applications/issm_model/examples/ISMIP_Choi"
    return np.asarray(get_issm_node_coordinates(dict(
        icesee_path=str(case), data_path="output")), dtype=np.float64)


def prepare(case: str, source_run: Path, output: Path, comm) -> None:
    source_run, output = source_run.resolve(), output.resolve()
    if ((source_run / "exit-status").read_text().strip() != "0" or
            not (source_run / "validation.json").is_file()):
        raise ValueError("real-model source run must finish and pass deep validation")
    params, observations, checkpoint = _paths(case, source_run)
    settings_yaml = yaml.safe_load(params.read_text())
    settings = {**settings_yaml["modeling-parameters"], **settings_yaml["enkf-parameters"]}
    members = int(settings["Nens"])
    if settings["filter_type"] != "LETKF":
        raise ValueError("strong-scaling replay requires a real LETKF source run")
    if (case == "pig" and comm.size != 2) or (case == "issm" and comm.size != 1):
        raise ValueError("PIG preparation needs two ranks; ISSM preparation needs one")
    if case == "pig":
        prepared_coordinates = _pig_coordinates(settings, comm, source_run)
        coordinates, coordinate_intervals = prepared_coordinates if comm.rank == 0 else (None, None)
    else:
        coordinates, coordinate_intervals = _issm_coordinates(source_run), None
    if comm.rank:
        return
    manifest = validate_distributed_checkpoint(checkpoint, number_of_members=members, deep=True)
    blocks = manifest["blocks"]
    nodes = int(blocks[0]["global_size"])
    if (any(int(block["global_size"]) != nodes or
            int(block["global_offset"]) != i * nodes
            for i, block in enumerate(blocks))):
        raise ValueError("replay supports equal-size nodal fields in field-major order")
    if coordinates.shape != (nodes, 2) or not np.isfinite(coordinates).all():
        raise ValueError("physical coordinates do not match checkpoint nodes")
    if case == "pig":
        recorded = sorted({(int(block["owned_start"]), int(block["owned_stop"]))
                           for shard in manifest["shards"] for block in shard["blocks"]
                           if block["name"] == blocks[0]["name"]})
        if recorded != coordinate_intervals:
            raise ValueError("PIG checkpoint partition differs from the two-rank coordinate preparation")
    with h5py.File(observations, "r") as source:
        observed = np.asarray(source["hu_obs"][:, 1], dtype=np.float64)
        standard_deviation = np.asarray(source["R"][1, :], dtype=np.float64)
    if observed.size != nodes * len(blocks) or standard_deviation.shape != observed.shape:
        raise ValueError("recorded observation layout does not match state fields")
    obs_ids = np.flatnonzero(np.isfinite(observed) &
                             np.isfinite(standard_deviation) &
                             (standard_deviation > 0)).astype(np.int64)
    if not obs_ids.size:
        raise ValueError("no accepted physical observations in the source run")
    stage = output.with_name(f".{output.name}.staging")
    if output.exists() or stage.exists():
        raise FileExistsError("preserving existing LETKF replay directory")
    stage.mkdir(parents=True)
    replay_file = stage / "replay.h5"
    with h5py.File(replay_file, "w") as target:
        total = nodes * len(blocks)
        state = target.create_dataset("forecast", (total, members), dtype="f8",
                                      chunks=(min(4096, total), members), fillvalue=np.nan)
        for shard in manifest["shards"]:
            with h5py.File(checkpoint / shard["file"], "r") as source:
                for block in shard["blocks"]:
                    start = int(block["global_offset"]) + int(block["owned_start"])
                    stop = int(block["global_offset"]) + int(block["owned_stop"])
                    for member in shard["member_ids"]:
                        values = np.asarray(source[f"member_{member}/{block['name']}"][:],
                                            dtype=np.float64)
                        if values.shape != (stop - start,):
                            raise ValueError("checkpoint shard has an invalid field slab")
                        state[start:stop, int(member)] = values
        for start in range(0, total, 4096):
            if not np.isfinite(state[start:start + 4096, :]).all():
                raise ValueError("replay forecast has missing or nonfinite member rows")
        target.create_dataset("coordinates_m", data=coordinates)
        target.create_dataset("observation_ids", data=obs_ids)
        target.create_dataset("observation_values", data=observed[obs_ids])
        target.create_dataset("observation_variances", data=standard_deviation[obs_ids] ** 2)
        target.create_dataset("forecast_observations", data=state[obs_ids, :])
    record = {
        "format": "icesee-letkf-real-case-replay-v1",
        "case": case, "source_run": str(source_run),
        "source_commit": (source_run / "source-commit.txt").read_text().strip(),
        "checkpoint_manifest_sha256": _sha(checkpoint / "manifest.json"),
        "observations_sha256": _sha(observations),
        "params_sha256": _sha(params),
        "replay_hdf5_sha256": _sha(replay_file),
        "field_order": [block["name"] for block in blocks],
        "nodes_per_field": nodes, "members": members,
        "observation_rows": int(obs_ids.size),
        "observation_cycle": 1,
        "state_checkpoint_step": 1,
        "coordinate_units": "m", "variance_convention": "physical_standard_deviation_squared",
        "localization_radius_m": float(settings["localization_radius"]),
        "letkf_taper": str(settings.get("letkf_taper", "gaspari_cohn")),
        "target_chunk_size": int(settings.get("letkf_target_chunk_size", 64)),
        "observation_chunk_size": int(settings.get("observation_row_chunk_size", 128)),
        "analysis_memory_budget_mb": float(settings.get("analysis_memory_budget_mb", 256)),
        "timed_scope": "apply_letkf_local only; setup and result writing excluded",
    }
    (stage / "manifest.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    os.replace(stage, output)
    print(json.dumps({"replay": str(output), "case": case, "members": members,
                      "nodes_per_field": nodes, "observation_rows": int(obs_ids.size)}), flush=True)


def _interval(count: int, ranks: int, rank: int) -> tuple[int, int]:
    quotient, remainder = divmod(count, ranks)
    start = rank * quotient + min(rank, remainder)
    return start, start + quotient + int(rank < remainder)


def run(replay: Path, output: Path, repeats: int, comm) -> None:
    replay, output = replay.resolve(), output.resolve()
    manifest = json.loads((replay / "manifest.json").read_text())
    if manifest["format"] != "icesee-letkf-real-case-replay-v1" or repeats < 1:
        raise ValueError("invalid replay or repeat count")
    hash_error = ("replay HDF5 hash differs from its published manifest"
                  if comm.rank == 0 and
                  _sha(replay / "replay.h5") != manifest["replay_hdf5_sha256"]
                  else None)
    hash_error = comm.bcast(hash_error, root=0)
    if hash_error:
        raise ValueError(hash_error)
    nodes = int(manifest["nodes_per_field"])
    members = int(manifest["members"])
    fields = tuple(manifest["field_order"])
    start, stop = _interval(nodes, comm.size, comm.rank)
    blocks = tuple(DistributedStateBlockLayout(name, i * nodes, nodes, start, stop)
                   for i, name in enumerate(fields))
    layout = DistributedBlockStateLayout(blocks, layout_id=f"replay-{manifest['case']}-v1")
    validate_block_spatial_partition(layout, comm)
    with h5py.File(replay / "replay.h5", "r") as source:
        coordinates = np.asarray(source["coordinates_m"][:], dtype=np.float64)
        slabs = [np.asarray(source["forecast"][i * nodes + start:i * nodes + stop, :])
                 for i in range(len(fields))]
        state = np.concatenate(slabs, axis=0)
        obs_count = int(manifest["observation_rows"])
        obs_start, obs_stop = _interval(obs_count, comm.size, comm.rank)
        obs_slice = slice(obs_start, obs_stop)
        observation_ids = np.asarray(source["observation_ids"][obs_slice], dtype=np.int64)
        observation_values = np.asarray(source["observation_values"][obs_slice], dtype=np.float64)
        variances = np.asarray(source["observation_variances"][obs_slice], dtype=np.float64)
        forecast_observations = np.asarray(source["forecast_observations"][obs_slice, :],
                                           dtype=np.float64)
    forecast = LocalMemberEnsemble(layout, {member: state[:, member].copy()
                                            for member in range(members)})
    local_rows = np.arange(layout.owned_size, dtype=np.int64)
    global_rows = layout.local_to_global_rows(local_rows)
    targets = DistributedAnalysisTargets(
        "all-nodal-fields", local_rows, global_rows,
        coordinates[global_rows % nodes], ("point-state",))
    observations = DistributedObservationCoordinates(
        "point-state", observation_ids, coordinates[observation_ids % nodes])
    topology = SimpleNamespace(
        world=comm, spatial_comm=comm, ensemble_comm=MPI.COMM_SELF,
        world_rank=comm.rank, spatial_rank=comm.rank, spatial_ranks=comm.size,
        ensemble_slot=0, ensemble_groups=1, is_ensemble_root=True)
    kwargs = dict(Nens=members, observation_error_model="diagonal",
                  localization_radius=float(manifest["localization_radius_m"]),
                  letkf_taper=manifest["letkf_taper"],
                  letkf_target_chunk_size=int(manifest["target_chunk_size"]),
                  analysis_memory_budget_mb=float(manifest["analysis_memory_budget_mb"]))

    def read_observations(rows):
        return {member: forecast_observations[rows, member]
                for member in range(members)}

    measured = []
    analysis = None
    for _ in range(repeats):
        comm.Barrier()
        begin = MPI.Wtime()
        analysis = apply_letkf_local(
            forecast, targets, observations, observation_values, variances,
            read_observations, radius=kwargs["localization_radius"],
            topology=topology, icesee_kwargs=kwargs,
            observation_chunk_size=int(manifest["observation_chunk_size"]))
        elapsed = MPI.Wtime() - begin
        measured.append(comm.allgather(float(elapsed)))
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_bytes = int(peak) if os.uname().sysname == "Darwin" else int(peak) * 1024
    memory = comm.gather(peak_bytes, root=0)
    hosts = comm.gather(MPI.Get_processor_name(), root=0)
    cpuinfo = Path("/proc/cpuinfo")
    cpu_model = (next((line.split(":", 1)[1].strip()
                       for line in cpuinfo.read_text().splitlines()
                       if line.startswith("model name")), "unknown")
                 if cpuinfo.is_file() else os.uname().machine)
    cpu_models = comm.gather(cpu_model, root=0)
    gathered = comm.gather(analysis.members, root=0)
    if comm.rank:
        return
    if output.exists():
        raise FileExistsError("preserving existing LETKF scaling result")
    output.mkdir(parents=True)
    result_file = output / "analysis.h5"
    with h5py.File(result_file, "w") as handle:
        result = handle.create_dataset("analysis", (nodes * len(fields), members), dtype="f8")
        for rank, rank_members in enumerate(gathered):
            lo, hi = _interval(nodes, comm.size, rank)
            width = hi - lo
            for field in range(len(fields)):
                for member in range(members):
                    result[field * nodes + lo:field * nodes + hi, member] = (
                        rank_members[member][field * width:(field + 1) * width])
        for row in range(0, result.shape[0], 4096):
            if not np.isfinite(result[row:row + 4096, :]).all():
                raise ValueError("strong-scaling replay produced nonfinite analysis")
    slowest = [max(times) for times in measured]
    report = {
        "format": "icesee-letkf-strong-scaling-run-v1",
        "case": manifest["case"], "replay_hdf5_sha256": manifest["replay_hdf5_sha256"],
        "ranks": comm.size, "spatial_ranks": comm.size, "ensemble_groups": 1,
        "members": members, "nodes_per_field": nodes,
        "fields": list(fields), "observation_rows": int(manifest["observation_rows"]),
        "target_chunk_size": int(manifest["target_chunk_size"]),
        "observation_chunk_size": int(manifest["observation_chunk_size"]),
        "repeat_rank_times_s": measured,
        "repeat_slowest_rank_s": slowest,
        "median_slowest_rank_s": statistics.median(slowest),
        "rank_peak_rss_bytes": memory,
        "rank_hosts": hosts,
        "rank_cpu_models": cpu_models,
        "sweep_order": os.environ.get("ICESEE_SCALING_ORDER"),
        "slurm": {key: os.environ.get(key) for key in (
            "SLURM_JOB_ID", "SLURM_JOB_PARTITION", "SLURM_JOB_NODELIST",
            "SLURM_JOB_NUM_NODES", "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_NODE")},
        "analysis_hdf5_sha256": _sha(result_file),
        "timed_scope": manifest["timed_scope"],
        "source_run": manifest["source_run"],
        "source_commit": manifest["source_commit"],
    }
    (output / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"case": report["case"], "ranks": comm.size,
                      "repeat_slowest_rank_s": slowest,
                      "analysis_hdf5_sha256": report["analysis_hdf5_sha256"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare_args = commands.add_parser("prepare")
    prepare_args.add_argument("--case", choices=("pig", "issm"), required=True)
    prepare_args.add_argument("--source-run", type=Path, required=True)
    prepare_args.add_argument("--output", type=Path, required=True)
    run_args = commands.add_parser("run")
    run_args.add_argument("--replay", type=Path, required=True)
    run_args.add_argument("--output", type=Path, required=True)
    run_args.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.case, args.source_run, args.output, MPI.COMM_WORLD)
    else:
        run(args.replay, args.output, args.repeats, MPI.COMM_WORLD)
