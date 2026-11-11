"""Small real-ISSM, two-member persistent-worker LETKF coupling probe.

This is an engineering probe, not a science preset or the distributed native
backend. It deliberately supports one ISSM rank per worker, one synthetic Vx
observation per cycle, and bounded friction-only updates. The generic LETKF
kernel performs the analysis; all other native fields remain unchanged.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import queue
import shutil
import struct
import subprocess
import threading
import time

import h5py
import numpy as np

from native.issm_worker.read_owned_fields import FIELDS, HEADER, FIELD_HEADER, _read_file, validate
from src.EnKF.letkf import analyze, taper_weights


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_owned(path: Path, source: dict, coefficient: np.ndarray) -> None:
    if source["nranks"] != 1 or source["rank"] != 0 or source["seconds_per_year"] is None:
        raise ValueError("friction-cycle probe requires a single-rank v2 export")
    _, _, original = source["fields"]["coefficient"]
    coefficient = np.asarray(coefficient, dtype="<f8")
    if coefficient.shape != original.shape or not np.isfinite(coefficient).all() or np.any(coefficient <= 0):
        raise ValueError("analyzed friction must retain the positive finite owner layout")
    if np.max(np.abs(coefficient - original), initial=0) > 25.0:
        raise ValueError("analyzed friction exceeds the worker-v1 increment cap")
    temporary = path.with_suffix(path.suffix + ".part")
    with temporary.open("wb") as stream:
        stream.write(HEADER.pack(b"ICEROW02", 2, 0, 1, len(FIELDS), source["time_years"]))
        stream.write(struct.pack("<d", source["seconds_per_year"]))
        for name in FIELDS:
            size, indices, values = source["fields"][name]
            if name == "coefficient":
                values = coefficient
            stream.write(FIELD_HEADER.pack(name.encode("ascii"), size, len(indices)))
            stream.write(np.asarray(indices, dtype="<i4").tobytes())
            stream.write(np.asarray(values, dtype="<f8").tobytes())
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temporary, path)


class Worker:
    def __init__(self, *, name: str, executable: Path, solver: Path,
                 srun: str, output: Path, restart: Path | None = None):
        self.name = name
        phase = "restored" if restart else "initial"
        self.log = (output / f"{name}.{phase}.stdout.log").open("w")
        self.errors = (output / f"{name}.{phase}.stderr.log").open("w")
        self.messages: queue.Queue[str] = queue.Queue()
        env = os.environ.copy()
        if restart:
            env["ICESEE_ISSM_WORKER_RESTART"] = str(restart)
        else:
            env.pop("ICESEE_ISSM_WORKER_RESTART", None)
        self.process = subprocess.Popen(
            [srun, "--mpi=pmix", "--exact", "--exclusive", "--ntasks=1",
             "--cpus-per-task=2", "--mem=4G", "--cpu-bind=cores", str(executable),
             "TransientSolution", str(solver), name],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.errors,
            text=True, bufsize=1, env=env,
        )
        self.reader = threading.Thread(target=self._read, daemon=True)
        self.reader.start()

    def _read(self) -> None:
        assert self.process.stdout is not None
        for line in self.process.stdout:
            self.log.write(line)
            self.log.flush()
            if line.startswith("ICESEE_ISSM_WORKER 1 "):
                self.messages.put(line.strip())

    def expect(self, marker: str, timeout: float = 90) -> str:
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            try:
                line = self.messages.get(timeout=min(1, max(0.01, deadline - time.monotonic())))
            except queue.Empty:
                if self.process.poll() is not None:
                    raise RuntimeError(f"{self.name} exited {self.process.returncode} before {marker}")
                continue
            if line.startswith(f"ICESEE_ISSM_WORKER 1 {marker}"):
                return line
            raise RuntimeError(f"{self.name} returned unexpected worker event: {line}")
        raise TimeoutError(f"{self.name} did not report {marker}")

    def command(self, command: str, marker: str) -> str:
        assert self.process.stdin is not None
        self.process.stdin.write(command + "\n")
        self.process.stdin.flush()
        return self.expect(marker)

    def stop(self) -> None:
        if self.process.poll() is None:
            assert self.process.stdin is not None
            self.process.stdin.write("STOP\n")
            self.process.stdin.flush()
            self.process.stdin.close()
        if self.process.wait(timeout=90):
            raise RuntimeError(f"{self.name} stopped with exit {self.process.returncode}")
        self.reader.join(timeout=2)
        self.log.close()
        self.errors.close()

    def terminate(self) -> None:
        if self.process.poll() is None:
            self.process.kill()
        self.process.wait(timeout=10)
        self.reader.join(timeout=2)
        self.log.close()
        self.errors.close()


def _field(shard: dict, name: str, ids: np.ndarray) -> np.ndarray:
    size, owned_ids, values = shard["fields"][name]
    if size != len(ids) or not np.array_equal(owned_ids, ids):
        raise ValueError(f"{name} owner layout differs from stable vertex PIds")
    return values


def _analysis(shards: list[dict], xy: np.ndarray, *, radius: float) -> tuple[list[np.ndarray], dict]:
    ids = shards[0]["fields"]["coefficient"][1]
    if not np.array_equal(ids, np.arange(len(ids), dtype=np.int32)):
        raise ValueError("probe requires one rank owning ordered stable vertex PIds")
    if not np.array_equal(shards[1]["fields"]["coefficient"][1], ids):
        raise ValueError("members disagree on native vertex layout")
    yts = shards[0]["seconds_per_year"]
    if yts is None or shards[1]["seconds_per_year"] != yts:
        raise ValueError("native members disagree on velocity units")
    friction = np.column_stack([_field(s, "coefficient", ids) for s in shards])
    vx = np.column_stack([_field(s, "Vx", ids) * yts for s in shards])
    spread_product = np.abs(friction[:, 0] - friction[:, 1]) * np.abs(vx[:, 0] - vx[:, 1])
    if not np.isfinite(spread_product).all() or spread_product.max() <= 0:
        raise ValueError("no observable member spread for the friction probe")
    observation_id = int(np.argmax(spread_product))
    observed_vx = float(vx[observation_id, 0])  # explicitly synthetic, from member zero
    forecast_vx = vx[observation_id:observation_id + 1, :]
    variance = max(float((forecast_vx[0, 0] - forecast_vx[0, 1]) ** 2 / 4), 1.0)
    distances = np.linalg.norm(xy - xy[observation_id], axis=1)
    weights = taper_weights(distances, radius)
    updated = friction.copy()
    touched = 0
    for row in np.flatnonzero(weights > 0):
        proposed = analyze(friction[row:row + 1, :], forecast_vx,
                           np.array([observed_vx]), np.array([variance]),
                           np.array([weights[row]]))[0]
        updated[row] = np.clip(proposed, friction[row] - 20.0, friction[row] + 20.0)
        updated[row] = np.maximum(updated[row], 1e-9)
        touched += int(np.any(np.abs(updated[row] - friction[row]) > 1e-12))
    if touched == 0:
        raise ValueError("LETKF produced no nonzero friction update")
    return [updated[:, member] for member in range(2)], {
        "observation": "synthetic member-0 Vx at one vertex, m/yr",
        "observation_vertex_pid": observation_id,
        "observation_xy_m": xy[observation_id].tolist(),
        "observed_vx_m_per_year": observed_vx,
        "forecast_vx_m_per_year": forecast_vx[0].tolist(),
        "physical_variance_m2_per_year2": variance,
        "gaspari_cohn_outer_radius_m": radius,
        "candidate_rows": int(np.count_nonzero(weights)),
        "changed_rows": touched,
        "maximum_abs_friction_increment": float(np.max(np.abs(updated - friction))),
        "mean_abs_friction_increment": float(np.mean(np.abs(updated - friction))),
    }


def load_published_checkpoint(manifest_path: Path, *, bundle_roots: tuple[Path, Path],
                              worker_binary: Path, times: dict) -> tuple[dict, list[Path]]:
    """Refuse an incomplete, stale, or wrong-build native ensemble snapshot."""

    checkpoint = json.loads(manifest_path.read_text())
    if checkpoint.get("format") != "icesee-issm-two-member-native-checkpoint-probe-v1":
        raise ValueError("unsupported published native ensemble checkpoint")
    prior_cycle = checkpoint["committed_analysis_cycle"]
    if prior_cycle not in (1, 2):
        raise ValueError("published native checkpoint has the wrong analysis cycle")
    expected_time = times["start"] + prior_cycle * times["step"]
    if abs(checkpoint["physical_time_years"] - expected_time) > 1e-12:
        raise ValueError("published native checkpoint has the wrong physical time")
    if checkpoint["worker_sha256"] != _sha(worker_binary):
        raise ValueError("published native checkpoint has a different worker build")
    if checkpoint["prepared_bundle_sha256"] != [_sha(root / "manifest.json") for root in bundle_roots]:
        raise ValueError("published native checkpoint has different prepared inputs")
    records = checkpoint["partitions"]
    if (len(records) != 2 or [record["member_id"] for record in records] != [0, 1] or
            [record["file"] for record in records] != ["color_0.ckpt", "color_1.ckpt"]):
        raise ValueError("published native checkpoint lacks a canonical member partition")
    paths = []
    for record in records:
        partition = manifest_path.parent / record["file"]
        if not partition.is_file() or partition.stat().st_size != record["bytes"] or _sha(partition) != record["sha256"]:
            raise ValueError("published native checkpoint partition is missing, stale, or corrupt")
        paths.append(partition)
    return checkpoint, paths


def run(bundle_roots: tuple[Path, Path], output: Path, *, worker_binary: Path,
        srun: str, radius: float, restart_after_cycle: int | None = None,
        reference_run: Path | None = None,
        resume_manifest: Path | None = None) -> dict:
    if shutil.which("matlab") is not None:
        raise RuntimeError("MATLAB must be absent from PATH during the worker cycle")
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("native worker cycle requires a PACE compute allocation")
    if restart_after_cycle not in (None, 1, 2):
        raise ValueError("restart cycle must be the first or second analysis")
    if restart_after_cycle and resume_manifest:
        raise ValueError("select in-job restart or a published prior checkpoint")
    manifests = [json.loads((root / "manifest.json").read_text()) for root in bundle_roots]
    for member, manifest in enumerate(manifests):
        if manifest["member_id"] != member or manifest["layout"]["field_order"] != list(FIELDS):
            raise ValueError("prepared bundle member or field layout differs")
        if not manifest["matlab_exited_before_publication"]:
            raise ValueError("MATLAB preparation was not finalized")
        if manifest["physical_time_years"]["horizon_steps"] < 3:
            raise ValueError("probe requires three prepared forecast steps")
    for key in ("source_run", "issm_source_commit", "mesh_sha256"):
        if manifests[0][key] != manifests[1][key]:
            raise ValueError(f"prepared members disagree on {key}")
    if manifests[0]["physical_time_years"] != manifests[1]["physical_time_years"]:
        raise ValueError("prepared members have different time grids")
    times = manifests[0]["physical_time_years"]
    if all("mesh_coordinates" in manifest for manifest in manifests):
        records = [manifest["mesh_coordinates"] for manifest in manifests]
        if records[0] != records[1] or records[0].get("units") != "m" or records[0].get("vertex_pid_base") != 0:
            raise ValueError("prepared members have incompatible physical coordinates")
        path = bundle_roots[0] / records[0]["file"]
        if path.stat().st_size != records[0]["bytes"] or _sha(path) != records[0]["sha256"]:
            raise ValueError("portable physical coordinate asset hash mismatch")
        xy = np.load(path, allow_pickle=False)
        if xy.shape != tuple(records[0]["shape"]):
            raise ValueError("portable physical coordinate shape mismatch")
    else:
        # Legacy probe bundles predate the portable mesh asset.
        mesh = Path(manifests[0]["source_run"]) / (
            "work/applications/issm_model/examples/ISMIP_Choi/output/mesh_idxy_0.h5")
        if _sha(mesh) != manifests[0]["mesh_sha256"]:
            raise ValueError("physical mesh coordinates differ from prepared bundle")
        with h5py.File(mesh) as file:
            ids = np.asarray(file["fric_idx"]).ravel().astype(int) - 1
            native_xy = np.column_stack([np.asarray(file["fric_x"]).ravel(),
                                         np.asarray(file["fric_y"]).ravel()])
        if not np.array_equal(np.sort(ids), np.arange(manifests[0]["layout"]["nodes"])):
            raise ValueError("legacy mesh coordinates do not cover native vertex PIds")
        xy = np.empty_like(native_xy)
        xy[ids] = native_xy
    if xy.shape != (manifests[0]["layout"]["nodes"], 2) or not np.isfinite(xy).all():
        raise ValueError("physical mesh coordinates do not align with native vertex PIds")
    output.mkdir(parents=True, exist_ok=False)
    def stage(member: int, stage_name: str) -> Path:
        name = f"color_{member}"
        root = bundle_roots[member]
        solver = output / stage_name
        solver.mkdir()
        for filename, record in manifests[member]["native_files"].items():
            source = root / name / filename
            if _sha(source) != record["sha256"] or source.stat().st_size != record["bytes"]:
                raise ValueError(f"prepared member {member} input hash mismatch")
            shutil.copyfile(source, solver / filename)
        return solver
    solvers = [stage(member, f"color_{member}") for member in range(2)]
    workers: list[Worker] = []
    cycles = []
    restart_report = None
    start_cycle = 1
    restart_paths = None
    if resume_manifest:
        checkpoint, restart_paths = load_published_checkpoint(
            resume_manifest, bundle_roots=bundle_roots,
            worker_binary=worker_binary, times=times,
        )
        prior_cycle = checkpoint["committed_analysis_cycle"]
        start_cycle = prior_cycle + 1
        restart_report = checkpoint.copy()
        restart_report["source_manifest"] = str(resume_manifest)
    try:
        for member, solver in enumerate(solvers):
            workers.append(Worker(name=f"color_{member}", executable=worker_binary,
                                  solver=solver, srun=srun, output=output,
                                  restart=restart_paths[member] if restart_paths else None))
        for member, worker in enumerate(workers):
            if restart_paths:
                restored = worker.expect("RESTORED")
                if abs(float(restored.split()[-1]) - checkpoint["physical_time_years"]) > 1e-12:
                    raise ValueError("new allocation restored the wrong physical time")
            worker.expect("READY")
            if restart_paths:
                restored_prefix = output / f"resumed_start_member_{member}"
                worker.command(f"EXPORT {restored_prefix}", "EXPORTED")
                before = (resume_manifest.parent.parent /
                          f"postanalysis_{checkpoint['committed_analysis_cycle']}_member_{member}.rank000000.icesee")
                after = Path(str(restored_prefix) + ".rank000000.icesee")
                if _sha(before) != _sha(after):
                    raise ValueError("new allocation did not restore analyzed owner fields exactly")
        if restart_report and restart_paths:
            restart_report["cross_allocation_owned_fields_exact"] = True
        for n in range(start_cycle, 4):
            expected_time = times["start"] + n * times["step"]
            for worker in workers:
                if n == 3:
                    event = worker.command("ADVANCE_FINAL", "ADVANCED")
                else:
                    event = worker.command(f"ADVANCE {expected_time:.17g}", "ADVANCED")
                if abs(float(event.split()[-1]) - expected_time) > 1e-12:
                    raise ValueError("worker advanced to an unexpected physical time")
            prefixes = [output / f"forecast_{n}_member_{member}" for member in range(2)]
            for worker, prefix in zip(workers, prefixes):
                worker.command(f"EXPORT {prefix}", "EXPORTED")
                validate(prefix, expected_time=expected_time)
            shards = [_read_file(Path(str(prefix) + ".rank000000.icesee")) for prefix in prefixes]
            if n < 3:
                analyzed, report = _analysis(shards, xy, radius=radius)
                report["physical_time_years"] = expected_time
                for member, (worker, shard, coefficient) in enumerate(zip(workers, shards, analyzed)):
                    import_prefix = output / f"analyzed_{n}_member_{member}"
                    import_file = Path(str(import_prefix) + ".rank000000.icesee")
                    _write_owned(import_file, shard, coefficient)
                    worker.command(f"IMPORT_FRICTION {import_prefix}", "IMPORTED_FRICTION")
                    check_prefix = output / f"postanalysis_{n}_member_{member}"
                    worker.command(f"EXPORT {check_prefix}", "EXPORTED")
                    check = _read_file(Path(str(check_prefix) + ".rank000000.icesee"))
                    for field in FIELDS:
                        expected = coefficient if field == "coefficient" else shard["fields"][field][2]
                        if not np.array_equal(check["fields"][field][2], expected):
                            raise ValueError(f"native {field} did not match the analyzed import")
                cycles.append(report)
                if restart_after_cycle == n:
                    durable = output / f"checkpoint_{n}"
                    durable.mkdir()
                    records = []
                    for member, worker in enumerate(workers):
                        checkpoint = durable / f"color_{member}.ckpt"
                        worker.command(f"CHECKPOINT {checkpoint}", "CHECKPOINTED")
                        if not checkpoint.is_file() or checkpoint.stat().st_size == 0:
                            raise ValueError("native member checkpoint is missing or empty")
                        records.append({"member_id": member, "file": checkpoint.name,
                                        "bytes": checkpoint.stat().st_size,
                                        "sha256": _sha(checkpoint)})
                    restart_report = {
                        "format": "icesee-issm-two-member-native-checkpoint-probe-v1",
                        "committed_analysis_cycle": n,
                        "physical_time_years": expected_time,
                        "worker_sha256": _sha(worker_binary),
                        "prepared_bundle_sha256": [_sha(root / "manifest.json") for root in bundle_roots],
                        "analysis": report,
                        "partitions": records,
                    }
                    temporary = durable / "manifest.json.part"
                    with temporary.open("w") as stream:
                        json.dump(restart_report, stream, indent=2, sort_keys=True)
                        stream.write("\n")
                        stream.flush()
                        os.fsync(stream.fileno())
                    os.replace(temporary, durable / "manifest.json")
                    for worker in workers:
                        worker.stop()
                    workers.clear()
                    for solver in solvers:
                        shutil.rmtree(solver)
                    solvers = [stage(member, f"restarted_color_{member}") for member in range(2)]
                    for record in records:
                        checkpoint = durable / record["file"]
                        if checkpoint.stat().st_size != record["bytes"] or _sha(checkpoint) != record["sha256"]:
                            raise ValueError("committed native checkpoint partition is incompatible")
                    for member, solver in enumerate(solvers):
                        workers.append(Worker(name=f"color_{member}", executable=worker_binary,
                                              solver=solver, srun=srun, output=output,
                                              restart=durable / f"color_{member}.ckpt"))
                    for member, worker in enumerate(workers):
                        restored = worker.expect("RESTORED")
                        if abs(float(restored.split()[-1]) - expected_time) > 1e-12:
                            raise ValueError("fresh worker restored the wrong physical time")
                        worker.expect("READY")
                        restored_prefix = output / f"restored_{n}_member_{member}"
                        worker.command(f"EXPORT {restored_prefix}", "EXPORTED")
                        before = Path(str(output / f"postanalysis_{n}_member_{member}") + ".rank000000.icesee")
                        after = Path(str(restored_prefix) + ".rank000000.icesee")
                        if _sha(before) != _sha(after):
                            raise ValueError("fresh worker did not restore all exported analyzed fields exactly")
                    restart_report["fresh_worker_owned_fields_exact"] = True
        for worker in workers:
            worker.stop()
        workers.clear()
    except BaseException:
        for worker in workers:
            worker.terminate()
        raise
    final_reports = [validate(prefix, expected_time=times["end"])
                     for prefix in [output / "forecast_3_member_0", output / "forecast_3_member_1"]]
    if reference_run:
        for member in range(2):
            reference = reference_run / f"forecast_3_member_{member}.rank000000.icesee"
            actual = output / f"forecast_3_member_{member}.rank000000.icesee"
            if _sha(actual) != _sha(reference):
                raise ValueError(f"restarted member {member} diverged from the uninterrupted cycle")
    result = {
        "format": "icesee-issm-friction-cycle-probe-v1",
        "scope": "engineering; synthetic observation; friction-only, two members, one native rank each",
        "matlab_available_during_cycle": False,
        "physical_time_years": times,
        "prepared_manifests": [str(root / "manifest.json") for root in bundle_roots],
        "worker_sha256": _sha(worker_binary),
        "cycles": cycles,
        "restart": restart_report,
        "uninterrupted_reference_owned_fields_exact": bool(reference_run),
        "final_fields": final_reports,
        "final_outbin_sha256": [_sha(solver / f"color_{n}.outbin") for n, solver in enumerate(solvers)],
    }
    (output / "validation.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle0", type=Path)
    parser.add_argument("bundle1", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--worker", type=Path, required=True)
    parser.add_argument("--srun", default="/usr/bin/srun")
    parser.add_argument("--radius-m", type=float, default=20000.0)
    parser.add_argument("--restart-after-cycle", type=int, choices=(1, 2))
    parser.add_argument("--reference-run", type=Path)
    parser.add_argument("--resume-manifest", type=Path)
    args = parser.parse_args()
    print(json.dumps(run((args.bundle0, args.bundle1), args.output,
                         worker_binary=args.worker, srun=args.srun,
                         radius=args.radius_m,
                         restart_after_cycle=args.restart_after_cycle,
                         reference_run=args.reference_run,
                         resume_manifest=args.resume_manifest), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
