# LETKF revision 3 implementation tracker

Updated 11 November 2026. The [revision 3 blueprint](blueprints/ICESEE_LETKF_Implementation_Blueprint_2026-11-11.pdf) defines the target architecture; [the import handoff](letkf-r3-handoff.md) records the first implemented subset. This tracker records observed evidence and open gates for the continuation branch. A listed command is a reproduction instruction, not evidence unless a result is recorded beside it.

## Source and environments

| Item | Current record |
| --- | --- |
| Imported baseline | `4382241f250064cbb12918f2f994277e5f622fd4`, tree `886ad9befcb824b8ccdd3404cdd072582f52b8c4` |
| LETKF continuation | `3b48945e46efd87430740e709d6d82ed22e84058` batches co-located targets and caches owner-local observation anomalies; `6f20beb9a4974140725ae82556072ca8eef62513` selects ISSM native mesh coordinates. |
| Mac continuation | `continuation/letkf-r3`; private Python 3.14 environment in `/private/tmp/icesee-letkf-r3-venv` |
| PACE continuation | `/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/letkf-r3-continuation`; branch `continuation/letkf-r3` |
| PACE PIG environment | Existing `ICESEE-Spack` Spack environment and `venv-firedrake`; Python 3.11.14, Open MPI 5.0.9, Firedrake/Icepack and parallel h5py import successfully. Use the run record for exact paths and input hashes. |
| PACE ISSM environment | Installed ISSM source is `b2f25df787b9165c0f95d9d4452f674750c2d579`; activation exposes `ISSM_DIR`, `bin/issm.exe`, and MATLAB R2025b. Job `15481888` started MATLAB and initialized the example, then a compiled MEX failed to locate `libmpi.so.40`. The launcher now preserves the activated MPI path. Job `15482437` completed a real compiled ISSM truth solve and then stopped at an overly strict mesh-array shape check (MATLAB writes `fric_x` as `1 × N`); that check is corrected. The project filesystem reports NFS v3 over RDMA. |

## Work packages

| Package | Code and capability | Validation and result | Remaining gate |
| --- | --- | --- | --- |
| LETKF kernel | `src/EnKF/letkf.py`: diagonal-error deterministic transform and exact chunked sufficient statistics | Independent linear Kalman and localization tests in `src/tests/test_letkf.py`; included in 64 passing Mac focused tests | Real-model physical posterior checks |
| Mode-3 small path | `src/parallelization/letkf_runtime.py`, `letkf_cycle.py`, `letkf_bindings.py`: owned rows, stable IDs, physical coordinates and snapshots; exact sparse batched target groups and owner-local anomaly cache | Mac focused suite: 64 passed. Four-rank MPI parity/checkpoint: max error `3.33e-16`; eight-rank: zero; split spatial observations: `1.11e-15`. PACE four-rank MPI job `15480548`: **COMPLETED**, max error `8.88e-16`. | Store-only cycle, total in-flight byte accounting, native/model memory and large-case routing |
| PIG LETKF | `applications/icepack_model/examples/idealized_pig/mode3_runner.py`; short preset, launchers and result readers in `pace/letkf_*` | First unbatched PACE job `15479869` was canceled after its first checkpoint because reference target scheduling was too slow. Batched job `15480628`: **COMPLETED 0:0** in 15m12s, three real forecast steps, two analyses at 0.05/0.10 yr. Deep checkpoint validation passed; all five physical fields have 54,123 finite nodes/member and nonzero final ensemble spread. Fresh-process restart job `15481452`: **COMPLETED 0:0**; all 1,082,460 final member-field values match the uninterrupted run exactly (max absolute and relative error zero). | Broader geometry/scientific diagnostics and memory scaling remain open |
| ISSM compatibility LETKF | `applications/issm_model/examples/ISMIP_Choi/mode3_runner.py` uses physical mesh x/y and excludes missing observations; the 0.4-year preset derives a bed prior after the truth solve. LETKF now applies shared increment bounds and ISSM nodal geometry, velocity and friction controls. Mode 3 starts only one MATLAB server. | Ten focused ISSM tests passed on PACE. Job `15483934` **COMPLETED 0:0**: two real member spinups (peak speeds 1750/1744 m/yr), two compiled forecast steps and two LETKF analyses with no persistence fallback. The deep reader passed all six finite fields on 3347 native nodes/member, positive thickness and friction, physical truth time columns, 10041 configured observations per cycle and committed checkpoints. Final mean member spread: thickness 0.070 m, surface 0.548 m, friction 57.94 in native units. Earlier job `15482885` is retained as a failed physical smoke comparison. | Broader geometry/parameter diagnostics, bridge restart and aligned EnKF comparison before scientific qualification |
| F0 baseline | `scripts/benchmarks/run_issm_forecast_scaling.py` measures command and Slurm job cgroup memory, `/proc` I/O and file totals; ICESEE attaches application phase timings. Its updated sampler traverses every job step to include compiled solver workers. | Accepted bridge job `15483934`: measured command 120.25 s, application 115.11 s, process-tree peak RSS 2.867 GB, PSS 2.609 GB, sampled step cgroup 2.735 GB; 50 files / 79.9 MB. `/proc` counters reported 873 MB read and 2.715 GB written. This run predates the all-step cgroup sampler, and phase timings do not yet isolate MATLAB marshalling, compiled loading and PDE solve. Source commit `1d5d9e2`, ISSM source `b2f25df`, dt 0.2; per-run hashes and library pins are retained. | Rerun with all-step sampler; separate startup/marshalling/PDE/analysis/stage-out costs, shared/local I/O and metadata counts |
| F1 direct compiled | `scripts/benchmarks/replay_issm_native_input.py` and `pace/direct_replay.sbatch` stage a frozen bridge `.bin/.toolkits` pair into a fresh job-private directory and launch installed `issm.exe` via Slurm, without starting MATLAB. | Job `15484484` **COMPLETED 0:0**: the direct one-rank `TransientSolution` produced a 295118-byte `.outbin` byte-identical to the same-input bridge output (SHA-256 `12e2ebbb60ed7a17bed07a6244b874605c75bb3dc05dba63214c8c0a46516ac7`). Solver binary SHA-256 `7df3b1ddfcc9dfa507f339db5b32fb9db1fa96f3a0e5f5b03cb2983756ef83b6`. This is direct compiled replay from a bridge-prepared input, not a native DA cycle. | Explicit prepare-only export before any bridge solve, portable manifest/forcing/layout identity, direct forecasting from the realized prior and field/time parity |
| F2 persistent ISSM | No C++ persistent worker or owned-state transport | Not implemented | Version-pinned extension, exact event stepping, local export/import, native geometry/inversion support, checkpoint and MATLAB-free restart |
| HPC storage and recovery | Existing sharded checkpoint manifests and member stores | Small-path checkpoint parity on Mac | Row/store iterator commits, native model restart state, bounded staging and interruption recovery on PACE |
| F3 qualification | No controlled LETKF/ISSM scaling campaign | Not measured | Paired PACE memory/I/O/throughput scaling and aligned scientific comparisons |

## Reproduction and run records

The Mac focused suite was run with the imported source on `PYTHONPATH` and the private environment above:

```bash
python -m pytest -q \
  src/tests/test_letkf.py src/tests/test_letkf_cycle.py \
  src/tests/test_issm_letkf_coordinates.py \
  src/tests/test_distributed_analysis.py src/tests/test_distributed_local_analysis.py \
  src/tests/test_distributed_local_runtime.py src/tests/test_distributed_memory.py \
  src/tests/test_distributed_native_cycle.py src/tests/test_distributed_streaming_runtime.py
mpiexec -n 4 python scripts/benchmarks/run_letkf_mpi_parity.py 5 2
mpiexec -n 8 python scripts/benchmarks/run_letkf_mpi_parity.py 2 2
mpiexec -n 4 python scripts/benchmarks/run_letkf_mpi_parity.py 5 2 1
```

The PACE PIG job uses four ranks on one `cpu-small` node, two spatial ranks per model group, four members, three 0.05-year forecast steps and analysis at 0.05 and 0.10 years. It selects a fresh `pace_runs/letkf-short-JOBID/data` directory, rolling two-checkpoint retention and no full ensemble history. Launch from the imported PIG example directory with `sbatch pace/letkf_short.sbatch`. The completed job `15480628` launched from source commit `3b48945`, input hashes and environment recorded in its run directory. The final runtime reporter read Git after an ISSM-only fast-forward during the job and reports `6020c57`; the launch record identifies the PIG source actually loaded. Do not fast-forward an active job's checkout in later runs. `pace/validate_letkf_short.py` wrote passing `validation.json`. Maximum per-rank RSS was 1.171 GB; the sum of per-rank peaks was 3.455 GB (not simultaneous node peak). Checkpoint write traffic was 34.64 MB across ranks. These are one-run measurements, not scaling results.

The isolated fresh-process PIG restart launcher is `pace/letkf_resume.sbatch` with `ICESEE_RESUME_SOURCE_RUN=15480628`. Job `15481452` copied the completed run's 42 MB data tree, omitted only the final step-2 checkpoint, and resumed from committed step 1. `pace/validate_letkf_resume.py` compared every final member/field slab against the original: 1,082,460 values, maximum absolute and relative difference zero. Its `validation.json` is in `pace_runs/letkf-resume-15481452`.

The ISSM compatibility preset and launcher are `applications/issm_model/examples/ISMIP_Choi/pace/letkf_short.yaml` and `letkf_short.sbatch`. The job stages mutable MATLAB and ISSM example files under a fresh `pace_runs/letkf-short-JOBID` directory and records a compute-node F0 measurement. Job `15481888` failed with missing `libmpi.so.40`; job `15482437` completed a truth PDE solve before a mesh-array shape error; job `15482666` completed truth and a radar-conditioned bed prior before missing observation context. Job `15482885` completed the bridge but substituted persistence and produced nonpositive analyzed friction, so it remains an engineering smoke result. Job `15483934` is the first short bridge case passing the deep physical/checkpoint reader without forecast fallback. The reader interprets `hu_obs` as state rows by cycle and `R` as cycle by state row, and checks only configured observation fields. Run it with `python pace/validate_letkf_short.py pace_runs/letkf-short-15483934` in the activated PACE environment. The direct replay command is `ICESEE_SOURCE_RUN=.../pace_runs/letkf-short-15483934 sbatch pace/direct_replay.sbatch`; result job `15484484` retained its input hashes and byte-parity report under `pace_runs/direct-replay-15484484/solver`.

## Next acceptance decisions

1. Check PIG geometry and scientific diagnostics beyond the existing finite/spread/restart checks.
2. Extend the passing short ISSM bridge case with a fresh-process checkpoint restart, detailed geometry/parameter diagnostics and an aligned EnKF/fixed-filter reference.
3. Rerun F0 with the all-step cgroup sampler and phase-level timing. Keep `dt=0.2` for the initial paired baseline.
4. Complete F1 prepare-only export and then implement F2 against the pinned installed ISSM stack. Record source commits separately for LETKF, forecast and storage changes.

The F1 replay proves one MATLAB-free compiled solve from frozen input. No claim of a MATLAB-free DA loop, persistent worker, full process-memory bounds, controlled speedup or continental readiness is made by the current results.
