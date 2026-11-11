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
| ISSM compatibility LETKF | `applications/issm_model/examples/ISMIP_Choi/mode3_runner.py` resolves `mesh_idxy_0.h5` physical x/y in native vertex order, checks indices/finiteness and excludes missing observation rows; isolated 0.4-year preset/launcher. An opt-in setup derives the bed prior from the completed truth solve before member initialization. The truth reference puts the initialized state at t=0 and the two actual ISSM transient outputs at t=0.2 and t=0.4. | Eight ISSM orchestration/coordinate/time-column tests passed in a PACE allocation before job `15482885`. That job **COMPLETED 0:0**, ran two actual member forecast/LETKF cycles and wrote private native inputs and checkpoints, but MATLAB substituted persistence after catastrophic forecast velocities (~40 km/yr) and LETKF produced negative friction (minimum about −86k). The deep physical validator refused it. The next short preset uses gentler, still nonzero initial perturbations; the ISSM LETKF path now applies shared increment limits plus nodal geometry, velocity and friction constraints. A real rerun must prove these controls and absence of fallback. | Scientifically valid bridge case, detailed geometry/parameter diagnostics, same-input filter comparison |
| F0 baseline | `scripts/benchmarks/run_issm_forecast_scaling.py` measures a compute-node command's process tree, cgroup memory, `/proc` I/O and run files, and attaches ICESEE phase report | Job `15482885` measured the complete bridge smoke workload: 428.15 s, simultaneous sampled process-tree peak RSS 2.914 GB, PSS 2.653 GB, cgroup peak 3.769 GB; 50 files / 79.9 MB in the working tree. Its wall time includes a long wait on a duplicate dead MATLAB server, and forecasts used physical persistence fallbacks, so it is **not an accepted F0 science or timing baseline**. Mode 3 now bypasses the legacy duplicate setup and its launcher samples at 0.1 s. | Valid short `dt=0.2` forecasts without fallback; separate MATLAB/solver phase timings, shared/local I/O and metadata counts |
| F1 direct compiled | No prepare-only portable native input bundle or direct launcher | Not implemented | Exact installed ISSM build/input export, MATLAB-exited direct forecast and same-input parity |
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

The ISSM compatibility preset and launcher are `applications/issm_model/examples/ISMIP_Choi/pace/letkf_short.yaml` and `letkf_short.sbatch`. The job stages mutable MATLAB and ISSM example files under a fresh `pace_runs/letkf-short-JOBID` directory and records a compute-node F0 measurement. Job `15481888` failed during truth generation with `libmpi.so.40` missing from MATLAB's dynamic loader path; `stdout.log` and `environment.txt` are retained. With the MPI path preserved, job `15482437` completed the truth PDE solve; its core reported `FemModel` initialization 0.12686 s, core solve 1.15994 s, linear solver 0.512911 s. It stopped at the post-solve mesh check because the `fric_x` dataset was shaped `1 × 3347`; the check now uses total element count. Job `15482666` completed the truth solve and generated a 2-member bed prior conditioned on 430 radar nodes, but stopped on missing observation context. Job `15482885` completed the bridge and private native execution, but its physical fallbacks and nonpositive analyzed friction make it an engineering smoke result only. The early mode-3 dispatch removes duplicate MATLAB startup; the result checker now rejects persistence fallbacks. A corrected full rerun is required.

## Next acceptance decisions

1. Check PIG geometry and scientific diagnostics beyond the existing finite/spread/restart checks.
2. Rerun the short ISSM compatibility case with preserved MPI paths and generated bed prior. Accept it only after real truth, ensemble and forecast solves complete and the results pass validation; compare with its EnKF/fixed-filter reference.
3. Pin the installed ISSM source and build, then turn F0 inventory into a measured short forecast. Keep `dt=0.2` for the initial paired baseline.
4. Implement F1 and F2 only against the pinned installed ISSM stack. Record source commits separately for LETKF, forecast and storage changes.

No claim of MATLAB-free ISSM forecasting, full process-memory bounds, controlled speedup or continental readiness is made by the current results.
