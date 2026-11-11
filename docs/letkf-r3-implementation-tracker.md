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
| PACE ISSM environment | Installed ISSM source is `b2f25df787b9165c0f95d9d4452f674750c2d579`; activation exposes `ISSM_DIR`, `bin/issm.exe`, and MATLAB R2025b. Compute-node source/build/MPI ABI and license validation remain open. |

## Work packages

| Package | Code and capability | Validation and result | Remaining gate |
| --- | --- | --- | --- |
| LETKF kernel | `src/EnKF/letkf.py`: diagonal-error deterministic transform and exact chunked sufficient statistics | Independent linear Kalman and localization tests in `src/tests/test_letkf.py`; included in 64 passing Mac focused tests | Real-model physical posterior checks |
| Mode-3 small path | `src/parallelization/letkf_runtime.py`, `letkf_cycle.py`, `letkf_bindings.py`: owned rows, stable IDs, physical coordinates and snapshots; exact sparse batched target groups and owner-local anomaly cache | Mac focused suite: 64 passed. Four-rank MPI parity/checkpoint: max error `3.33e-16`; eight-rank: zero; split spatial observations: `1.11e-15`. PACE four-rank MPI job `15480548`: **COMPLETED**, max error `8.88e-16`. | Store-only cycle, total in-flight byte accounting, native/model memory and large-case routing |
| PIG LETKF | `applications/icepack_model/examples/idealized_pig/mode3_runner.py`; short preset, launchers and result readers in `pace/letkf_*` | First unbatched PACE job `15479869` was canceled after its first checkpoint because reference target scheduling was too slow. Batched job `15480628`: **COMPLETED 0:0** in 15m12s, three real forecast steps, two analyses at 0.05/0.10 yr. Deep checkpoint validation passed; all five physical fields have 54,123 finite nodes/member and nonzero final ensemble spread. | Fresh-process restart and final trajectory comparison are prepared but not yet executed; broader scientific diagnostics and memory scaling remain open |
| ISSM compatibility LETKF | `applications/issm_model/examples/ISMIP_Choi/mode3_runner.py` now resolves `mesh_idxy_0.h5` physical x/y in native vertex order, checks indices/finiteness and excludes missing observation rows; isolated 0.4-year preset/launcher | Two coordinate policy/provider tests passed on Mac; PACE YAML parsed with LETKF, 15 km radius and explicit mesh source | Run actual ISSM bridge case; inspect units/geometry/constraints/diagnostics and compare same-input filter baselines |
| F0 baseline | `scripts/benchmarks/run_issm_forecast_scaling.py` can measure a real compute-node command's process tree, cgroup memory, `/proc` I/O and run files, and attach ICESEE phase report | Local command smoke test passed; no measured ISSM forecast yet | Real short `dt=0.2` forecast, phase splits within MATLAB/solver, shared/local I/O and metadata counts |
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

The isolated fresh-process PIG restart launcher is `pace/letkf_resume.sbatch` with `ICESEE_RESUME_SOURCE_RUN=15480628`. It copies the completed run's 42 MB data tree, omits only the final step-2 checkpoint from the copy, and resumes from committed step 1. Run `pace/validate_letkf_resume.py` against original and resumed run directories to compare every final member/field slab.

The ISSM compatibility preset and launcher are `applications/issm_model/examples/ISMIP_Choi/pace/letkf_short.yaml` and `letkf_short.sbatch`. The job stages all mutable MATLAB and ISSM example files under a fresh `pace_runs/letkf-short-JOBID` directory, leaves the installed ISSM example untouched, and records a compute-node F0 measurement. Submit from that example directory with `sbatch pace/letkf_short.sbatch` only after verifying the retained environment and pins.

## Next acceptance decisions

1. Run the prepared PACE PIG fresh-process restart and compare all final member fields against job `15480628`. Check geometry and scientific diagnostics beyond the existing finite/spread checks.
2. Create a same-input short ISSM compatibility case with physical native nodal coordinates and supported options. Run the bridge inside an allocated compute job and compare with its EnKF/fixed-filter reference.
3. Pin the installed ISSM source and build, then turn F0 inventory into a measured short forecast. Keep `dt=0.2` for the initial paired baseline.
4. Implement F1 and F2 only against the pinned installed ISSM stack. Record source commits separately for LETKF, forecast and storage changes.

No claim of MATLAB-free ISSM forecasting, full process-memory bounds, controlled speedup or continental readiness is made by the current results.
