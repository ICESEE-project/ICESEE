# LETKF Revision 3 implementation handoff — 11 November 2026

Base: `e1e4ce8fd4f33a642f41c18fcec16f4374f0c1b0`, freshly fetched from ICESEE-project/ICESEE main. Branch: `implementation/letkf-r3-20261111`. The original checkout was not edited. No simulations or deployment were run. No on-disk AGENTS.md was found in this workspace or applicable parents; Brian supplied the ICESEE project-context instructions in chat.

## Implemented

- One pure NumPy LETKF kernel, unnormalized anomalies, physical diagonal variances, exact streamed sufficient statistics, symmetric eigen square root, and raw-row ensemble transform. No stochastic EnTKF oracle or energy truncation.
- Gaspari–Cohn localization (radius means outer cutoff), explicit top-hat reference, zero-weight/empty identity, finite-value/positive-variance guards.
- Small-case Mode-3 runtime reusing topology, stable-ID row assembly, native lifecycle, controls, owned snapshots and sharded checkpoints. It streams q observation rows per target; reduces only ensemble-space G/g across spatial ranks. Empty owners and ensemble slots participate. It does not gather whole members at a leader.
- Explicit LETKF dispatch in the existing native cycle; physical nodal bindings for PIG and the existing ISSM MATLAB compatibility bridge. Missing observations are excluded, not replaced by zero. ISSM requires `letkf_node_coordinates` explicitly in physical native nodal order. These application bindings have not run with either PDE engine.
- Early configuration refusals before loader output cleanup: unknown filters, unsupported modes, non-diagonal errors, unsupported store-only/global-parameter paths, explicit stochastic factor options. Existing EnKF analysis equations are unchanged.
- PIG checkpoint run identity includes LETKF convention/error digest and selected controls, alongside existing time/noise identity. The standalone cycle writes LETKF identity metadata. This is not yet a complete policy-identity audit across every native option.
- F0 inventory command records executable hashes/MPI/filesystem information and explicitly lists unmeasured requirements. It does not launch a forecast or claim a process-memory/I/O baseline.

## Evidence and reproduction

Use a Python environment with NumPy, scipy, pytest, h5py and mpi4py. The task-private environment is `../audit-env/bin/python` from this worktree. Some tests import `src`, others import `ICESEE`; a private symlink `/tmp/icesee-letkf-imports/ICESEE` points at THIS worktree, avoiding imports from the unchanged original checkout.

```bash
PYTHONPATH=/tmp/icesee-letkf-imports:$PWD ../audit-env/bin/python -m pytest -q \
  src/tests/test_letkf.py src/tests/test_letkf_cycle.py \
  src/tests/test_distributed_analysis.py src/tests/test_distributed_local_analysis.py \
  src/tests/test_distributed_local_runtime.py src/tests/test_distributed_memory.py \
  src/tests/test_distributed_native_cycle.py src/tests/test_distributed_streaming_runtime.py
mpiexec -n 4 ../audit-env/bin/python scripts/benchmarks/run_letkf_mpi_parity.py 5
mpiexec -n 8 ../audit-env/bin/python scripts/benchmarks/run_letkf_mpi_parity.py 2
python scripts/benchmarks/run_issm_forecast_scaling.py --working-path .
```

Results: **60 passed** in the focused suite (19 new tests plus 41 existing). Four-rank 2x2 grid/five members: maximum absolute error `5.55e-16`. Eight-rank 4x2 grid/two members: error `0`, including empty member slots. Both MPI runs write and restore real sharded checkpoints and compare every locally owned member field exactly. Native lifecycle test verifies actual LETKF dispatch and restoration into a fresh member pool. Linear weighted/unweighted Kalman means and covariances are independent references. MPI/container hwloc and UCX diagnostics appear in logs; runs exit successfully.

Broader dispatch/config/checkpoint suites: **55 passed, 11 failed, 1 skipped**. Repeating the identical selection on untouched main reproduces the identical 11 failures: missing `tqdm`/application bootstrap dependencies and absent tracked rebuttal experiment YAML fixtures. Logs preserve both runs. This is not an all-tests-pass claim.

## Remaining gates

- Snapshot-only path: owned forecast/analysis copies remain, including checkpoint snapshots. No new row-streamed checkpoint writer or disk observation cache is implemented. Budget covers conservative incremental numerical/communication buffers, not total process or model memory. Caller-owned metadata and source snapshots are additional.
- The reference target schedule serializes target solves across spatial owners, rereading/reobserving chunks per target. It is a correctness implementation, not the sparse concurrent routing needed for high-rank efficiency. No speedup or continental-readiness claim.
- Serial mathematical reference is callable as `src.EnKF.letkf.analyze`; Mode-0 application driver wiring is not implemented and LETKF is refused there. Mode 1/2 LETKF are refused. Existing distributed stochastic behavior remains available.
- PIG and same-engine ISSM physical binding smoke tests remain blocked by absent Firedrake/Icepack, MATLAB, installed ISSM and real initialized model inputs. No PDE integration/science result is asserted. Full collective error recovery through model-side failures still requires engine-specific validation; no failure-injected native-worker test has run.
- F0 is inventory only: actual ISSM build/MPI ABI/MATLAB release, phase times, process-tree PSS/node memory and filesystem metadata/byte traffic are still missing. Use dt=0.2 for the paired forecast baseline; non-0.2 first-step repair remains separate.
- F1 preparation/export and direct compiled forecast, F2 persistent C++ worker, native geometry/constraints/ghost/inversion/forcing ports, MATLAB-unavailable acceptance and worker restart are NOT implemented or tested. Upstream reference d063f268d6ffc72fb1cda6cf67d9584f0a474db0 is source-inspection evidence only. No installed headers/library/build exist here to pin or compile against. Unsupported native backend selection refuses rather than silently invoking MATLAB.

## Moving to Mac or PACE

No SSH config/agent or installed numerical model is exposed to this cloud process. The computer-use inventory for this thread exposes a Linux desktop; Brian reports establishing a Mac connection elsewhere, but that Mac has not become visible through this thread's tools yet.

Apply the exported patch in an isolated worktree on the destination, leaving ongoing simulations alone:

```bash
# From an existing destination ICESEE clone; adjust patch path to its download.
git fetch origin main
git worktree add -b implementation/letkf-r3-20261111 ../ICESEE-letkf-r3 e1e4ce8fd4f33a642f41c18fcec16f4374f0c1b0
cd ../ICESEE-letkf-r3
git am /absolute/path/to/ICESEE_LETKF_R3.patch
```

Then inspect destination AGENTS.md, pin the actual numerical environment, and rerun the focused and MPI tests before model integration. Do not run the import-time application config loader against an existing simulation data_path.
