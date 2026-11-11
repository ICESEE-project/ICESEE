# ICESEE LETKF revision 3: paper experiment plan

This plan fixes comparison rules before the F3 campaign. The evidence ledger is [`letkf-r3-research-record.md`](letkf-r3-research-record.md). Current short-run results establish correctness and feasibility; they are not entries in a controlled speedup or scientific-score figure.

The [LETKF strong-scaling protocol](letkf-strong-scaling.md) adds separate fixed-input analysis tests for Icepack and ISSM. Their analysis-only efficiency must be reported separately from end-to-end backend efficiency and numerical/scientific accuracy.

## Comparisons

| Question | Hold fixed | Change | Primary result |
| --- | --- | --- | --- |
| Forecast backend | Realized member priors, physics, forcing, dt/event times, solver settings, output/checkpoint policy, filter, observation stream, allocation | MATLAB bridge, fresh `issm.exe`, persistent ISSM worker | End-to-end wall time, core-hours, process-tree/cgroup memory, shared/local I/O, identical-input member fields |
| Analysis method | One validated forecast backend and identical realized forecast ensemble, observations, diagonal physical R, process noise, controls, output policy, ensemble size and allocation | Stochastic EnKF, global ETKF/reference, localized LETKF | Withheld-observation RMSE, ensemble spread/coverage, physical consistency, wall/core-hours |
| Storage policy | Forecast/filter/seed/topology, durable checkpoint cadence, output fields | Shared working storage, staged node-local working storage | Durable-result equality, shared/local bytes and metadata operations, stage time, process memory |
| Strong scaling | Fixed domain, mesh, ensemble, time horizon, observations and output policy | Total ranks; solver ranks/member versus concurrent groups | Slowest-rank end-to-end time and strong-scaling efficiency relative to smallest qualifying allocation |
| Weak scaling | Fixed per-group mesh/member/observation work, time horizon and output policy | Domain or ensemble workload proportional to groups/ranks | Per-group throughput, memory/rank and weak-scaling efficiency relative to smallest qualifying allocation |

The backend comparison is staged first with a fixed filter. The filter comparison follows on one validated backend. No table compares the 4 min 7 s PIG store EnKF run to the 15 min 12 s PIG LETKF run as an efficiency estimate: their filters and analysis workloads differ.

## Reproducible run unit

Each run records its source commit and dirty status; ISSM source/build and binary hashes; Python/MATLAB/MPI/PETSc versions and MPI library paths; mesh/forcing/input/configuration hashes; member prior IDs and random seeds; observation IDs, values, QC mask, coordinate units and diagonal variances; localization convention/radius; process-grid placement and allocation; physical time-grid and event schedule; checkpoint/output policy; raw logs; and deep validation. An immutable comparison manifest lists the paired run IDs and verifies all controlled fields before a metric enters a paper table.

For one compute run, report the **maximum rank phase time** and total wall time. Report process memory as both simultaneous process-tree RSS/PSS and job/node cgroup peaks; sum-of-rank individual peaks is identified separately. Distinguish native-model memory, member-store/index/cache memory, MPI memory and analysis workspace when attribution is available. Report on-disk size/file count and measured read/write bytes, operation counts, metadata operations, active writers, and open-file peak for shared and node-local filesystems separately. A cgroup or `/proc` byte count is not a filesystem metadata trace.

Record phase costs for preparation/staging, MATLAB startup and model loading, marshalling, compiled launch/initialization/PDE solve, field collection/packing, observation evaluation, analysis, finalization/inversion, checkpoint and stage-out. Job `15489291` separated bridge calls and LETKF work while exactly reproducing all 120,492 retained checkpoint values from the same-input F0 run `15486475`; finer MATLAB/ISSM tracing remains a prerequisite for a complete F0 breakdown.

## Correctness and recovery gates

1. Independently check the LETKF mean/covariance and localization convention on linear fixtures; repeat MPI parity for uneven ownership, empty owners, multiple observation kinds, and `Nens > ensemble_groups`.
2. Confirm physical units/layout, event times, positivity, geometry/constraint identities, enabled forcing and inversion behavior, and observation QC on every real-model configuration.
3. In native ISSM tests, make MATLAB unavailable during the tested forecast–analysis interval. Compare same-input fields and diagnostics against the bridge or direct compiled solver with a stated tolerance. Byte identity is appropriate for deterministic same-build/no-analysis probes; analyzed-physics comparisons need field-specific tolerances.
4. Restart from a complete native and DA checkpoint on a fresh worker, fresh allocation, and different node. Verify every required member partition and checksum before exposing the manifest. Delete the prior local working directory; compare the full resumed trajectory with an uninterrupted run.
5. Interrupt stage-out, remove/corrupt one partition, use a stale epoch, and kill one worker. The restart must choose the previous complete ensemble checkpoint or fail collectively without publishing a partial state. Record all failed and recovered runs.
6. Verify no whole-member snapshot is retained on the continental path, and budget resident state rows, observation caches, active transforms, eigensolver workspace and total in-flight communication in bytes. Test high ensemble and dense-neighborhood cases without thinning observations or changing radius.

The current native engineering probe passes only the friction-only, one-ISSM-rank portion of these gates. It does not authorize a full six-field or inversion-capable native backend.

## Scientific outcome definitions

- Use withheld observations and spatially separated validation regions that never enter an analysis cycle. Report RMSE and bias by field and region, and include forecast-only and persistence controls.
- Report spread/skill and empirical coverage of stated predictive intervals. Use physical units and the same mask/QC policy for every method.
- Report thickness and friction positivity, surface/bed/base identities, grounding-line/mask consistency, and solver convergence/fallback frequency.
- Match the realized initial ensemble and observation/error stream across methods; carry multiple seeds and controlled repeats. Use the same tuning budget for every filter. Publish both equal-ensemble and equal-compute-budget comparisons.
- Define statistical summaries before inspecting F3 results: per-run values, median and range across repeats, and paired differences with uncertainty intervals. Do not claim superiority from one short run.

## Planned figures and tables

1. Architecture diagram: shared LETKF row engine, owned observation shards, persistent ISSM worker groups, and durable checkpoint publication.
2. Numerical validation: independent Kalman/localization errors and MPI parity across ownership layouts.
3. Same-input ISSM field parity and non-0.2 time contract, with units and tolerances stated.
4. F0–F2 phase/memory/I/O table for aligned forecast backends, with setup and steady-state separated.
5. Strong and weak scaling plots: slowest-rank time, ensemble throughput, core-hours, cgroup memory, communication and I/O.
6. Scientific results: withheld RMSE, spread/coverage and physical consistency by model, seed and filter.
7. Recovery table: failure injected, last complete checkpoint selected, state/trajectory agreement and recovery cost.

Figures 4–7 require new controlled measurements. They should not be populated from the existing heterogeneous smoke and engineering runs.
