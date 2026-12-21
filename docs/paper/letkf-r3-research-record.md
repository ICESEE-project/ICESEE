# ICESEE LETKF revision 3: research record

Updated 21 December 2026. The [completed PIG melt study](pig-melt-forecast-20261220.md)
records the matched 82-year simulations, causal forecast model and restart
checks. At year 82, thickness RMSE was 5.47 m for revised EnKF and 4.86 m
for LETKF. Revised EnKF had smaller surface errors on 25 of 26 analysis
dates. Both ensembles retained excess spread. The [accuracy figure](figures/pig-melt-comparison.pdf)
is separate from strong scaling. The [inflation data](evidence/pig-enkf-inflation.csv)
cover all 26 analyses and four subsequent forecast dates. The [experiment
plan](experiment-plan.md) fixes the F3 comparison rules. The
[implementation tracker](../letkf-r3-implementation-tracker.md) records
progress against the revision 3 blueprint.

On 17 December 2026, the continuation merged ICESEE `origin/main` at `7afc3c1` in merge commit `35e22c4`. Main's newer forecast recovery, PIG forcing and observation-coverage changes were combined with the LETKF paths. The LETKF runtime now collectively refuses state target IDs that do not match their owned layout and nonpositive or nonfinite analysis budgets; its ensemble-slot metadata fingerprint includes physical target IDs and observation kinds. Unsupported new ensemble-wide controls, analysis diagnostics and collocated thickness policy are explicitly refused for LETKF pending implementation. Fresh post-merge ISSM job `17257176` (source `6754afb`) completed and passed the deep reader: 3,347 vertices and 10,041 accepted observations in each of two analyses, with no persistence fallback. Its `validation.json` is retained in `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-short-17257176` on PACE. Fresh PIG job `17257175` is the corresponding post-merge gate and must be recorded only after validation.

The additional [LETKF strong-scaling protocol](letkf-strong-scaling.md) fixes Icepack and ISSM analysis-only rank sweeps on real retained states. Its parallel-efficiency figure will be distinct from the numerical and scientific accuracy evidence.

The first ISSM one-job-per-rank sweep passed analyzed-state parity, but Slurm placed rank counts in `cpu-large`, `cpu-medium` and `cpu-small` partitions. Its timing ratios are exploratory and excluded from the paper efficiency figure. Five same-node ISSM allocations then ran all rank counts with bound cores on Xeon Gold 6226 nodes, yielding 23.5% eight-rank efficiency; these shared-node runs remain a sensitivity comparison. Three subsequent **exclusive-node** allocations reserved all 24 cores per node and retained the same replay, source revision and varied rank order. The [primary strong-scaling record](letkf-strong-scaling.md) reports 1.957 to 1.057 s from one to eight ranks, 1.852× speedup, 23.2% efficiency, narrow job-median ranges and state parity for this small analysis-only workload.

## Research questions and claim boundaries

1. Can one deterministic, model-independent localized ensemble transform run with distributed owned rows while reproducing independently checked Kalman and MPI results?
2. Can it complete short real Icepack/PIG and ISSM forecasts and analyses with physical coordinates, observation variances, and controlled model states?
3. Can ISSM forecasting leave MATLAB after preparation, retain a compiled model context across analyses, and recover on a different compute node?
4. How do complete memory, I/O, throughput, and scientific scores change under controlled strong and weak scaling? **Unanswered.**

The current native ISSM analysis is a two-member engineering experiment: one explicitly synthetic velocity observation per cycle updates friction only. Its success demonstrates process coupling and recovery, not a validated ice-sheet assimilation experiment. No current timings establish a speedup because the bridge and native experiments have different scopes and allocations.

## Methods that can already be described

### Ensemble analysis

The shared LETKF kernel uses unnormalised member anomalies and exact ensemble-space sufficient statistics accumulated in observation chunks. Observation error is an explicit positive *physical* diagonal variance. Gaspari–Cohn localization uses the configured radius as the outer zero-weight cutoff. State targets are grouped by co-located physical coordinates and processed in bounded batches. Native observation operators evaluate each immutable forecast member before the transform. Unsupported correlated observation errors and global parameter updates are refused. The small-case mode-3 path retains local member snapshots. A new file-backed path under PACE validation copies the temporary forecast file, reads and writes bounded coalesced target rows, and calls the **same** batched LETKF transform. The original forecast file stays immutable until every request finishes. The HDF5 copy is measured as file bytes; the observation anomaly cache remains budgeted in resident memory. Local fake-model tests pass, but no real-model or continental claim follows until the four-rank PIG gate and larger budgets are measured.

The independent linear Kalman mean/covariance and localization checks are in `src/tests/test_letkf.py`. Mac four- and eight-rank parity and a PACE four-rank MPI run (`15480548`) support the distributed numerical path; maximum reported PACE difference was `8.88e-16` for that fixture. These are numerical tests, not real-model scientific validation.

### Real PIG/Icepack case

The short PIG case uses four MPI ranks on one `cpu-small` node, two spatial ranks per model group, four members, three 0.05-year steps, and analyses at 0.05 and 0.10 years. Its mesh has 54,123 nodes per field and member. The real LETKF job `15480628` completed in 15 min 12 s; the deep checkpoint reader found finite values, positive thickness, and nonzero final spread. Fresh-process job `15481452` resumed from the committed step-1 checkpoint and reproduced all 1,082,460 final member-field values exactly. These runs used a synthetic observation setup; a broader observation and withheld-data evaluation is pending.

A separate real PIG **stochastic EnKF** storage case uses the same short geometric/time-grid shape with file-backed member storage. Job `15488737` completed in 4 min 7 s, with two analyses and a final deep validation. Four ranks recorded 66–68 bounded ensemble-row reads and writes each, and the temporary HDF5 working files were removed after the durable checkpoint committed. The maximum per-rank peak RSS was 1.163 GB and the sum of independent rank peaks was 3.440 GB; this sum is not a simultaneous node peak. Job `15489038` resumed the file-backed run in a fresh process from step 1 and matched all 1,082,460 final values exactly. The LETKF and EnKF runs select different filters and are **not** a runtime comparison.

The first real PIG **file-backed LETKF** run, `15490092` (source `270de11`), completed three forecast steps and two analyses on four ranks. Its deep reader found 54,123 finite nodes for every one of five fields/member, final thickness at least 30 m, nonzero spread, both expected observation times and committed rolling checkpoints. Every rank made two immutable forecast-file clones; no temporary store file remained after exit. The application reported 989.57 s elapsed, maximum individual rank peak RSS 1,169,219,584 bytes, and 247.89 MB logical member-store reads plus 95.27 MB logical writes summed over ranks. The store recorded 223,548–228,006 bulk reads and 223,480–227,940 bulk writes **per rank**, revealing scattered target order as an I/O cost.

Job `15491068` (source `4a22061`) reran the same PIG case after ordering co-located targets by their first owned row and solving each transform only on its target owner. It completed and passed deep validation; **all 3 × 1,082,460 checkpoint values were bitwise identical** to `15490092`. Across four ranks, recorded store reads fell from 907,620 to 21,720 and writes from 902,904 to 17,004. Maximum per-rank store read/write time fell from 19.859/39.380 s to 0.704/1.165 s. Application elapsed was 989.57 versus 869.01 s, but one run per revision on different allocations cannot establish a wall-time speedup. Peak individual rank RSS was similar (1.169 versus 1.173 GB). The exact state parity isolates the implementation change from the scientific output for this case.

Fresh-process file-backed restart job `15491071` resumed `15490092` from committed step 1 and reproduced **all 1,082,460 final member-field values exactly**, with zero temporary store files after exit. A separate snapshot-versus-store comparison used identical science settings except the three storage flags and matching physical-input hashes. The initial 1,082,460 values were bitwise identical. At steps 1 and 2, respectively, 80,335 and 299,848 values differed bitwise because of floating-point evaluation order; maximum absolute differences were `1.82e-12` and `9.09e-12`, with RMS differences `7.13e-14` and `1.97e-13`. **All three checkpoints passed `rtol=1e-10, atol=1e-8`**. This is numerical parity within tolerance, not exact step parity. The retained `storage-parity.json` records every field/member slab comparison; the configured synthetic observations still require a broader scientific evaluation.

### Real ISSM compatibility bridge

The short bridge job `15483934` completed two compiled forecasts and two LETKF analyses on the installed ISSM 2026.2 stack. The deep reader checked all six finite fields on 3,347 native vertices per member, positive thickness and friction, observation-time columns, and committed checkpoints. There was no persistence fallback in the accepted run. The instrumented rerun `15486475` completed from source `4e731da96e8f21ac1ab242a5ccfc9a40cf1a3ba0`, used `dt=0.2` year, and is the F0 memory baseline. The same native source is pinned at ISSM commit `b2f25df787b9165c0f95d9d4452f674750c2d579`; installed `issm.exe` SHA-256 begins `7df3b1dd`.

F0 measured a 120.66 s command and 115.73 s application run. The job cgroup kernel peak was 3,948,703,744 bytes; simultaneous sampled process RSS/PSS peaks were 3,375,747,072/2,864,521,216 bytes. The sampler observed `issm.exe` children, counted 50 files totalling 79,900,694 bytes at the end, and recorded 3,777,675,264 read bytes and 3,968,913,408 write bytes from `/proc` counters. The existing application timer includes truth generation (13.11 s), observation generation (0.049 s), and two fused forecast/analysis calls (16.37 s total).

The instrumented F0 rerun `15489291` (source `249417c`) passed the same deep reader: 3,347 native vertices, 10,041 accepted observation rows in each of two cycles, positive thickness/friction, and two committed analyses without persistence fallback. Its input file hashes matched `15486475` exactly. Direct comparison of every dataset in the initial and two step checkpoints found **0 differences in 120,492 values**. The rerun measured 123.61 s command time and a 4,050,194,432-byte job cgroup peak; one run per revision cannot attribute these differences to instrumentation or run variation. The new application timers reported the following nested phases (one rank, seconds):

| Phase | Seconds | Interpretation |
| --- | ---: | --- |
| MATLAB server and mesh setup | 69.276 | Startup and model/mesh preparation together |
| Ensemble member initialization | 8.366 | Initial member construction |
| Truth and wrong-reference state | 16.444 | Includes 12.121 s truth generation |
| Observation generation | 0.070 | Synthetic observation setup |
| Two forecast/analysis calls | 18.135 | Parent phase; do not add to nested rows |
| Bridge forecast calls | 12.633 | Nested in the two calls |
| LETKF analysis computation | 5.476 | Nested in the two calls, excludes observation evaluation |
| Observation evaluation | 0.016 | Nested in the two calls |
| MATLAB server shutdown | 5.828 | Shutdown cost |

MATLAB marshalling, compiled initialization/PDE, result collection, and shared versus local filesystem operations remain bundled within these phases. The phase values are a measured breakdown for this short case, not a backend speedup comparison.

### Direct and persistent ISSM

F1 prepares a realized member in MATLAB using ISSM's native batch marshalling, exits MATLAB, then runs the installed compiled solver in a separate Slurm job with MATLAB removed from `PATH`. One-step prepare/direct/reference jobs `15485259`, `15485705`, and `15485748` produced byte-identical native inputs and outputs from 0.4 to 0.6 year. The two-step direct job `15487301` reached 0.8 year; a persistent worker without analysis produced byte-identical final output in `15487378` and after same-state native import in `15487704`. Native owned exports cover every vertex. The v2 transport records ISSM's seconds per year (31,536,000); exported Vx/Vy are converted from native m/s to m/yr for comparison, with maximum six-field bridge difference at 0.6 year below `5e-13` in the compared physical arrays.

The first-forecast time-grid bug was corrected in its own commit (`5c6b569`). A separate PACE sequence tested `dt=0.1` year from 0.0 to 0.1 year: preparation `15489037`, MATLAB-free compiled run `15489054`, and bridge reference `15489068` all completed. Prepared versus bridge native input and direct versus bridge output were byte-identical; the bridge result recorded time 0.1 year, with no persistence fallback. Output SHA-256 was `ed13853f272195ccf749e4b1ec350604b4e48df7b8fc091f4ab8be24c8b0fee5`. This is a one-step correctness check, not a sweep of other time grids. The new bundle includes a hashed 3,347-by-2 physical coordinate asset in meters ordered by native vertex PId (SHA-256 `6f7e2024de977cb895f1cfca13086490c6cf6f254688735375aed1695f69cbf8`).

The worker reuses the pinned ISSM `FemModel`, transient pre-core, and transient step in one live MPI/PETSc context. It extracts and injects owner-local `VertexPIdEnum` vectors without the serial-pointer `ToMPISerial` path. It accepts only fixed-grid event times and, for changed analysis state, positive friction increments bounded to 25 native units per vertex and one ISSM rank. Geometry, pressure, constraints, inversion, and forcing/noise control equivalence are not yet ported.

Job `15488289` ran two persistent compiled workers through three forecasts/member and LETKF analyses at 0.6 and 0.8 year. At each event, a single synthetic Vx observation was set to member zero's forecast velocity at native vertex PId 2601; its variance was a stated physical m²/year² value derived from ensemble spread with a positive floor. Gaspari–Cohn radius was 20 km. Each analysis changed 100 friction rows; the largest allowed increment was 20 native units. The import immediately reproduced the analyzed coefficient exactly while leaving the other five fields unchanged. At 1.0 year, both members had finite fields, positive thickness and friction. MATLAB was unavailable on `PATH` throughout the compiled interval. Measured controller command was 6.32 s, simultaneous sampled RSS 315,662,336 bytes, and job cgroup kernel peak 358,400,000 bytes. This is an engineering coupling result, not an F0 speedup or a field-science score.

Two newly prepared three-step members (`15489321`, `15489322`) supplied the coordinate asset directly from each portable F1 bundle. The dependent MATLAB-free F2 job `15489323` completed both friction analyses and matched the final native exports from `15488289` exactly. This establishes that the engineering controller can use the bundle's PId-ordered physical mesh without reading the source bridge run directory; it does not broaden the supported analysis fields.

Native checkpoint probe `15488535` wrote a 9,486,445-byte full-model snapshot, deleted the first mutable solver directory, restored into a fresh worker, and matched both the immediate six-field export and final uninterrupted native trajectory exactly. Two-member job `15488536` checkpointed the post-analysis models in two 9,486,498-byte partitions and published a checksum manifest last. After new workers restored those partitions, the final 1.0-year exports were byte-identical to the uninterrupted `15488289` run. Job `15488621` then resumed the same committed analysis checkpoint in a **different allocation and on a different node** (`atl1-1-02-006-7-2`, versus producer node `atl1-1-02-006-2-1`), matched the analyzed state at restart, completed the second analysis, and again matched both final exports byte for byte. The controller refuses a missing manifest, missing/corrupt member partition, stale physical epoch, wrong worker build, or changed prepared inputs; five focused Mac failure-gate tests pass. A killed-worker/stage-out interruption and last-valid-checkpoint rollback have not yet been exercised end to end.

## Evidence index

| Evidence | PACE job or local test | Primary retained record |
| --- | --- | --- |
| Real PIG LETKF | `15480628`; restart `15481452` | `applications/icepack_model/examples/idealized_pig/pace_runs/letkf-short-15480628/validation.json`; `pace_runs/letkf-resume-15481452/validation.json` |
| Real PIG file-backed EnKF | `15488737`; restart `15489038` | `applications/icepack_model/examples/idealized_pig/pace_runs/store-short-15488737/validation.json`; `pace_runs/store-resume-15489038/validation.json` |
| Real PIG file-backed LETKF | `15490092`; optimized `15491068`; restart `15491071`; snapshot comparison | `applications/icepack_model/examples/idealized_pig/pace_runs/letkf-store-short-15490092/validation.json`, `storage-parity.json`, `data/performance.json`; `pace_runs/letkf-store-short-15491068/validation.json`, `optimized-parity.json`, `data/performance.json`; `pace_runs/letkf-store-resume-15491071/validation.json` |
| Preliminary ISSM LETKF analysis strong scaling | replay `15491067`; ranks 1/2/4/8: `15491307`/`15491427`/`15491431`/`15491435` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-preliminary.json`; see [strong-scaling protocol](letkf-strong-scaling.md) |
| Controlled ISSM LETKF analysis strong scaling | allocations `15492384`, `15492702`, `15492703`, `15492803`, `15492804` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-controlled-five.json`; see [strong-scaling results](letkf-strong-scaling.md) |
| Exclusive-node ISSM LETKF analysis strong scaling | allocations `15493105`, `15493404`, `15493405` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-exclusive.json` and `letkf-strong-summary-exclusive-allocation.txt`; see [primary scaling result](letkf-strong-scaling.md) |
| PIG LETKF analysis replay dataset | preparation `15492360` | `applications/icepack_model/examples/idealized_pig/pace_runs/letkf-strong-prepare-15492360/replay/manifest.json` and `replay.h5`; see [strong-scaling protocol](letkf-strong-scaling.md) |
| Real ISSM bridge | `15483934`; measured `15486475` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-short-15483934`; `pace_runs/letkf-short-15486475/f0-measurement.json` |
| Instrumented F0 with same-input state parity | `15489291` versus `15486475` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-short-15489291/validation.json`, `f0-parity.json`, `work/applications/issm_model/examples/ISMIP_Choi/output/performance.json`, and `f0-measurement.json` |
| F1 same-input direct parity | `15485259`, `15485705`, `15485748` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/bridge-reference-15485748/parity-report.json` |
| Non-0.2 first-step parity | `15489037`, `15489054`, `15489068` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/bridge-reference-15489068/parity-report.json` |
| F2 native, continuous | `15488289` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/friction-cycle-15488289/cycle/validation.json` and `process-measurement.json` |
| F2 portable coordinate bundle | `15489321`, `15489322`, `15489323` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/friction-cycle-15489323/cycle/validation.json` |
| F2 fresh and cross-node recovery | `15488535`, `15488536`, `15488621` | `applications/issm_model/examples/ISMIP_Choi/pace_runs/worker-restart-15488535/validation.json`; `pace_runs/friction-cycle-15488536/cycle/validation.json`; `pace_runs/friction-cycle-15488621/cycle/validation.json` |
| Native checkpoint refusal cases | Five Mac tests | `src/tests/test_issm_worker_checkpoint.py` |

Run directories are retained under the PACE continuation checkout; they are ignored by Git because they contain simulation products. Source code, presets, validators, and this record are committed on `continuation/letkf-r3`. Exact input hashes, source commits, commands, environment details, and raw logs are stored with each run. The published KYANJO transfer branch remains untouched.

## Failed probes and corrections

| Probe | Observation | Correction and interpretation |
| --- | --- | --- |
| PIG reference scheduling, `15479869` | Canceled after its first checkpoint; per-target scheduling was too slow. | Co-located sparse batching produced the completed `15480628` run. |
| Early ISSM bridge, `15482885` | Persistence fallback and nonpositive analyzed friction. | Added physical controls and accepted only `15483934` after deep validation. |
| Concurrent worker launch, `15488141` | Second Slurm step waited while the first held the step memory reservation. | Explicitly reserved 4 GB per worker step; `15488289` ran two workers concurrently. |
| First full-model restart, `15488465` | Snapshot restored its fields, then output attempted the discarded prior solver directory. | Rebound ISSM file-path parameters after `Restart`; `15488535` and two-member recoveries passed. |
| First PIG scaling replay preparation, `15491066` | The historical model imported `modelfunc` by its top-level name before its example directory was importable. | Preparation now puts the example directory on the import path. No dataset or timing from the failed job enters the paper. |
| Second PIG scaling replay preparation, `15492110` | Importing the historical model runner invoked its module-level CLI parser on the benchmark's `prepare` command. | Preparation reconstructs the identical checkpoint mesh and scalar function space through the PIG mesh utilities directly. No dataset or timing from the failed job enters the paper. |
| Third PIG scaling replay preparation, `15492252` | The initialization file is retained under the PIG example's input directory, not the generated output run. | Preparation resolves the same mesh inputs from the example directory as the real PIG runner. No dataset or timing from the failed job enters the paper. |

Failed runs are retained as engineering evidence and excluded from positive scientific claims.

## Pending paper experiments

- Extend the passed one-step `dt=0.1` time check to more event grids and multiple steps.
- Instrument MATLAB marshalling, compiled initialization/PDE, result collection, and filesystem metadata separately. The same-input, `dt=0.2` F0 phase rerun passed and reproduced all 120,492 checkpoint values exactly.
- Complete real native ISSM field/geometry/constraint and inversion policies, multi-rank ABI/transport checks, worker-failure rollback, and observation ingestion without MATLAB.
- Measure the file-backed LETKF observation-cache limit, total in-flight communication, native memory and filesystem metadata. Real-model runs, optimized exact state parity, restart, and snapshot numerical parity now pass. The source copy is temporary working state, distinct from committed checkpoints.
- Complete three independent LETKF analysis-only strong-scaling jobs per rank for both PIG and ISSM, with state-parity gates and placement records. The first ISSM one-job-per-rank sweep is preliminary; the PIG preparation correction awaits rerun.
- Run controlled F3 strong/weak scaling and scientific comparisons with aligned ensembles, observations, physics, allocations, seeds, and output policy. Include uncertainty across repeats and equal-ensemble/equal-compute-budget results.

No accuracy, continental memory, or speedup conclusion is available yet.
