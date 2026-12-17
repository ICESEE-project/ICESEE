# LETKF strong scaling on real Icepack and ISSM states

This is a separate paper deliverable from numerical accuracy. It measures the shared LETKF analysis on fixed, retained real-model states and observations. Forecast, MATLAB, mesh loading, checkpoint ingestion, result collection, and file writing are outside the timed interval. The [experiment plan](experiment-plan.md) defines the later end-to-end F3 campaign.

## Fixed work and rank sweep

| Case | Retained source | Fixed state | Observation rows | Spatial rank sweep |
| --- | --- | --- | ---: | --- |
| Icepack/PIG | Validated file-backed LETKF job `15490092` | 54,123 nodes × five fields × four members; committed step-1 state | 54,123 physical surface observations, cycle 1 | 1, 2, 4, 8 within each dedicated Xeon Gold 6226 `cpu-small` node |
| ISSM | Validated bridge job `15489291` | 3,347 native vertices × six fields × two members; committed step-1 state | 10,041 physical Surface/Vx/Vy observations, cycle 1 | 1, 2, 4, 8 within each dedicated Xeon Gold 6226 `cpu-small` node |

The checkpoint state is already analyzed at its recorded time; the replay is a **fixed analysis workload**, not a reconstruction of a historical forecast prior. It uses the same state/observation pair at every rank count. Preparation records the source commit, checkpoint and observation hashes, the prepared HDF5 hash, field order, physical coordinate units, variance convention, localization radius and batch sizes. PIG coordinates are rebuilt in the two-rank source mesh partition and checked against the checkpoint ownership intervals. ISSM coordinates come from its retained native mesh in PId order. Preparation is outside the timer.

Each rank owns a contiguous node interval in every state field and a disjoint observation shard. It holds all fixed ensemble member columns for its owned rows. The shared `apply_letkf_local` batched engine performs the same deterministic transform for both cases; the real-model forecast backends are not called. Results are gathered only after timing to verify that all rank counts produce the same analyzed state within a stated numerical tolerance. This parity gate does not substitute for withheld-observation accuracy or physical validation.

For each repeat, the timed value is the **slowest rank's** wall time for `apply_letkf_local`. Each independent eight-task allocation runs all four rank counts sequentially on the **same node**. The primary paper series requests `--exclusive --constraint=gold6226`, reserving all 24 cores of that node while activating only `P` bound cores for a measurement. Vary the rank order across three independent allocations to reduce order and cache effects, and retain Slurm allocation records confirming exclusivity. Let `T(P)` be the median of job medians at `P` spatial ranks. Report speedup `S(P)=T(1)/T(P)` and parallel efficiency `E(P)=T(1)/(P T(P))`, plus active rank-seconds `P T(P)`, per-rank peak RSS, and the full time distribution. Two within-job repetitions provide an initial stability check. Earlier shared-node sweeps remain a sensitivity comparison. A speedup below one or falling efficiency remains a measured result.

This test establishes **analysis-only** scaling for the current real-case sizes. End-to-end Icepack scaling must also include forecasts and checkpoints. End-to-end ISSM worker scaling across solver ranks remains gated by the current one-rank analyzed-state import and MPI ABI audit. Communication bytes/messages and simultaneous node memory need dedicated instrumentation before they enter a paper scaling table.

## Evidence ledger

The source run directories remain under each application's PACE `pace_runs`. The replay preparation and formal rank-sweep launchers are `scripts/benchmarks/letkf_case_strong_scaling.py`, `letkf_strong_prepare.sbatch`, and `letkf_strong_sweep.sbatch`; `letkf_strong_run.sbatch` is an exploratory one-rank launcher. `summarize_letkf_strong_scaling.py` checks replay and result hashes, fixed work, analyzed-state parity, complete independent allocations, CPU model and partition, and the speedup/efficiency equations.

The reproducible [scaling figure](figures/letkf-analysis-strong-scaling.pdf) and [source table](figures/letkf-analysis-strong-scaling.csv) use the dedicated-node summaries. **Caption:** LETKF analysis time and parallel efficiency for fixed Icepack/PIG and ISSM state/observation replays on dedicated Xeon Gold 6226 nodes. Points are medians of three independent allocation medians, each based on two repetitions; bars show the range of allocation medians. Dashed lines show ideal scaling and 100% efficiency. The measurement excludes model forecasts, setup, and output; every rank-count output passes the stated numerical parity gate.

### Preliminary ISSM sweep, 11 November 2026

Replay preparation job `15491067` passed from bridge source `15489291`. Its retained HDF5 SHA-256 is `5975cef8717f0b610a168593efbba9b27cb123c56ae1938c316390a4ae44d883`; the source checkpoint, observation, and configuration hashes are in its `replay/manifest.json`. One job per rank (`15491307`, `15491427`, `15491431`, `15491435`) completed, each timing two analysis repetitions. The independent summary is `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-preliminary.json` on PACE. Slurm placed these jobs in **different partitions** (`cpu-large`, `cpu-medium`, `cpu-small`, `cpu-small`), so their timing ratios cannot estimate parallel efficiency.

| Spatial ranks | Median slowest-rank analysis (s) | Assigned partition |
| ---: | ---: | --- |
| 1 | 2.111 | `cpu-large` |
| 2 | 1.674 | `cpu-medium` |
| 4 | 1.169 | `cpu-small` |
| 8 | 1.122 | `cpu-small` |

All four analyzed states agree within `rtol=1e-10, atol=1e-8` across 40,164 member-field values. The maximum absolute difference from the one-rank result is `1.09e-11`; the largest RMS difference is `9.47e-13`. These are **exploratory** one-job-per-rank timings. Complete three independent same-node sweeps with the same benchmark revision and CPU model before reporting speedup or efficiency.

### Shared-node ISSM sensitivity sweeps, 11 November 2026

Five complete allocations (`15492384`, `15492702`, `15492703`, `15492803`, `15492804`) used varied rank orders. The first three satisfied the planned minimum; two more were run because the four-rank job medians had a wide range. Every rank count within an allocation ran on its one `cpu-small` node; all five nodes report Intel Xeon Gold 6226 CPUs. The benchmark source was `1906c91`, the prepared replay HDF5 hash was `5975cef8717f0b610a168593efbba9b27cb123c56ae1938c316390a4ae44d883`, and each rank count has two timed repetitions per allocation. `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-controlled-five.json` retains every repetition, job median, placement, hash and analyzed-state difference. It passes the scripted paper-readiness checks for this **analysis-only** experiment. The allocations reserved bound cores but not entire nodes, so concurrent jobs could affect timing; an exclusive-node sensitivity run was submitted separately.

| Spatial ranks | Median analysis (s) | Job-median range (s) | Speedup | Efficiency |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2.004 | 1.946–2.038 | 1.000 | 1.000 |
| 2 | 1.462 | 1.390–1.524 | 1.371 | 0.685 |
| 4 | 1.177 | 1.122–1.453 | 1.702 | 0.425 |
| 8 | 1.066 | 0.985–1.111 | 1.880 | 0.235 |

All 20 analyzed outputs pass `rtol=1e-10, atol=1e-8` against the one-rank reference over 40,164 member-field values per output. Across the sweep, maximum absolute difference is `1.09e-11` and maximum RMS difference is `9.47e-13`. The eight-rank case is faster but has 23.5% efficiency on this small state; the four-rank job medians still vary substantially. This shared-node series supports a measured analysis-only speedup and provides a sensitivity comparison for the exclusive-node primary series. A communication and work breakdown is needed before attributing the efficiency loss.

### Exclusive-node ISSM paper series, 11 November 2026

Allocations `15493105`, `15493404`, and `15493405` each reserved one entire 24-core Xeon Gold 6226 node in `cpu-small`, confirmed by `AllocCPUS=24` in the [allocation record](evidence/issm-letkf-strong-scaling-allocation.txt). Within each allocation, the benchmark activated 1, 2, 4, and 8 bound spatial ranks in varied order. Source revision `1906c91`, replay hash, observations, ensemble, batch sizes and timed scope match the shared-node series. The 12 outputs pass the state-parity gate. The [committed summary](evidence/issm-letkf-strong-scaling.json) and its PACE source at `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-exclusive.json` retain the primary data.

| Spatial ranks | Median analysis (s) | Job-median range (s) | Speedup | Efficiency |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.957 | 1.944–1.961 | 1.000 | 1.000 |
| 2 | 1.530 | 1.529–1.535 | 1.279 | 0.640 |
| 4 | 1.221 | 1.221–1.228 | 1.604 | 0.401 |
| 8 | 1.057 | 1.056–1.072 | 1.852 | 0.232 |

Maximum absolute analyzed-state difference from the one-rank reference is `1.09e-11` and maximum RMS difference is `9.47e-13` across 40,164 values per output. Dedicated nodes make the timing ranges much tighter than the shared-node series without changing the conclusion: this small ISSM analysis speeds up, while eight-rank efficiency is low. Forecast and native worker scaling are outside this measurement.

### Exclusive-node Icepack/PIG paper series, 11 November 2026

Replay preparation job `15492360` completed from validated file-backed run `15490092`. It reconstructed the two-rank checkpoint mesh ownership, retained all 54,123 physical coordinate pairs, five state fields and four members, and prepared 54,123 accepted surface observation rows. The replay HDF5 SHA-256 is `f62f45fa5156185650ec9ace58aceba196ab0b107c56b125a47b539fb713fe93`; its source checkpoint, observation and configuration hashes are in `replay/manifest.json`. Firedrake printed an MPI communicator-attribute warning during process teardown after the replay was written; the Slurm job and replay validation exited successfully.

Allocations `15493445`, `15493827` and `15493828` each reserved an entire 24-core Xeon Gold 6226 node in `cpu-small`, confirmed in the [Slurm allocation record](evidence/pig-letkf-strong-scaling-allocation.txt). Each completed two repetitions at 1, 2, 4 and 8 bound spatial ranks in varied order. Benchmark source was `1906c91`. The [validated summary](evidence/pig-letkf-strong-scaling.json) contains the retained job times, replay and result hashes, placements and parity checks; its SHA-256 was verified against a fresh summary generated on PACE.

| Spatial ranks | Median analysis (s) | Job-median range (s) | Speedup | Efficiency |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 404.932 | 404.638–405.900 | 1.000 | 1.000 |
| 2 | 329.233 | 302.268–329.768 | 1.230 | 0.615 |
| 4 | 216.299 | 211.412–216.375 | 1.872 | 0.468 |
| 8 | 122.175 | 121.730–122.315 | 3.314 | 0.414 |

All 12 analyzed outputs pass `rtol=1e-10, atol=1e-8` against the one-rank reference across 1,082,460 member-field values per output. Maximum absolute difference is `1.49e-8` and maximum RMS difference is `5.79e-10`. Each rank count produced an identical output-file hash across its three allocations. Eight-rank analysis speedup was 3.31 with 41.4% efficiency on this fixed case. The two-rank job medians vary by approximately 27.5 seconds; these three runs do not identify the cause. This measurement excludes Icepack forecasts and checkpoint I/O, and the analyzed checkpoint/observation replay is a fixed benchmark workload rather than a reconstruction of a historical forecast prior.

Earlier Icepack preparation jobs `15491066`, `15492110` and `15492252` exposed historical import-path, module-level CLI parsing and input-directory assumptions, respectively. Preparation now imports the PIG mesh utilities directly and reconstructs the checkpoint mesh and scalar space with the example's retained inputs. Those failed probes generated no accepted dataset or timing.
