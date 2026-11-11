# LETKF strong scaling on real Icepack and ISSM states

This is a separate paper deliverable from numerical accuracy. It measures the shared LETKF analysis on fixed, retained real-model states and observations. Forecast, MATLAB, mesh loading, checkpoint ingestion, result collection, and file writing are outside the timed interval. The [experiment plan](experiment-plan.md) defines the later end-to-end F3 campaign.

## Fixed work and rank sweep

| Case | Retained source | Fixed state | Observation rows | Spatial rank sweep |
| --- | --- | --- | ---: | --- |
| Icepack/PIG | Validated file-backed LETKF job `15490092` | 54,123 nodes × five fields × four members; committed step-1 state | 54,123 physical surface observations, cycle 1 | 1, 2, 4, 8 within each eight-task, one-node `cpu-small` allocation |
| ISSM | Validated bridge job `15489291` | 3,347 native vertices × six fields × two members; committed step-1 state | 10,041 physical Surface/Vx/Vy observations, cycle 1 | 1, 2, 4, 8 within each eight-task, one-node `cpu-small` allocation |

The checkpoint state is already analyzed at its recorded time; the replay is a **fixed analysis workload**, not a reconstruction of a historical forecast prior. It uses the same state/observation pair at every rank count. Preparation records the source commit, checkpoint and observation hashes, the prepared HDF5 hash, field order, physical coordinate units, variance convention, localization radius and batch sizes. PIG coordinates are rebuilt in the two-rank source mesh partition and checked against the checkpoint ownership intervals. ISSM coordinates come from its retained native mesh in PId order. Preparation is outside the timer.

Each rank owns a contiguous node interval in every state field and a disjoint observation shard. It holds all fixed ensemble member columns for its owned rows. The shared `apply_letkf_local` batched engine performs the same deterministic transform for both cases; the real-model forecast backends are not called. Results are gathered only after timing to verify that all rank counts produce the same analyzed state within a stated numerical tolerance. This parity gate does not substitute for withheld-observation accuracy or physical validation.

For each repeat, the timed value is the **slowest rank's** wall time for `apply_letkf_local`. Each independent eight-task allocation runs all four rank counts sequentially on the **same node**. Vary the rank order across three independent allocations to reduce order and cache effects, and record the CPU model and exact placement. Let `T(P)` be the median of job medians at `P` spatial ranks. Report speedup `S(P)=T(1)/T(P)` and parallel efficiency `E(P)=T(1)/(P T(P))`, plus rank-seconds `P T(P)`, per-rank peak RSS, and the full time distribution. Two within-job repetitions provide an initial stability check. A speedup below one or falling efficiency remains a measured result.

This test establishes **analysis-only** scaling for the current real-case sizes. End-to-end Icepack scaling must also include forecasts and checkpoints. End-to-end ISSM worker scaling across solver ranks remains gated by the current one-rank analyzed-state import and MPI ABI audit. Communication bytes/messages and simultaneous node memory need dedicated instrumentation before they enter a paper scaling table.

## Evidence ledger

The source run directories remain under each application's PACE `pace_runs`. The replay preparation and formal rank-sweep launchers are `scripts/benchmarks/letkf_case_strong_scaling.py`, `letkf_strong_prepare.sbatch`, and `letkf_strong_sweep.sbatch`; `letkf_strong_run.sbatch` is an exploratory one-rank launcher. `summarize_letkf_strong_scaling.py` checks replay and result hashes, fixed work, analyzed-state parity, complete independent allocations, CPU model and partition, and the speedup/efficiency equations.

### Preliminary ISSM sweep, 11 November 2026

Replay preparation job `15491067` passed from bridge source `15489291`. Its retained HDF5 SHA-256 is `5975cef8717f0b610a168593efbba9b27cb123c56ae1938c316390a4ae44d883`; the source checkpoint, observation, and configuration hashes are in its `replay/manifest.json`. One job per rank (`15491307`, `15491427`, `15491431`, `15491435`) completed, each timing two analysis repetitions. The independent summary is `applications/issm_model/examples/ISMIP_Choi/pace_runs/letkf-strong-summary-preliminary.json` on PACE. Slurm placed these jobs in **different partitions** (`cpu-large`, `cpu-medium`, `cpu-small`, `cpu-small`), so their timing ratios cannot estimate parallel efficiency.

| Spatial ranks | Median slowest-rank analysis (s) | Assigned partition |
| ---: | ---: | --- |
| 1 | 2.111 | `cpu-large` |
| 2 | 1.674 | `cpu-medium` |
| 4 | 1.169 | `cpu-small` |
| 8 | 1.122 | `cpu-small` |

All four analyzed states agree within `rtol=1e-10, atol=1e-8` across 40,164 member-field values. The maximum absolute difference from the one-rank result is `1.09e-11`; the largest RMS difference is `9.47e-13`. These are **exploratory** one-job-per-rank timings. Complete three independent same-node sweeps with the same benchmark revision and CPU model before reporting speedup or efficiency.

Icepack replay preparation job `15492360` completed from validated file-backed run `15490092`. It reconstructed the two-rank checkpoint mesh ownership, retained all 54,123 physical coordinate pairs, five state fields and four members, and prepared 54,123 accepted surface observation rows. The replay HDF5 SHA-256 is `f62f45fa5156185650ec9ace58aceba196ab0b107c56b125a47b539fb713fe93`; its source checkpoint, observation and configuration hashes are in `replay/manifest.json`. Firedrake printed an MPI communicator-attribute warning during process teardown after the replay was written; the Slurm job and replay validation exited successfully. Strong-scaling timing is pending.

Earlier Icepack preparation jobs `15491066`, `15492110` and `15492252` exposed historical import-path, module-level CLI parsing and input-directory assumptions, respectively. Preparation now imports the PIG mesh utilities directly and reconstructs the checkpoint mesh and scalar space with the example's retained inputs. Those failed probes generated no accepted dataset or timing.
