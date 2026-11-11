# LETKF strong scaling on real Icepack and ISSM states

This is a separate paper deliverable from numerical accuracy. It measures the shared LETKF analysis on fixed, retained real-model states and observations. Forecast, MATLAB, mesh loading, checkpoint ingestion, result collection, and file writing are outside the timed interval. The [experiment plan](experiment-plan.md) defines the later end-to-end F3 campaign.

## Fixed work and rank sweep

| Case | Retained source | Fixed state | Observation rows | Spatial rank sweep |
| --- | --- | --- | ---: | --- |
| Icepack/PIG | Validated file-backed LETKF job `15490092` | 54,123 nodes × five fields × four members; committed step-1 state | 54,123 physical surface observations, cycle 1 | 1, 2, 4, 8 on one `cpu-medium` node |
| ISSM | Validated bridge job `15489291` | 3,347 native vertices × six fields × two members; committed step-1 state | 10,041 physical Surface/Vx/Vy observations, cycle 1 | 1, 2, 4, 8 on one `cpu-medium` node |

The checkpoint state is already analyzed at its recorded time; the replay is a **fixed analysis workload**, not a reconstruction of a historical forecast prior. It uses the same state/observation pair at every rank count. Preparation records the source commit, checkpoint and observation hashes, the prepared HDF5 hash, field order, physical coordinate units, variance convention, localization radius and batch sizes. PIG coordinates are rebuilt in the two-rank source mesh partition and checked against the checkpoint ownership intervals. ISSM coordinates come from its retained native mesh in PId order. Preparation is outside the timer.

Each rank owns a contiguous node interval in every state field and a disjoint observation shard. It holds all fixed ensemble member columns for its owned rows. The shared `apply_letkf_local` batched engine performs the same deterministic transform for both cases; the real-model forecast backends are not called. Results are gathered only after timing to verify that all rank counts produce the same analyzed state within a stated numerical tolerance. This parity gate does not substitute for withheld-observation accuracy or physical validation.

For each repeat, the timed value is the **slowest rank's** wall time for `apply_letkf_local`. Let `T(P)` be the median of independent repeated runs at `P` spatial ranks. Report speedup `S(P)=T(1)/T(P)` and parallel efficiency `E(P)=T(1)/(P T(P))`, plus rank-seconds `P T(P)`, per-rank peak RSS, and the full time distribution. Use at least three independent jobs per rank for the paper figure; two within-job repetitions are an initial stability check. Record the exact Slurm placement and node class. A speedup below one or falling efficiency remains a measured result.

This test establishes **analysis-only** scaling for the current real-case sizes. End-to-end Icepack scaling must also include forecasts and checkpoints. End-to-end ISSM worker scaling across solver ranks remains gated by the current one-rank analyzed-state import and MPI ABI audit. Communication bytes/messages and simultaneous node memory need dedicated instrumentation before they enter a paper scaling table.

## Evidence ledger

The source run directories remain under each application's PACE `pace_runs`. The replay preparation and rank-sweep launchers are `scripts/benchmarks/letkf_case_strong_scaling.py`, `letkf_strong_prepare.sbatch`, and `letkf_strong_run.sbatch`. Add job IDs, dataset hashes, state-parity results, and efficiency values here only after the PACE jobs complete and their logs are retained.
