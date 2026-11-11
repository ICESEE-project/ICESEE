# LETKF revision 3 pause handoff — 11 November 2026

The user asked to pause active work within five minutes and resume when home. Do not submit new jobs while paused. Running PACE jobs were left in place so their completed rank results and retained files are preserved. This snapshot may be older than their eventual Slurm states.

## Workspaces and source state

- Mac checkout: `/Users/bkyanjo3/.codex/worktrees/letkf-r3-continuation/ICESEE 2`, branch `continuation/letkf-r3`. The checkout is clean after this handoff is committed.
- PACE host: `bkyanjo3@login-phoenix-rh9.pace.gatech.edu`; checkout `/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/letkf-r3-continuation`, branch `continuation/letkf-r3` at `1906c91bd1ef9c4f5f1373d954a7a7d44574b391` while jobs run.
- The Mac branch has later documentation, the paper figure script, and the committed ISSM scaling summary. A verified incremental bundle is stored at `/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/worker-probe-src/letkf-r3-paused-20261111.bundle`. **Fetch/fast-forward PACE only after all current jobs finish.** The bundle requires PACE commit `1906c91` and preserves the Mac branch head at pause.
- The original published KYANJO transfer branch `handoff/letkf-r3-20261111` remains untouched. No continuation branch has been pushed to GitHub.

## Completed evidence

- The living methods, numerical checks, F0/F1/F2 implementation record, real PIG/ISSM validation, storage parity, and restart evidence are in [the research record](letkf-r3-research-record.md) and [implementation tracker](../letkf-r3-implementation-tracker.md).
- PIG file-backed LETKF run `15490092` completed, with exact fresh-process restart `15491071`. Snapshot versus store checkpoints agree within `rtol=1e-10, atol=1e-8`. Optimized run `15491068` reproduced all three checkpoints exactly while reducing summed HDF5 store reads/writes from 907,620/902,904 to 21,720/17,004. These are single-run performance observations, not a speedup estimate.
- ISSM real-case replay preparation `15491067` and PIG replay preparation `15492360` completed. The PIG replay contains 54,123 physical mesh coordinates, five state fields, four members, and 54,123 surface observations; HDF5 SHA-256 `f62f45fa5156185650ec9ace58aceba196ab0b107c56b125a47b539fb713fe93`. The ISSM replay contains 3,347 native vertices, six fields, two members, and 10,041 observations; HDF5 SHA-256 `5975cef8717f0b610a168593efbba9b27cb123c56ae1938c316390a4ae44d883`.
- The primary ISSM **exclusive-node** analysis-only scaling series is complete: jobs `15493105`, `15493404`, `15493405`, each one dedicated 24-core Xeon Gold 6226 node, two repetitions at each of 1/2/4/8 active ranks. Median times: 1.957/1.530/1.221/1.057 s; eight-rank speedup 1.852, efficiency 0.232. All 12 analyzed outputs pass the numerical parity gate. The verified summary and Slurm allocation record are committed locally at [ISSM summary](evidence/issm-letkf-strong-scaling.json) and [allocation record](evidence/issm-letkf-strong-scaling-allocation.txt). Five earlier shared-node allocations are retained as a sensitivity series; a first cross-partition sweep is exploratory only.

## PACE work left running at pause

All six PIG sweeps use the same validated replay and benchmark source `1906c91`. Within each allocation, ranks run sequentially in the recorded order; every completed rank has `rank-P/result/report.json`, `analysis.h5`, raw logs, source commit, and `rank-P/exit-status`. A rank that has not produced an exit status is still unfinished, not a failed result.

| Series | Slurm job | Rank order | At the pause snapshot |
| --- | ---: | --- | --- |
| Shared node | `15492439` | 1 2 4 8 | Complete, all four rank statuses zero; per-job `summary.json` passes parity |
| Shared node | `15492721` | 8 4 2 1 | Running; ranks 8, 4, 2 complete |
| Shared node | `15492722` | 4 1 8 2 | Running; ranks 4, 1, 8 complete |
| Exclusive node | `15493445` | 8 4 2 1 | Running; rank 8 complete |
| Exclusive node | `15493827` | 1 2 4 8 | Running |
| Exclusive node | `15493828` | 4 1 8 2 | Running |

Their directories are `applications/icepack_model/examples/idealized_pig/pace_runs/letkf-strong-sweep-JOBID` under the PACE checkout. The three exclusive jobs request `--exclusive --constraint=gold6226 --time=01:00:00`; verify `AllocCPUS=24` and the node/CPU model from Slurm and each rank report. The first completed shared-node PIG allocation passed cross-rank parity over 1,082,460 member-field values; its 1/2/4/8-rank medians were 409.70/306.62/213.93/123.43 s. This is a partial scaling estimate. Matching-rank analyzed HDF5 hashes have been identical across separate allocations checked so far; cross-rank changes remain within `rtol=1e-10, atol=1e-8`.

## Resume sequence

1. Check `squeue -u bkyanjo3` and `sacct` for the six PIG job IDs. Wait for their exit statuses and inspect any failures. Do not use a partial rank sweep as a finished paper series.
2. Run `scripts/benchmarks/summarize_letkf_strong_scaling.py` on the three shared-node PIG sweep directories, then separately on the three exclusive-node directories, passing all four `rank-P` directories from each job and replay `pace_runs/letkf-strong-prepare-15492360/replay`. Require `paper_ready=true`, `all_within_tolerance=true`, one benchmark revision and CPU model. Retain the summaries and a `sacct` allocation record for the exclusive jobs. Use the exclusive summary as the primary PIG figure data; the shared summary is sensitivity evidence.
3. Copy the PIG primary summary and Slurm allocation record to `docs/paper/evidence` on Mac, verify SHA-256 against PACE, and update [the scaling paper record](letkf-strong-scaling.md), research record, and tracker with medians, ranges, speedup, efficiency, parity and limitations.
4. After all PACE jobs finish, fetch the paused bundle into the PACE checkout and fast-forward `continuation/letkf-r3`. `scripts/benchmarks/plot_letkf_strong_scaling.py` is in that bundle. Run it on PACE with the exclusive PIG and ISSM summary JSON files, save SVG/PDF/PNG/CSV, copy the artifacts to Mac `docs/paper/figures`, visually inspect the PNG, and commit them with a caption. PACE's Firedrake environment has Matplotlib 3.10.9; Mac's local test environment lacks Matplotlib.
5. Sync any final Mac commits back to PACE via a verified incremental Git bundle. Keep the published KYANJO handoff branch until the Mac import confirmation is recorded; keep these continuation run directories as retained evidence.

The strong-scaling result measures `apply_letkf_local` only on fixed real-case states/observations, separate from numerical/scientific accuracy and from end-to-end forecast scaling. Full multi-rank native ISSM solver scaling and F3 scientific comparisons remain open in the tracker.
