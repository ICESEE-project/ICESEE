# Pine Island Glacier: 82-year mode 3 LETKF run

Prepared 17 December 2026. The user requested verification of mode 3 followed by a complete 82-year Icepack/Pine Island Glacier experiment. This file records the preflight state; **no 82-year job has been submitted**.

## Existing evidence and access

- Post-merge ISSM LETKF bridge job `17257176` passed its deep reader. Post-merge four-rank PIG LETKF job `17257175` was running at its last successful check and its final status is unknown. The earlier PIG short simulation and restart passed before the main-branch merge; they do not establish post-merge equivalence.
- PACE host `login-phoenix-rh9.pace.gatech.edu` resolves to an address, but repeated SSH connection attempts timed out from the current network on 17 December. The checkout remains at `6754afb`; subsequent local documentation and test commits are in the verified incremental bundle `/private/tmp/letkf-merge-followup.bundle` and must be synced only after active jobs finish.
- Main's current PIG `params.yaml` is a five-year EnKF case with observations at years 2–4. It is not a full-duration LETKF preset. The example `observation_design.yaml` explicitly labels its node IDs illustrative.
- The [PIG validation guide](../pig-stochastic-enkf-validation.md) describes a frozen 82-year stochastic-EnKF base, retained truth and observations, and a pre-analysis checkpoint near year 15, but uses placeholders instead of concrete PACE paths. Discover and validate those records before selecting the matching reference.

## Required preflight

1. Restore SSH connectivity, inspect Slurm job `17257175`, and require a passing `validation.json`; run the post-merge fresh-process restart comparison before the full case. Preserve all existing runs.
2. Locate the intended frozen 82-year configuration and reference data on PACE. Record source paths, scientific horizon, `dt`, mesh and input hashes, forcing policy, observation times/coverage/error units, ensemble size, seed and output policy. Verify truth and observation file compatibility rather than treating the toy observation design as data.
3. Create a new isolated LETKF configuration, inheriting the intended physical experiment. At `dt=0.05` years, 82 years entails 1,640 forecast steps. Explicitly select mode 3, LETKF, a physical localization radius and diagonal observation variances; remove the incompatible stochastic-EnKF error policy. Record all choices and differences from the original EnKF reference.
4. Set a reviewed rolling checkpoint and continuation policy with isolated run/output paths. Retaining full ensemble history requires an explicit resource estimate. For 54,123 nodes, five fields and 1,641 time columns, one float64 truth history alone is about 3.55 GB before solver, observation, temporary and HDF5 overhead; this is an estimate, not a measured peak. Mode 3 still replicates some reference/observation data.
5. Test an analysis and a fresh-process restart using the intended settings before the full job. Main's `pig_thickness_analysis: auto` selects its global policy for LETKF; the stochastic-EnKF collocated thickness algorithm, ensemble-wide increment controls and optional analysis-stage diagnostics are not currently available to LETKF. Treat this as a documented scientific difference and refuse unsupported policies.
6. Plan PACE partition, memory and segments from the tested run and scheduler limits. Submit the full experiment only when the physical configuration, observation artifacts, restart and resource checks pass. Record job IDs, environment and inputs, monitor the run and preserve the last committed checkpoint.

Short successful runs and the fixed-state analysis scaling figure do not establish full 82-year physical or scientific validity. Evaluate the completed trajectory, physical constraints, spread and held-out observations separately for the paper.
