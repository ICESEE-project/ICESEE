# Evidence source map

The summary is pinned to `3748e416d3a8120cc860119bd7224c6f9ad41ff7`. Code links identify the implementation and test contracts; they do not substitute for the retained raw numerical records. The companion evidence bundle holds the cited record hashes. Full PACE data still require a persistent archive before journal submission.

| Claim | Scope | Source and test links |
| --- | --- | --- |
| C01 | Published features_debug source contains the timing repair and CI parity follow-up | [timestep_contract.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/utils/timestep_contract.py); [run_lorenz96_ci.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/scripts/ci/run_lorenz96_ci.py) |
| C02 | All five-year PIG simulation steps exited zero | [validate_production_modes.sbatch](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/pace/validate_production_modes.sbatch) |
| C03 | Corrected five-year analyses use the saved state at years 2, 3 and 4 | [timestep_contract.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/utils/timestep_contract.py) |
| C04 | Each full-case ensemble history contains an initial state and 100 cycles | [distributed_history_export.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/parallelization/distributed_history_export.py) |
| C05 | Mode1 and Mode2 final members agree to the recorded norms | [verify_timing_outputs.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/tools/verify_timing_outputs.py) |
| C06 | Native full output passed a bounded closed-output scan | [verify_timing_outputs.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/tools/verify_timing_outputs.py) |
| C07 | Native initial physical fields preserve the intended unperturbed prior | [_icepack_native.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/_icepack_native.py) |
| C08 | Native completed fields are finite with recorded extrema | [verify_timing_outputs.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/tools/verify_timing_outputs.py) |
| C09 | Native restart crosses two analyses in the one-year case | [mode3_checkpointing.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/parallelization/mode3_checkpointing.py); [test_mode3_checkpoint_recovery.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_mode3_checkpoint_recovery.py) |
| C10 | First/interior/final observation times align in the short PIG case | [timestep_contract.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/utils/timestep_contract.py); [test_timestep_contract.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_timestep_contract.py) |
| C11 | Native member groups are node-local with unique member assignment | [distributed_topology.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/parallelization/distributed_topology.py) |
| C12 | Operational simulation durations are recorded | [validate_production_modes.sbatch](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/icepack_model/examples/idealized_pig/pace/validate_production_modes.sbatch) |
| C13 | Published source passed the recorded GitHub CI | [ci.yml](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/.github/workflows/ci.yml); [recorded CI run](https://github.com/ICESEE-project/ICESEE/actions/runs/42890166512) |
| C14 | Published runtime ASTs match the scientific candidate used in PACE | [distributed_analysis.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/parallelization/distributed_analysis.py) |
| C15 | Both verifier allocation timeouts remain part of the record | Retained scheduler accounting records; see summary hashes |
| C16 | Whole-history Lorenz comparator policy was revised after the first CI failed | [run_lorenz96_ci.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/scripts/ci/run_lorenz96_ci.py); [test_lorenz_ci_parity.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_lorenz_ci_parity.py) |
| L01 | 184 focused current-source contract tests passed without skips | [test_timestep_contract.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_timestep_contract.py); [test_distributed_analysis.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_distributed_analysis.py); [test_distributed_checkpoint.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_distributed_checkpoint.py) |
| L02 | 12 real local MPI tests passed without skips | [test_mode3_checkpoint_recovery_mpi.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_mode3_checkpoint_recovery_mpi.py); [test_distributed_history_export_mpi.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_distributed_history_export_mpi.py); [test_resource_plan_mpi_topology.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_resource_plan_mpi_topology.py); [test_mpi_failure_handling.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/src/tests/test_mpi_failure_handling.py) |
| L03 | Existing three-variable Lorenz CI integration passed in modes0/1/2 | [run_lorenz96_ci.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/scripts/ci/run_lorenz96_ci.py); [_lorenz96_model.py](https://github.com/ICESEE-project/ICESEE/blob/3748e416d3a8120cc860119bd7224c6f9ad41ff7/applications/lorenz_model/examples/lorenz96/_lorenz96_model.py) |

## December 2026 forecast study

The original numerical evidence above retains its November source identity.
The following studies use separate ICESEE commits and preserve their
own verification windows and controls.

| Evidence | Question | Record |
|---|---|---|
| P01 | Does assimilation help after surveys end? | [Matched displaced backgrounds](../../docs/paper/pig-background-skill.md) |
| P02 | What changes when the first melt update is delayed? | [Reruns, controls and incoming survey scores](../../docs/paper/pig-first-melt.md) |
| P03 | Are the forecasts calibrated over melting ice? | [Member trends, controls and distribution mixtures](../../docs/paper/pig-matched-reforecast.md) |
