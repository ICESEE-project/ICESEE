# Production validation

For the December 2026 Mode 3 glacier study, see [verification of a matched PIG triplet](pine-island-forecasts.md). Its numerical evidence applies to the specific synthetic case.

The following checks were recorded on 10 November 2026. For run details, see the [sample runs](sample-runs.md) and the [technical report](../../paper/production-report/README.md).

## Inspected and exercised

| Item | Recorded result | Practical meaning |
|---|---|---|
| Exact source baseline | **Inspected:** `features_debug` at `3748e416d3a8120cc860119bd7224c6f9ad41ff7` | `main` differs; installers and environment activation can import another checkout. Check the actual import path and SHA in every batch environment. |
| Student smoke procedure | **Executed:** serial 8-member, 50-cycle case; four analyses at 0.2, 0.4, 0.6, 0.8; complete `(3,8,51)` member history | See the [Lorenz tutorial](student-tutorial.md) for the input file, run command and output checks. |
| Local focused and MPI regression checks | **Tests:** 184 focused tests and 12 real-MPI tests passed, with no skips in those selections | Selected tests cover contracts, topology and recovery. |
| Existing Lorenz integration | **Exercised:** Modes 0/1/2, 30 members, 1,000 cycles with the repository comparator | A lightweight full-driver check. Its historical path says Lorenz96 but implements Lorenz-63 equations. |
| Terminal-observation Lorenz fixture | **Executed locally:** two-rank Modes 1/2/3, eight members, 50 forecasts and five analyses including column 50 | Finite `(3,8,51)` histories and consistent means; Modes 1/2 complete-member comparison passes `rtol=atol=1e-7`. Mode 3 has completion/integrity evidence; see [sample runs](sample-runs.md). |
| Coarse Icepack teaching fixture | **Executed locally:** Mode 0 on one Python rank and Modes 1–3 on two ranks; four members, ten forecasts and two analyses | Finite `(140,4,11)` packed state series and positive thickness; Modes 1/2 maximum absolute difference `2.007709554163739e-10`. Native snapshots/shards have a distinct output contract. This is neither multi-rank spatial validation nor a skill/scaling result; see [sample runs](sample-runs.md). |
| Compact basal-friction ISSM treatments | **Executed:** fixed, joint-EnKF and hybrid in Mode 1, one Python rank and one internal solver process | Finite `(20082,4,11)` histories, consistent means and two aligned analyses in every treatment. Hybrid made four inverse calls with exact coefficient handoff, all stopping on line-search `dxmin`; optimizer convergence/skill is not established. Choi remains a separate source-inspected case. See [sample runs](sample-runs.md). |
| Recorded five-year PIG calculation | **Retained evidence:** 32 members, 100 cycles, three analysis times; all three simulation steps exited zero | Parent/verification allocations timed out during later reads; remaining native output checks subsequently passed a bounded standalone scan. Record these statuses separately. |
| Recorded PIG restart | **Retained evidence:** short checkpoint replay crossed analysis events and agreed within the declared comparison tolerance | It does not establish all interruption, mesh repartitioning, cross-environment or other-adapter resume combinations. |
| Full/partial history procedures | **Documented and contract-tested in selected paths** | Preserve backing shards/manifests and use closed files. Full history cannot be recovered after rolling retention has removed it. |
| Updated Spack/container deployment instructions | **Repository inspection and procedure documentation** | No new full Spack build, container build or host/container MPI qualification was part of these checks. |

The manuscript and evidence registry provide exact run identifiers, tolerances, selected logs and hashes. Do not promote these statements into a new strong/weak-scaling result or three-mode member-wise scientific equivalence: the production timing record uses unequal resources, concurrent execution and different native initialization.

## Checks for a new production case

- Record the exact source revision, dependency versions, MPI topology, input paths and checksums. Verify the imports and an MPI-enabled h5py installation inside the batch environment.
- Test the target model on a small case. Define physical limits, observation units and timing, and diagnostics for innovations, ensemble spread, and parameter error.
- Inspect interim fields as well as final output. For example, the five-year native PIG validation recorded transient analyzed melt of approximately −0.3664 to 20.0441, and a final range of 0 to 20 in model units. Interpret those values against the forcing and bounds for that experiment.
- Budget disk space and inodes for raw checkpoints, HDF5 virtual dataset sources, copies and temporary exports. Test restart from an archived checkpoint.
- After a change in source or environment, rerun the relevant model and restart comparisons. Save the results with the configuration as described in [production operations](operations.md).
