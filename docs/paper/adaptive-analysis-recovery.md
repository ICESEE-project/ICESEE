# Adaptive analysis recovery: research and validation record

Updated 18 December 2026. This record distinguishes numerical feasibility,
assimilation accuracy and forecast-model error. The methods below are under
development; they are not evidence that every physical model can be made safe by
one fallback.

## Why the original PIG comparison stopped

The 48-member LETKF with 50 km Gaspari–Cohn outer cutoff failed at the year-37
analysis: a single glacier-wide thickness safeguard limited the admissible
increment to 0.0316633, below its configured 0.05 minimum. The rejected update
was not committed. At year 17 a factor of 0.13338 attenuated every member and
field; the proposed analysis had thickness RMSE 5.51 m against synthetic truth
versus 6.32 m in the forecast, while the final balanced RMSE was 6.17 m. Only
164 of 2,597,904 proposed member-node thickness entries were below 30 m; the
number below the stricter pre-projection threshold was not recorded.

Changing the radius alone did not solve the problem: a 20 km replay accepted
the full year-17 increment, but at year 23 required a factor of 0.037993 and
was rejected. A 50 km replay exactly matched the full run at all four recorded
analysis stages for all five fields at years 15, 17, 19, 21, 23 and 25.
Both used the same pre-first-analysis checkpoint and copied truth, without
regenerating truth or modifying the original jobs.

The full EnKF completed all 82 years, with finite balanced analysis states and
the 30 m thickness floor respected at the 26 recorded analyses. Its uniformly
node-weighted ensemble-mean thickness/surface RMSE against synthetic truth was
24.43/3.36 m at year 65 and 73.69/15.24 m at year 82. Observations ended at
year 65; the last 17 years are a synthetic free forecast. At year 65, RMS
ensemble standard deviations were 1.22 m for thickness and 0.45 m for surface,
suggesting possible underdispersion. Completion and these checks do not prove
that the estimated trajectory is scientifically accurate.

The synthetic truth's maximum melt ramps from 20 to 100 over the experiment,
whereas the `estimated_field` forecast persists the estimated melt field on
floating ice. Melt process noise is applied only at observation events and
therefore ceases after year 65 in this configuration. On all nodes at year 82,
the mean truth/estimated melt was 11.55/4.57 in model units; truth-defined melt
regions show an increasingly negative estimated-minus-truth bias. This is a
plausible structural contributor to thick-ice bias, not proof of causality.
Any use of the synthetic truth's known ramp must be labeled an oracle, not a
realistic forecasting prior.

## Methods and limits

Physical bounds can be incorporated during an ensemble-filter update rather
than relying on unconstrained updates. Quadratic-programming formulations can
impose positivity and mass constraints, although their cost and feasibility for
large localized systems must be evaluated. Simply clipping a field can violate
other physical constraints or change mass. See [Janjić et al., conservation
and positivity in ensemble Kalman filters](https://journals.ametsoc.org/view/journals/mwre/142/2/mwr-d-13-00056.1.xml).

The [NCAR DART complex-model guide](https://docs.dart.ucar.edu/en/latest/guide/assimilation-complex-model.html)
discusses observation quality, localization and ensemble inflation, while its
[inflation guide](https://docs.dart.ucar.edu/en/v11.24.0/guide/inflation.html)
distinguishes limited ensemble spread from model error and bias. Inflation or
a constrained update cannot by itself repair a missing forecast-forcing trend.

An opt-in experimental PIG fallback may retain the existing uniform update when
safe, then use explicitly limited node-local increments if a uniform factor is
too small. This is **not** the same operation as reducing the physical forecast
time step or a constrained Kalman posterior: node-local scaling can change
mass, covariance, smoothness and statistical calibration. It requires verified
co-location, explicit limits on local step size and affected nodes, preserved
physical projection limits, complete diagnostics, and refusal if its own safety
criteria fail. Unmodified `bounded_uniform` remains available as the control.

For an explicitly attested idealized-PIG nodal layout, the experimental
`bounded_adaptive` policy requires all three numerical limits below. These are
**experiment choices**, not generally calibrated defaults:

```yaml
pig_analysis_increment_policy: bounded_adaptive
pig_local_collocation_verified: true
pig_local_fallback_threshold: 0.5
pig_local_min_analysis_step: 0.001
pig_max_local_limited_fraction: 0.01
```

When the admissible uniform factor is at least the trigger, the existing
uniform policy applies. Below it, a node-shared factor is computed across all
ensemble members and applied to all co-located fields at that node. Explicit
limits bound how small a local factor may be and what fraction of nodes may be
limited; exceeding either refuses the update. A collective postcondition
checks finite state values and the same thickness projection bound. The PIG
adapter layout ID, explicit collocation attestation, block ownership checks,
and collective configuration agreement are mandatory. The experiment identity
includes every adaptive setting so incompatible checkpoints cannot silently
resume. These checks do not establish co-location for other adapters or
conservation or statistical quality for the PIG experiment.

## Experiments and required evidence

PACE job `17296259` completed the 20 km adaptive replay to year 25.05.
Validator `17296425` confirmed matching fields and stages through year 21
and matching forecast, raw and controlled fields at the rejected year 23
event. Local limiting affected one of 54,123 nodes there. This establishes
continuation through that failure. The [melt experiment](pig-melt-forecast-20261220.md)
addresses the separate question of forecast accuracy.

- A 48-member no-assimilation control, PACE job `17296035`, was submitted from
  the EnKF's verified year-14.95 checkpoint before the first analysis. It uses
  the same source, truth, observations, seeds, physical model and observation-
  scheduled process noise with analysis disabled. Its first checkpoint at year
  15 passed deep validation and the 48-member field digests for h, u, v, s and
  melt exactly matched the original EnKF's year-15 forecast diagnostics. Later
  results remain a single-seed synthetic experiment.
- Test the adaptive policy first on synthetic unit and MPI cases, then on
  isolated real PIG forks using the same 48-member forecast, truth, observation
  schedule and physical limits. A 20 km fork through year 23 is a meaningful
  regression because the uniform safeguard rejected it there. Record affected
  locations/members, local factors, mass/area-weighted diagnostics, bounds,
  forecast and analysis errors, spread, solver failures, wall time and memory.
- Keep failed and successful outputs and parent hashes. Verify restart in a
  fresh process, checkpoint identity, reproducibility and the unchanged default
  behavior before attempting a full 82-year adaptive case. Compare against both
  the original EnKF and LETKF, and the no-assimilation control when available.
- For the persistent melt problem, evaluate physically justified forcing-prior
  or augmented-state alternatives and uncertainty assumptions as separate,
  controlled experiments. Do not claim improvement from the local safeguard
  alone, or assume that reducing error at one analysis establishes forecast
  skill or generality to ISSM.
