# Forecast verification for Pine Island Glacier

A small error just after an elevation survey tells us how closely the
analysis fits the reference. To find out whether the analysis helps
predict the glacier, save the forecast **before** the next survey.
Compare it with the same ensemble advanced without updates. Then stop
assimilating and examine error as a function of forecast lead time.

This chapter covers the December 2026 Icepack experiments in resident
Mode 3. The original 82-year cases use revisions `124ddcc` and `f1a8b98`
with a documented recovery at `8a0bf7f`. The melt experiments use `073133c`,
`bad4e44` and `47b6098`. The bounded geometry runs use `b6b8810` and
`ce8ac79` and retain five verified launches at `2a5fb8c` for comparison.
The annual survey runs use `5f523cb` with offline scoring at `6308d49`.
These identifiers refer to ICESEE commits.

## Inspect the comparison on a laptop

Start at the repository root in a Python environment with NumPy, Matplotlib,
h5py, PyYAML and Jupyter. Keep local changes in a separate checkout when
rebuilding evidence. Plot scripts write to `docs/paper/figures` and
refresh the corresponding summary tables.

```sh
git rev-parse HEAD
python scripts/benchmarks/archive_pig_first.py
python scripts/benchmarks/archive_pig_paired.py --from-annual
python scripts/benchmarks/archive_pig_pool.py
python scripts/benchmarks/archive_pig_paired.py --surface-band --from-annual
python scripts/benchmarks/archive_pig_bounded.py
python scripts/benchmarks/archive_pig_long.py
python scripts/benchmarks/archive_pig_consistency.py
python scripts/benchmarks/plot_pig_background.py
python scripts/benchmarks/plot_pig_followups.py
jupyter lab applications/icepack_model/examples/idealized_pig/read_results.ipynb
```

Leave `ICESEE_DATA_PATH` unset to use the archived scores. Restart the
kernel and run all cells. The comparison works without Firedrake, MPI or
the large glacier histories. The optional single-run reader expects an
exported history with the layout described in the
[example guide](../../applications/icepack_model/examples/idealized_pig/README.md).
A directory of annual restart shards alone cannot populate that reader.
The [score table](../paper/evidence/pig-background-skill.csv) retains
individual sampling seeds for checking what pooling conceals.

## Identify the three experiments

All runs use the same 48 members within a paired start. Each model solve
uses one spatial MPI rank. The original jobs use 16 ranks, each advancing
three members. Keep the same physical model, initial draws, observation
errors, process noise and time grid when comparing filters.

| Experiment | What happens when an elevation survey arrives |
|---|---|
| Open loop | No observation updates. The prior melt drift stays zero. |
| EnKF | A stochastic ensemble Kalman filter uses the specified errors and perturbed observations. Thickness uses the elevation measured at the same node. |
| LETKF | A local ensemble transform Kalman filter updates an ensemble in each neighborhood. The Gaspari–Cohn taper reaches zero at 20 km. |

The EnKF uses `enkf_gain_formulation: prescribed_r` and
`enkf_observation_error_mode: stochastic_R`. For LETKF, omit those
EnKF-only keys. Select `filter_type: LETKF`, diagonal observation errors,
`localization_flag: true`, `localization_radius: 20000`,
`letkf_taper: gaspari_cohn` and `pig_thickness_analysis: global`.
Here `global` turns off the separate collocated EnKF correction.
The LETKF transform still uses local observations. Selecting execution
Mode 3 alone does not select either analysis algorithm.

Both filters use inflation 1.15 and retain a 0.60 contribution from prior
perturbations in the relaxation of thickness and melt. Each estimates a
bounded trend from up to six analyzed melt amplitudes. The comparison
with the open loop therefore measures the combined value of state
correction and learned forcing. The filters also differ in spatial
treatment, so a difference in score cannot be attributed solely to the
stochastic or deterministic transform.

## Prepare an ensemble without access to truth

Start from a defensible background thickness and bed. Supply independent
uncertainty estimates when available. In this synthetic test a shared
smooth displacement moves the ensemble center. Independent smooth draws
produce member spread. The local perturbation scales taper near the
30 m thickness floor. Recompute surface, floating mask and friction,
then solve for velocity. Check the resulting speeds even if every solve
converges. The 100 m experiment produces extreme initial velocities and
is useful as a stress test.

The following fragment belongs in the `enkf-parameters` section of an
external-observation Mode 3 configuration. It illustrates the geometry
options only. The [preparation script](../../applications/icepack_model/examples/idealized_pig/pace/prepare_pig_background.py)
sets the paired cases from a complete base configuration.

```yaml
Nens: 48
model_nprocs: 1
pig_allow_shared_geometry_prior: false
initial_perturbation_vars: []
pig_sample_background: true
pig_background_thickness_sd_m: 10.0
pig_initial_thickness_sd_m: 10.0
pig_initial_correlation_length_m: 20000.0
pig_analysis_state_policy: diagnostic_balance
basal_melt_forecast: estimated_depth_law
basal_melt_spatial_policy: fixed_initial_depth
basal_melt_amplitude_trend: 0.0
basal_melt_trend_window: 6
basal_melt_trend_limit: 3.0
analysis_stage_diagnostics: true
pig_save_forecast_means: true
checkpoint_every: 20
checkpoint_keep_last: 0
```

For the initial geometry, change only `pig_background_thickness_sd_m` to 100 for the stress
experiment. Varying `pig_initial_thickness_sd_m` would change ensemble
spread as well. The estimates use a fixed initial draft profile with a
linear ramp from 450 to 500 m depth and a moving area of floating ice.
This problem can test the recovery of amplitude and location under the
assumed profile. A different ocean forcing or spatially varying basal
melt requires a separate experiment.

## Check observations before submission

Use a read-only `observation_data_file` outside the output directory.
Disable `generate_true_state`, `generate_nurged_state` and
`generate_synthetic_obs`. Omit `reference_data_path`. The model
uses measured values, their errors and the forecast ensemble. Keep
the synthetic reference separately for offline scoring.

1. Match the coordinate system, units, canonical node order and coordinate
   digest to the Icepack mesh. The operator reads collocated state rows.
   Process off-grid observations and document any interpolation first.
2. Check the packed fields in order. This case uses thickness, two
   velocity components, elevation and basal melt, each with 54,123 nodes.
   Only elevation is observed. The file contains `hu_obs[state,event]`
   and `R[event,state]`. Store **standard deviations** in `R`.
   Use the declared missing-data convention. Zero elevation is a value.
3. Match `obs_t`, `obs_index`, calendar and origin to the model grid.
   There are 1,640 steps of 0.05 years and 26 surveys every two years
   from year 15 through year 65. The first survey is state column 300,
   after step 299. Verify the [full observation contract](../paper/observation-only-readiness.md)
   and [coverage rules](observation-coverage.md) for new data.
4. Keep a clean, identified source tree. Record the resolved configuration,
   mesh and input hashes, seeds, scheduler IDs and rank counts. Create
   separate outputs for each case. A fresh start can clear its data path.

## Reproduce a matched triplet on PACE

This procedure requires access to the frozen experiment inputs. The public
repository supplies summaries, code and plots. The large input files and
distributed checkpoints are separate research data. For a new glacier or
survey, use the [Icepack setup](coupling-icepack.md) and prepare a new
input record. The study launcher rejects a different input digest.

Set `ICESEE_SPACK_ROOT` to the installed environment, `FROZEN` to the
absolute path of the verified input directory and `RUNS` to a writable
directory outside both source and inputs. Set `ACCOUNT` and `PARTITION`
for your allocation. Confirm the example has its required `data`
directory. Check available storage and the [operations checklist](operations.md)
before starting a long job. From a clean source checkout, run the following
commands in Bash for one paired start.

```bash
set -eu
src=$(git rev-parse --show-toplevel)
pace="$src/applications/icepack_model/examples/idealized_pig/pace"
case_dir="${RUNS:?}/pig-10m-137"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:?}"
python "$pace/prepare_pig_background.py" --source "$src" \
  --case "$case_dir" --frozen "${FROZEN:?}" --seed 137 \
  --background-sd 10 --ranks 16
for arm in open enkf letkf
do
  sbatch --parsable --account="${ACCOUNT:?}" --partition="${PARTITION:?}" \
    --output="$case_dir/$arm/slurm-%j.out" \
    "$pace/pig_melt_experiment.sbatch" "$src" "$case_dir" "$arm"
done
```

Use a fresh name for each displacement and seed. Repeat with seed 211.
For an interrupted run use the same pinned source, rank count, case and
arm. Append `resume` after the arm in the submission command only after
checking the last committed checkpoint. A change to inputs, filter or
forecast policy calls for a separate case. Preserve failed diagnostics.
The [experiment record](../paper/pig-background-skill.md) identifies the
original run directories, the recovered analysis and the scoring jobs.
The archival scoring scripts check those identities and paths.

## Verify the trajectory and interpret the scores

Check the model step exit status and committed manifests. In each
`output/_mode3_state_history/steps` directory the last analysis belongs
to `checkpoint_00001299` and the year-82 forecast to `checkpoint_00001639`.
Expect 26 accepted surveys for both filters and zero in the open loop.
Confirm identical backgrounds through year 14 and equal pre-update means
at year 15. Inspect `_analysis_diagnostics`, `_forecast_means` and any
`_analysis_rejections` before using the trajectory. A rejected state
cannot be a restart point.

With surveys alone, compare the arriving values to the forecast saved
before their update. Examine signed bias, RMS residual and the magnitude
of the residual relative to combined observation and forecast uncertainty.
These residuals include observation error. They cannot give a direct
thickness or basal melt RMSE. For independent observations, record which
dates, sites and instruments were excluded from assimilation and tuning.

With a synthetic reference, compute the ensemble mean at each node and
date. Square its error, average over matched nodes, years and seeds, then
take the square root. A free forecast can accumulate error after the
last survey. Check whether it stays more accurate than the open loop at
the same lead time. Report both the raw RMSE and the skill
`1 - RMSE_filter / RMSE_open`. A negative value means the open loop
was more accurate. Do not divide by a zero benchmark error.

| Initial displacement | No updates | EnKF | LETKF |
|---|---:|---:|---:|
| 10 m | 101.55 m | 1.44 m | 1.24 m |
| 100 m | 100.21 m | 2.26 m | 2.92 m |

These are thickness RMSEs over years 66–82 for seeds 137 and 211.
Both filters improve on the zero-drift benchmark. The ordering changes
with displacement in both seeds. The RMS ensemble spread divided by
RMSE exceeds one in all four pooled filter cases. A low mean error
therefore coexists with excess spread. Check the continuous ranked
probability score (CRPS), interval width and coverage together. Lower
CRPS is better. Coverage alone can reward an excessively wide interval.

Check surface elevation, vector velocity, speed and the symmetric mean
distance between sampled flotation contours. The last metric is unsigned
and cannot indicate a direction of retreat. For melt, compare a saved
state at column `k` with the forcing evaluated on that geometry at
`k+1`. The final aligned annual melt score is year 81. Score both the
whole mesh and the region with positive reference melt. Shared zeros
elsewhere can conceal substantial uncertainty on melting ice.

![Forecast error over the 17 years after the last survey](../paper/figures/pig-background-forecast.png)

The forecast panels use linear scales. Follow each curve from the
last analysis at year 65. The pooled errors above exclude that analysis.
The [annual data](../paper/evidence/pig-background-physics.csv) give
the pre-update scores at survey dates and the errors in the saved states.

### Compare annual and two-year surveys

Open the survey comparison in the results notebook. The 100 m stress test
uses two starting ensembles and one synthetic observation realization.
The annual experiment keeps the original 26 elevation surveys and adds
25 surveys between them. Each filter receives observations from years
15–65. Every forecast then runs for 17 years without further surveys.

![Forecast thickness RMSE for each paired start](../paper/figures/pig-cadence-seeds.png)

Read each pair of bars from left to right. The annual schedule reduced
EnKF thickness RMSE in both starts. For LETKF it reduced the error for
seed 211 but increased it for seed 137. A large error near the grounding
line can affect the whole-domain score. Check the individual seeds and
the area-integrated errors before interpreting the pooled result.

| Years 66–82 | Every two years | Annual | Change |
|---|---:|---:|---:|
| EnKF thickness RMSE | 2.259 m | 0.910 m | −59.7% |
| LETKF thickness RMSE | 2.924 m | 3.928 m | +34.3% |
| EnKF error growth | 0.122 m/yr | 0.077 m/yr | Slower |
| LETKF error growth | 0.090 m/yr | 0.229 m/yr | Faster |

To reproduce this comparison, use the [verified scores](../paper/evidence/pig-cadence-series.csv)
and the [experiment record](../paper/pig-survey-frequency.md).

1. Select the same seed, filter and observation dates. Compare `biennial`
   with `annual-11`. Both estimate a melt trend over ten years once the
   history fills. The `annual-6` sensitivity uses five years.
2. At shared dates in years 15–25, 35–45 and 55–65, compare
   `prior_h_rmse` with `h_rmse`. A single update can lower error while the
   long-term estimate drifts. Compare the late period with the middle one.
3. For each year from 66 to 82, pool the squared errors across the two
   seeds and take the square root. Fit a straight line to these annual
   values to estimate growth. Pool squares over all forecast years and
   seeds for the period RMSE. Relative RMSE divides that value by the
   pooled reference RMS, avoiding division by small local thicknesses.
4. Compare the melt field with the fitted amplitude separately through
   year 81. Annual LETKF reduced pooled amplitude error but increased
   thickness error. Check coverage as well. Both annual filters placed
   more than 98% of thickness values inside nominal 90% intervals.

For a new experiment, changing `freq_obs` also requires an observation
file with matching dates. To preserve stochastic EnKF draws on existing
dates in the PIG Mode 3 runner, set `observation_perturbation_stream_ids`
to one unique positive integer per survey column. For example, when
inserting a survey between the first two dates of a two-survey experiment,
use `[1, 3, 2]`. The default numbers columns in order. Keep the IDs and
seed fixed on restart. LETKF does not perturb observations.

### Look for recurring local errors without a truth file

Stack the last six **pre-update** forecasts of mean surface elevation
and the incoming surveys in metres. Each row is a date. Keep only
nodes observed at all six dates and verify their order. For a native
forecast file, apply the verified surface permutation before selecting
the common nodes. Do not subtract the packed observation array from
a forecast in native order.

```python
from ICESEE.src.postprocessing.pig import surface_departure_persistence

check = surface_departure_persistence(forecast_s, observed_s)
print(check["persistent_rms"], check["pooled_rmse"])
print(check["worst_node"], check["worst_signed"])
```

The first number measures the RMS across nodes after averaging signed
departures through time. The second includes departures that change
sign. The index is a zero-based column of the supplied arrays.
Negative values mean the forecast was too low. Review the survey,
local bed, flotation state and member spread before changing a filter.

At 100 m displacement the LETKF run with seed 137 had a persistent RMS
of 0.54 m, versus 0.06–0.20 m for the other seven runs. Its largest
persistent departure identified the site of the largest later thickness
error. The same check missed that location in two other runs. Treat
this [retrospective comparison](../paper/pig-matched-reforecast.md)
as a reason to investigate. It does not set a threshold for rejecting
data or changing forecasts.

To check for a loss of local variation, inspect nodes where all member
thicknesses are at the 30 m floor. An ensemble correction based on
thickness anomalies cannot move a row with zero anomalies. In this
study the [floor diagnostic](../paper/evidence/pig-survey-floor.csv)
found 11 node-dates where the survey lay more than five measurement
standard deviations above the predicted surface at such nodes. They
contributed at most 0.105% of the squared elevation departures in any
one survey. The largest recurring error began before the ice reached
the floor.

## Separate restart experiments

* The [forecast sensitivity](../paper/pig-matched-reforecast.md) starts
  from the same year-65 analysis for each comparison. Select
  `pig_reforecast_checkpoint` and `pig_forecast_noise` together. Use
  `replay` to check the original trajectory before testing `trend`.
  The latter assigns member slopes and relaxes residuals around them.
* The [first-survey sensitivity](../paper/pig-first-melt.md) uses
  `pig_preanalysis_checkpoint` and `pig_first_melt_update` together.
  Choose `replay` for the control or `defer` to carry each member's
  incoming amplitude onto the new floating area at the first survey.
  The second survey resumes joint estimation. This changes forcing
  history even if the first thickness analysis is identical.
* The [geometry sensitivity](../paper/pig-matched-reforecast.md) uses
  `pig_reforecast_checkpoint` and `pig_forecast_noise: bounded_surface`.
  It reuses the final survey once to constrain mean thickness. It needs
  a complete surface survey, fixed initial depth profile, diagnostic
  balance and one spatial rank per model. It uses the ordinary forcing
  sequence. Resume from a committed child checkpoint to avoid applying
  the adjustment again.

Keep each child outside its parent. These options leave the default
filter unchanged. Run the restart experiments separately. Two long-run seeds
and two additional EnKF seeds share one survey realization. These
experiments do not establish
general performance under different observational errors, uncertain beds
or an independently specified melt law.

### Decide whether a new policy helps

In the original 100 m EnKF tests, delaying the first melt update reduced
year-17 prior thickness RMSE from 18.13 to 6.26 m and from 8.22 to
3.20 m. Both cases also had smaller residuals against the five arriving
surveys through year 25. Results differed between 10 m seeds, and all
four LETKF forecasts had larger thickness error at year 17. Use a
paired replay when considering a change. A large initial innovation
can justify a closer look. It does not identify which parameter to hold.

Check a proposed change with new ensemble draws before relying on it.
For two [additional 100 m EnKF starts](../paper/evidence/pig-enkf-replication.csv),
deferring the first melt estimate lowered pooled thickness RMSE from
7.23 to 3.87 m at year 17 and from 6.16 to 1.96 m at year 19. The
elevation residual against the next survey also fell in each pair.
After the updates, both estimated flotation contours lay farther from
the reference on both dates. For seed 401 at year 17, speed RMSE rose
from 5.86 to 15.86 m/yr. Keep these physical checks alongside the
thickness score. The new runs end at year 19.

![Predictions before two successive surveys in four EnKF stress tests](../paper/figures/pig-followup-replication.png)

### Check the uncertainty on melting ice

The member-trend experiment starts separately from the original analyses.
It lowers forecast thickness RMSE in seven of eight paired cases.
In the 100 m LETKF run with seed 137, whole-domain melt coverage is
89.76%. Restricting the same calculation to positive reference melt
reduces coverage to 5.77%. The intervals missed all positive rates
from year 67 through 81. The chart shows both sampling seeds so that
this failure remains visible.

![Forecast probability scores and interval coverage by seed](../paper/figures/pig-followup-uncertainty.png)

The horizontal lines join paired distributions. Open markers show the
original forecast policy and filled markers the treatment. CRPS improves
towards the left. Coverage should be considered relative to the dotted
90% target and the [reported interval widths](../paper/evidence/pig-matched-summary.csv).
For a real glacier, define the region of interest from independent data
or a documented physical mask and assess it separately. The positive
reference melt mask in this example is available only for synthetic
verification.

### Test ice geometry at the final survey

Check the bed and the density ratio before translating an elevation
difference into a thickness change. In this idealized model, let
`f = 1 - ice_density / water_density`. The surface of ice of thickness
`h` over a bed at elevation `b` is the larger of `h + b` and `f h`.
Consequently an elevation `s` implies the smaller of `s - b` and `s / f`
for thickness. On floating ice, dividing by a small freeboard fraction
can amplify a modest elevation error.

The optional geometry adjustment works as follows.

1. Convert the final elevation plus and minus three reported measurement
   standard deviations into a thickness interval. Apply the 30 m floor.
2. Move the mean to the nearest point in the interval by adding the
   same increment to each member. Limit any downward movement so the
   thinnest member stays at or above the floor. Some means can therefore
   remain outside the interval. This step preserves member differences
   in thickness at launch.
3. Recompute the surface, flotation, friction and velocity. Retain the
   inferred melt amplitude on the revised floating area. Continue with
   the original forcing sequence. Compare against an unchanged restart.
4. Check the `bounded_surface` entry in the solver log for the number
   of affected and limited nodes and the maximum and RMS shifts.
   Review the [integrated change in volume](../paper/evidence/pig-bounded-launch.csv)
   and the subsequent velocity, flotation and melt errors.

The most affected run was 100 m LETKF with seed 137. The largest
thickness shift was 303 m. Six nodes remained outside the target range.
The change added 1.50 km³ of ice at launch. This adjustment reuses a
survey that has already entered the analysis. It can change mass and
omits uncertainty in the bed, firn and density. Use it as a sensitivity
test on this synthetic problem. Independent observations and a justified
error model are needed before using such a constraint on field data.

In the [five-year comparison](../paper/evidence/pig-bounded-summary.csv)
the constrained runs had lower thickness error at each of the five
annual dates in all eight pairs. At 100 m displacement, pooling both
seeds gave 1.26 to 0.65 m for EnKF and 2.21 to 1.04 m for LETKF. The
reduction was smaller at 10 m. All eight pairs had smaller elevation
error and contour distance. Only two had smaller speed error and four
had smaller melt error. Thickness spread divided by RMSE increased in
every pair.

### Check whether a gain lasts

Use the same forecast leads in the original and constrained runs.
A five-year reduction can disappear over a longer forecast. The
[annual scores](../paper/evidence/pig-long-annual.csv) include every
year from 66 to 82. The [window summaries](../paper/evidence/pig-long-summary.csv)
also give the last 12 years separately. Each value below is thickness
RMSE in metres, pooling squared errors over both seeds, nodes and years
before taking the square root.

| Displacement | Filter | Original 66–82 | Constrained 66–82 | Reduction | Original 71–82 | Constrained 71–82 |
|---|---|---:|---:|---:|---:|---:|
| 10 m | EnKF | 1.437 | 1.424 | 0.9% | 1.648 | 1.646 |
| 10 m | LETKF | 1.238 | 1.228 | 0.8% | 1.426 | 1.420 |
| 100 m | EnKF | 2.259 | 1.472 | 34.9% | 2.564 | 1.701 |
| 100 m | LETKF | 2.924 | 1.810 | 38.1% | 3.175 | 2.048 |

![Original and constrained forecasts for both sampling seeds](../paper/figures/pig-followup-long.png)

The solid and dashed curves nearly coincide in six panels. In the
100 m case, seed 137 benefited most. Its thickness RMSE decreased by
about 46% in each filter. For seed 211 the corresponding gains were
1.0% and 1.3%. The constrained result was closer to the reference on
101 of 136 paired dates. The [overlap check](../paper/evidence/pig-long-overlap.csv)
found the same member fields with 12 and 48 ranks for the first five
years. Those dates are counted once.

Do not treat the two filters as independent evidence for the same
geometry. Each shares the same background draw and survey file. Keep
the differences by seed and compare the late forecast window separately.
The experiment isolates the year-65 adjustment from the member-trend
and first-survey tests. There is no experiment here that combines them.

### Check total ice volume separately

Integrate each member's thickness over the mesh, then calculate the
ensemble mean volume. Report the signed difference from the reference
and its RMS over the forecast period. Overestimates and underestimates
can cancel in the integral. Also inspect a spatial error measure that
retains the magnitude of local errors.

A useful check is to compare the RMS error of total volume with a sum
of absolute local errors weighted by area. For a linear triangular mesh
the area associated with each node is one third of the total area of its
adjacent triangles. Keep both signs when calculating the volume integral.
For example, an excess of 2 km³ in one region and a deficit of 2 km³
in another give zero net error. Correcting the deficit alone makes the
regional field more accurate while leaving a net excess of 2 km³.

The [volume archive](../paper/evidence/pig-long-volume.csv) reports
each ensemble's mean and the 5th and 95th percentiles of the 48 member
volumes. Compute these percentiles **after** integration to retain the
spatial dependence within each member. Integrating percentiles computed
separately at each location gives a different quantity.

![Local thickness and volume errors under both forecast policies](../paper/figures/pig-followup-site.png)

The left column shows the vertex with the largest recurring elevation
departure for seed 137. In the original forecast the thickness there fell
to 30 m. The constrained forecast ended at 630.65 m and the reference
at 630.52 m. This point and its six neighbors accounted for about 74%
of the reduction in squared thickness error. The middle column excludes
just these seven points to show what happened elsewhere. The reported
whole-glacier scores retain them.

The right column shows that the original seed 137 forecast already
overestimated total volume. Correcting the local thickness deficit
increased the excess. Volume RMSE rose from 12.86 to 16.10 km³. Only
three of the eight pairs improved in [volume RMSE](../paper/evidence/pig-long-volume-summary.csv).
All nominal 90% intervals contained the reference volume on all 17
dates. Their mean widths ranged from 135 to 155 km³.

**When to use the adjustment.** Keep it off for routine forecasts.
Test it separately if surface residuals persist and the surface operator
is reliable. For a new case, specify the comparison before examining
the outcomes. Check uncertainty on melting ice, total volume and speed
alongside thickness. Vary the bed, survey errors and melt pattern
independently. The [experiment record](../paper/pig-matched-reforecast.md)
identifies the inputs, revisions, checks and limitations of this test.

## Distinguish forecast verification from strong scaling

Use the [LETKF strong-scaling study](../paper/letkf-strong-scaling.md)
for the computational benchmark. It timed a fixed analysis separately
from the forecast. With eight spatial ranks the Icepack replay achieved
3.31 times the single-rank speed (41.4% efficiency) and the ISSM replay
1.85 times (23.2%). Those replays used four and two members respectively.
The 48-member experiments in this chapter assess forecast skill.

For a fixed workload, divide the median single-rank time by the median
time with the selected rank count to obtain speedup. Divide speedup by
the rank count to obtain efficiency. Retain the model state, operator,
ensemble size, processor type and timed steps for each comparison.
The overlapping 12- and 48-rank forecasts establish numerical agreement.
The two runs covered different durations and used different allocations,
so their elapsed times alone cannot establish parallel efficiency.
