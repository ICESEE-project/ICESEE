# Forecast skill from a displaced Pine Island Glacier background

## Scientific questions

Does assimilation recover from a biased start? Does it retain skill after
the last survey? How much of the remaining error is associated with melt
magnitude, how much with the extent of melting, and where is the error in
ice thickness concentrated? This study keeps the previous observation
realization and physical inputs. All changes are opt-in.

Across all four matched starts, both assimilation systems reduce
forecast thickness error relative to the zero-drift control. The filter
with lower error depends on the initial displacement. Both ensembles
retain excess thickness spread during the forecast. These conclusions
apply to one synthetic forcing and one set of survey errors.

The [annual survey experiment](pig-survey-frequency.md) tests the effect of
adding observations between the original survey dates.

## Matched experiments

Each run uses 48 Icepack members in mode 3. One seed selects a common
smooth displacement of the thickness background and independent smooth
perturbations for each member. In the first series both have a nominal 10 m standard
deviation and 20 km correlation length. The common displacement shifts
the ensemble center. Independent perturbations provide ensemble spread.
Both taper near the 30 m minimum thickness. We diagnose surface elevation
from thickness and bed, recompute the smoothed floating mask and basal
friction and solve for velocity. This gives physically related errors in
the state variables. The prescribed inflow thickness, bed, initial draft
in the melt basis and friction reference remain fixed. The nominal 10 m
scale is an experimental choice. Its relevance to this site is unknown.

A second series changes only the nominal displacement scale from 10 m
to 100 m via `pig_background_thickness_sd_m`. The common Fourier draw
is unchanged for each seed. Its local scale is the lesser of the requested
value and one third of the thickness above the 30 m floor. Member noise
still has a nominal scale of 10 m, with the original taper. Clipping can
change the actual spread near the floor. This is a deliberately biased,
underdispersed start. The 100 m scale describes the input distribution.
Actual errors vary over the domain and between seeds. The simulation uses no
reference errors to set the displacement. Comparing the 10 m and 100 m
series holds the melt prior, sampling, surveys and model choices fixed.

The model's nominal 20 m/yr melt amplitude now has an initial multiplier
uniform on [0.5, 2.5] in place of [0, 2]. This moves the prior expectation
from 20 to 30 m/yr without widening the range. The same seeds supply the
draws. We chose these inputs before checking errors against the reference.
The comparison with the earlier shared-geometry runs combines geometry
and melt shifts. It cannot separate their individual effects.

* **Open loop** uses no observation updates and retains zero prior drift.
  The common reader validates the external survey file. No survey values
  enter a state or parameter update. There are no learned slopes.
* **EnKF** uses the supplied diagonal errors and perturbed observations
  with collocated surface updates for thickness.
* **LETKF** uses 20 km Gaspari–Cohn localization. Both filters have
  60% weights on prior thickness and melt anomalies, 1.15 inflation and
  the same safeguards. Both infer the trend from at most six analyzed
  amplitudes. All three arms use the same scalar process noise and
  amplitude bounds. This isolates the value of the assimilation system,
  including its estimated trend. No post-survey noise treatment from the
  [earlier sensitivity](pig-reforecast.md) is applied in the triplets.

The separate reference file is available only to offline scoring routines.
The 26 surface surveys occur every two years from year 15 through 65.
Check every member at initialization and through year 14 across the three
arms. Compare the year-15 thickness, surface and melt forecast means before
the first survey. For each field, pool squared ensemble-mean errors over
nodes, dates and seeds
before taking the square root. Speed averages the member speeds before
calculating error. Vector RMSE combines both velocity components. Skill
is $1-\mathrm{RMSE}_{DA}/\mathrm{RMSE}_{open}$ for matched dates.
Retain negative skill. Compare forecast and analysis at each survey and
report years 66–82 separately. The last aligned annual melt is year 81.
A larger initial RMSE alone cannot establish useful forecast skill.

## Physical checks

For reference and members, compare surface elevation with the larger
of bed plus thickness and the hydrostatic freeboard. Recompute the native
PIG flotation diagnostic from the mean surface and the reference surface
separately, with the model's smoothing length of 100 m, flotation height
and −1 m threshold. This compares masks of mean fields. Member agreement
on melt is a separate diagnostic. The mean bidirectional distance between
nearest edge crossings of the flotation contour includes all components.
It is a sampled distance and cannot identify a direction of retreat.
Compare these distances with thickness, surface, melt and velocity errors.
This emphasis on transient state and grounding-line errors follows
[Gillet-Chaulet (2020)](https://tc.copernicus.org/articles/14/811/2020/tc-14-811-2020.html).

The scalar depth profile rises from zero at 450 m draft to one at
500 m. At each date, condition on reference flotation and compare three
offline fits on four held-out spatial bands. Fit a single amplitude, an
amplitude linear in both horizontal coordinates and a different depth
profile with a 400–450 m ramp. Each fold fits on the other three bands.
The time-zero mask comes from the compact initialization, so use positive
melt there and exclude that fit from the spatial comparison. Fits to
reference rates diagnose possible structural error. They never enter a
forecast. The fixed synthetic depth law cannot test the kilometre-scale
variations documented in [Dutrieux et al. (2013)](https://tc.copernicus.org/articles/7/1543/2013/tc-7-1543-2013.html).

## Results from the matched runs

### Initial adjustment and first survey

The two seeds start with pooled thickness RMSEs of 10.35 m and 99.19 m
for the two experiments. The initial RMS ensemble spread is 9.99 m in
both. The corresponding surface errors are 10.26 m and 95.12 m. The
sampled melt amplitudes are 28.21 and 31.47 m/yr, compared with 20 m/yr
in the reference. In the earlier shared-geometry runs, the initial
thickness, surface and velocity errors were zero to numerical precision.

The 100 m test causes a large initial transient. RMS error in surface
gradient is about 0.0082 versus 0.0008 in the smaller displacement.
Ensemble-mean speeds locally reach 26.9–40.5 km/yr, exceeding the reference
maximum of 7.9 km/yr. Vertices with different flotation classifications
account for only 1.7–11.5% of the initial squared speed error. In the
first three years without surveys, pooled speed RMSE drops from 9,181 to
157 m/yr and thickness RMSE from 99.19 to 45.13 m. This adjustment does
not demonstrate assimilation skill. These starts test numerical robustness.
They have not been validated as physically plausible glacier priors.

In the 10 m case, pooled year-15 thickness RMSE is 4.86 m before
assimilation and 0.82 m and 0.38 m after the first EnKF and LETKF updates.
Speed RMSE increases from 26.0 to 29.0 and 27.9 m/yr. In the 100 m case,
seed 211, EnKF reduces thickness RMSE from 30.26 to 4.95 m at the first
survey while changing the inferred amplitude from 31.59 to 2.42 m/yr
against a 34.63 m/yr reference. LETKF reduces thickness RMSE to 11.76 m
and estimates 32.28 m/yr.

In seed 137, EnKF reduces thickness RMSE from 34.56 to 12.24 m but
estimates 113.88 m/yr. Its speed RMSE rises from 311 to 728 m/yr.
LETKF reduces thickness RMSE to 8.76 m and estimates 32.03 m/yr.
The original EnKF diagnostic velocity solve failed at this update. The
[recovery](#pace-record) resumed at year 14 and retried the failed solve.
The opposite EnKF amplitude errors across seeds warrant a separate test of
confounding between geometry and melt. See the
[first-survey comparison](figures/pig-background-amplitude.png).
At year 65 the two amplitudes for seed 211 are within 0.08 m/yr of
the reference. For seed 137, the EnKF and LETKF amplitudes are 83.54
and 81.75 m/yr against a reference of 83.41 m/yr.

### Forecast scores after the final survey

[Annual error plot](figures/pig-background-history.png) ·
[Forecast detail](figures/pig-background-forecast.png) ·
[Physical diagnostics](figures/pig-background-physics.png) ·
[Matched scores by seed](evidence/pig-background-skill.csv)

The first table pools the 10 m starts for seeds 137 and 211. Errors are
for the ensemble mean over years 66–82, except melt through year 81.
Contour distance is a mean. The other metrics are RMSEs.

| Metric | No assimilation | EnKF | LETKF |
| --- | ---: | ---: | ---: |
| Thickness (m) | 101.55 | 1.437 | 1.238 |
| Surface elevation (m) | 46.82 | 0.319 | 0.276 |
| Speed (m/yr) | 578.99 | 4.678 | 4.301 |
| Velocity vector (m/yr) | 584.12 | 4.865 | 4.472 |
| Basal melt (m/yr) | 23.52 | 1.465 | 1.413 |
| Contour distance (m) | 6,091 | 23.33 | 20.92 |

Relative to the matched open loop, thickness RMSE falls by 98.58% for
EnKF and 98.78% for LETKF. This large contrast reflects a deliberately
difficult baseline. The open loop preserves zero prior drift while the
synthetic forcing ramps up. Both filters learn a trend. Separating the
benefit of state updates from learning this trend requires another
control with an independently specified nonzero trend.

Errors still grow after the last analysis. Thickness RMSE rises from
0.345 and 0.130 m at year 65 to 1.759 and 1.485 m at year 82. Reference
grounding-line edge endpoints account for 63.1% and 62.9% of pooled
squared thickness error. Supplying the reference amplitude in scoring
leaves melt RMSE at 1.445 and 1.404 m/yr. Supplying the reference mask
reduces it to 0.197 and 0.130 m/yr. The evidence favors investigating
where melting is active before increasing parameter dimension.

### Larger displacement

The same calculation for the 100 m starts gives the following pooled
scores over seeds 137 and 211.

| Metric | No assimilation | EnKF | LETKF |
| --- | ---: | ---: | ---: |
| Thickness (m) | 100.21 | 2.259 | 2.924 |
| Surface elevation (m) | 48.48 | 0.425 | 0.581 |
| Speed (m/yr) | 524.52 | 5.101 | 7.124 |
| Velocity vector (m/yr) | 529.96 | 5.320 | 7.361 |
| Basal melt (m/yr) | 23.26 | 1.502 | 1.550 |
| Contour distance (m) | 5,943 | 25.75 | 29.95 |

Thickness RMSE grows from 0.392 m for EnKF and 1.690 m for LETKF at
year 65 to 2.631 and 3.237 m at year 82. Reference contour edge endpoints
account for 83.5% and 64.7% of the squared thickness error over the
forecast. As in the 10 m case, substituting the reference amplitude
leaves most melt error in place (1.480 and 1.523 m/yr). Substituting the
reference mask instead yields 0.209 and 0.332 m/yr. These are separate,
nonadditive scoring diagnostics. Neither substitution changes any run.

### Sensitivity to the initial state

The table separates thickness RMSE in metres by seed. Each entry pools
the 17 annual forecasts from year 66 through 82.

| Displacement | Seed | No assimilation | EnKF | LETKF |
| --- | ---: | ---: | ---: | ---: |
| 10 m | 137 | 107.089 | 1.427 | 1.193 |
| 10 m | 211 | 95.682 | 1.447 | 1.280 |
| 100 m | 137 | 105.231 | 2.861 | 3.851 |
| 100 m | 211 | 94.921 | 1.423 | 1.505 |

LETKF has lower thickness error for both 10 m starts. EnKF has lower
error for both 100 m starts. This reversal persists in the pooled
[mesh calculation](evidence/pig-transition-node.csv) that integrates
the squared piecewise linear thickness error over triangles. At 10 m
the area-integrated RMSEs are 0.556 m for EnKF and 0.473 m for LETKF.
At 100 m they are 0.964 and 1.529 m. With just two sampling seeds and
one survey realization, these comparisons cannot establish a general
filter ranking.

Seed 137 accounts for much of the deterioration at 100 m. The maximum
absolute thickness error occurs at the same vertex on all 17 forecast
dates in each filter, vertex 39816 for EnKF and 30879 for LETKF. The
vertex numbers are zero-based. The largest errors in the other starts
occur at vertices 41539 or 41693. These locations were identified after
examining the forecasts. All scores include every vertex.

We pool the sample variance of member thickness over vertices, dates and
seeds, then divide the square root of this mean variance by the
corresponding ensemble-mean thickness RMSE. The ratios for EnKF and LETKF are 3.67 and
4.02 at 10 m and 2.36 and 1.78 at 100 m. Both ensembles have more
aggregate spread than error. This measure alone cannot establish local
coverage near the flotation contour. The [matched follow-up](pig-matched-reforecast.md)
holds each year-65 analysis fixed to examine forecast treatment separately.

## PACE record

Each 10 m full case uses revision `124ddcc` with 16 ranks on one node.
Four-member pilots on four ranks at `1c64306` passed three steps. The two
filters accepted both updates, and the open loop accepted none.
The original 24-rank jobs were replaced while still pending. We verified
that the new parameter files match after normalizing case paths.

| Seed | Open loop | EnKF | LETKF | Score | Area and node |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pilot 137 | 17534888 | 17534889 | 17534890 | — | — |
| 137 | 17537887 | 17537889 | 17537890 | 17537894 | 17537895 |
| 211 | 17537891 | 17537892 | 17537893 | 17537896 | 17537897 |

The 100 m cases use `f1a8b98` with the same 16 ranks. All six simulations
depend on the three 100 m pilot jobs succeeding.

| Seed | Open loop | EnKF | LETKF | Score | Area and node |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pilot 137 | 17542636 | 17542637 | 17542638 | — | — |
| 137 | 17542652 | 17542653, 17591332 | 17542654 | 17591343 | 17591344 |
| 211 | 17542655 | 17542656 | 17542657 | 17542661 | 17542662 |

Seed 137 EnKF failed at year 15 during the diagnostic velocity solve for
member 2. The original rejection is retained. Retry 17568588 reproduced
the failure and stopped because a fresh solver required a Firedrake
constant for the friction threshold. The corrected continuation 17591332
uses `8a0bf7f` and a copy of the original year-14 checkpoint. Parent and
child have distinct directories and pins. The scorer checks the identity,
each inherited manifest, the original rejection and the continued run
before accepting results. Jobs 17542658–659 and 17568707–708 had
unsatisfied dependencies and were retired. Job 17544198 measured the
first five unassimilated snapshots, including both 100 m seeds.

The year-15 checkpoint was committed after a single retry with 150
iterations allowed. Job 17591332 completed year 82 with 26 accepted
updates and no further surveys after year 65. Jobs 17591343 and 17591344
verified the annual and mesh scores. Job 17591841 verified the inherited
history and first prior against the unassimilated forecast. The other first-survey
checks used 17543977, 17543978 and 17568710.

The recovery uses the existing converged forecast as the source of the
analysis. It retries a failed serial diagnostic solve with a fresh copy
of its velocity guess, identical geometry, forcing and boundary values,
and a 150-iteration PETSc limit. Further attempts use backtracking or a
trust region. Solver tolerances are unchanged. Only a converged finite
velocity can be committed. Failed diagnostics do not advance model time.

Within the project directory the original run directories are
`pig82-bg-<revision>-<seed>/<arm>/full`. Keep the initial and annual
checkpoints in `output/_mode3_state_history`. Each solver has a separate
output directory, run pin and logs. The scorers depend on successful
completion of all three arms within a seed. Their files are in
`pig82-bg-<revision>-summary`. No new synthetic truth is generated.

Earlier offline diagnostics use `pig82-bg-1c64306-summary`. Scoring jobs
17535113–116 used `36e25ec`, transition jobs 17535262–263 used `a63887d`,
area and node jobs 17535485–486 and 17535488–489 used `4350d86`, and the
reference neighborhood scan 17535575 used `1185c08`.

## What the earlier forecasts tell us

The earlier [member-trend restarts](pig-reforecast.md) provide a separate
diagnostic. They start from different year-65 analysis settings for EnKF
and LETKF. Their absolute scores do not rank the two filter algorithms.
Offline checks reproduce the archived annual RMSEs and manifest hashes.
Across both seeds, the pooled forecast diagnostics are as follows.

| Years 66–82, melt through 81 | EnKF | LETKF |
| --- | ---: | ---: |
| Thickness RMSE (m) | 1.153 | 0.657 |
| Surface RMSE (m) | 0.235 | 0.118 |
| Speed RMSE (m/yr) | 1.617 | 0.897 |
| Mean symmetric contour distance (m) | 9.49 | 4.72 |
| Melt RMSE (m/yr) | 0.731 | 0.507 |
| Melt RMSE with reference amplitude (m/yr) | 0.722 | 0.504 |
| Melt RMSE with reference active area (m/yr) | 0.108 | 0.056 |
| Squared thickness error on reference crossing edges | 79.2% | 82.0% |
| Squared surface error on reference crossing edges | 87.5% | 91.4% |
| Squared speed error on reference crossing edges | 12.0% | 15.7% |

The two substitutions in the melt calculation are nonadditive. The first
combines the reference amplitude with the fraction of active members at
each node. The second applies the average modeled amplitude on reference
support. These substitutions use information available only in validation.
Most of the melt error persists when we correct amplitude alone. The
reference contour band contains about 2.2% of the vertices. For the
fractions above, sum squared errors over the edge endpoints counted once
per date and divide by the corresponding full-domain sum over all dates
and seeds. Speed errors are more spatially distributed.

Over the 16 aligned forecast dates, four-fold spatial prediction errors
on the reference floating region are below 1e−12 m/yr for both the
single amplitude and the spatially linear amplitude. Moving the ramp
50 m shallower gives about 14.7 m/yr. This establishes representability
of this synthetic forcing conditional on a known floating region.
It does not show that a single amplitude can represent real melt, that
observations determine this amplitude equally well, or that a temporal
trend can be safely extrapolated. A different spatial forcing realization
would be needed to test those assumptions independently.

### A highly localized contribution to thickness error

Among 54,123 vertices, 1,005 change reference flotation status at least
once across annual snapshots from year 66 to 82. They account for 84.8%
and 89.5% of the pooled squared thickness error in the two restarts.
We identified reference vertex 41539 (zero-based) after inspecting
year 77. All primary scores retain this vertex. Its edge neighbors and
the full time series are follow-up diagnostics, subject to selection bias.

This interior vertex has bed elevation −560.3 m. Its five edge neighbors
are 0.91–1.39 km away. The reference starts at 793.2 m thickness here.
By year 65 three neighbors have reached the 30 m model floor. All five
are floating from year 67 through 77 while the center remains grounded.
In year 77, the center has 637.1 m of ice and its neighbors average 31.6 m.
The reference flotation margin changes from +2.34 m to −16.32 m the
following year. Ten vertices in the domain meet the isolated-grounded
criterion in year 77. The criterion counts grounded vertices whose
edge neighbors all float, including possible boundary vertices.

For the two EnKF seeds, all 48 members show positive melt there at year
77. For LETKF the counts are 13 and 15. At this depth the prescribed
profile equals one and all member amplitudes are positive. The reference
begins melting there at the next annual sample. The ensemble underestimates
thickness here by 258–281 m and 165–190 m, respectively. Some members
already melt there by year 66. A single one-year timing offset cannot
explain the entire divergence. Domain thickness RMSE peaks in year 77 and
speed RMSE in year 78 in the pooled member-trend forecasts.

We also weight each vertex by one third of the area of each adjacent
triangle. This vertex contributes 47–48% and 57–67% of the year-77
area-weighted squared thickness error, compared with 54–56% and 66–75%
under equal vertex weights. Across years 66–82, the area-weighted shares
are 43.1% and 61.2%. In the original shared-start runs with common 60%
relaxation, the corresponding shares are 32.7% and 33.4%. The local
sensitivity persists across forecast treatments. As a further check,
integrating the squared piecewise linear thickness error exactly over
triangles gives full-domain RMSEs of 0.442 and 0.247 m for the member-trend
restarts. Equal node and area averages measure different quantities.
For speed, the integral uses a linear interpolant of nodal speed errors.

This is an unresolved physical and numerical question. The model floors
thickness after the transport solve, computes the surface, smooths the
flotation diagnostic and changes friction and melt activity near the
grounding line. A small change can change which forcing applies next.
The archived states do not establish whether this location represents
a resolved ice rise, a discretization effect or sensitivity to the floor.
A convergence test could use matched short restarts with refined elements,
a smaller time step and a record of volume added by the floor. Avoid
smoothing away the feature or treating its removal as skill.

## Reproducing the figures

The annual evidence is keyed by experiment, seed, arm and model year.
`shared` identifies the earlier common geometry runs, `trend` the
year-65 member-trend restarts, `displaced` the 10 m runs and `stress`
the 100 m runs. The plotting script accepts only complete annual
triplets. All experiments use the same reference and observation hashes.
The [first survey](evidence/pig-first-survey.csv) uses a separate
read of years 0, 14 and 15. The archive checks those manifests against
the [full annual record](evidence/pig-background-physics.csv).

To redraw the figures and regenerate the forecast table from the
archived CSVs, run the following command from the repository root.

```sh
python scripts/benchmarks/plot_pig_background.py
```

To rebuild the underlying archive from the PACE outputs, collect the
`scores-<job>.csv` files listed above from the three summary directories
in a single directory. Set `SCORES` to that directory and run

```sh
python scripts/benchmarks/archive_pig_background.py "$SCORES"
python scripts/benchmarks/plot_pig_background.py
```

The archive checks the schedule, paired dates, skill calculation,
inherited first survey, independent mesh scores and the earlier archived
tables. Use the complete archive for all pooled comparisons. Run
[read_results.ipynb](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)
to embed the figures. The notebook does not require the large simulation
files for these comparisons.
