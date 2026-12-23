# Forecast skill from a displaced Pine Island Glacier background

## Scientific questions

Does assimilation recover from a biased start? Does it retain skill after
the last survey? How much of the remaining error is associated with melt
magnitude, how much with the extent of melting, and where is the error in
ice thickness concentrated? This study keeps the previous observation
realization and physical inputs. All changes are opt-in.

## Matched experiments

Each run uses 48 Icepack members in mode 3. One seed selects a common
smooth displacement of the thickness background and independent smooth
perturbations for each member. Both draws have a nominal 10 m standard
deviation and 20 km correlation length. The common displacement shifts
the ensemble center. Independent perturbations provide ensemble spread.
Both taper near the 30 m minimum thickness. We diagnose surface elevation
from thickness and bed, recompute the smoothed floating mask and basal
friction and solve for velocity. This gives physically related errors in
the state variables. The prescribed inflow thickness, bed, initial draft
in the melt basis and friction reference remain fixed. The nominal 10 m
scale is a stress-test choice, not an uncertainty estimate for this site.

The model's nominal 20 m/yr melt amplitude now has an initial multiplier
uniform on [0.5, 2.5] in place of [0, 2]. This moves the prior expectation
from 20 to 30 m/yr without widening the range. The same seeds supply the
draws. We chose these inputs before checking errors against the reference.
The experiment combines geometry and melt shifts. It cannot separate
their individual effects.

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
arms. Compare the year-15 forecast means before the first survey. For
each field, pool squared ensemble-mean errors over nodes, dates and seeds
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

## PACE record

The solver uses revision `1c64306` and one 24-rank node for each full
case. Four-member pilots on four ranks passed three steps. The two
filters accepted both updates, and the open loop accepted none.
Scoring uses revision `36e25ec`.

| Seed | Open loop | EnKF | LETKF | Score |
| --- | ---: | ---: | ---: | ---: |
| Pilot 137 | 17534888 | 17534889 | 17534890 | — |
| 137 | 17535045 | 17535046 | 17535154 | 17535166 |
| 211 | 17535047 | 17535048 | 17535155 | 17535168 |

Use the physical PACE project directory under
`r-arobel3-0/ICESEE-Spack/ICESEE`. The run directories are
`pig82-bg-1c64306-<seed>/<arm>/full`. Keep the initial and annual
checkpoints in `output/_mode3_state_history`. Each solver has a separate
output directory, run pin and logs. The two scorers depend on successful
completion of all three arms within a seed. Their files are in
`pig82-bg-1c64306-summary`. No new synthetic truth is generated.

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
