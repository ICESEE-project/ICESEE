# Matched trend forecasts from displaced glacier states

## Protocol fixed before the follow-up

The [original 10 m and 100 m experiments](pig-background-skill.md)
give opposite rankings for forecast thickness error. Both have excess
spread. We test the previously explored member-trend treatment on every
year-65 analysis, keeping the same 60% relaxation settings in both filters.
There are eight forecasts, two starting geometries by two seeds by two
filters. No cases are selected by forecast error.

For each parent, keep the entire 48-member state at the final survey.
The solver checks the archived manifest, complete survey schedule and
scientific run identity. Apply the [member-trend method](pig-reforecast.md)
without further adjustments. It estimates residual and slope uncertainty
from the last six analyzed melt amplitudes, allows member slopes to vary
and relaxes deviations toward their assigned trends. No further survey
values or reference fields update the forecast. Keep the original
forecasts as controls. Re-execute the original policy for stress seed
137 in both filters to test the restart and the change from 16 to 12
ranks. Each member continues to use one spatial rank.

The primary endpoint is thickness RMSE of the ensemble mean for all
annual checkpoints in years 66–82, pooled over nodes and dates within
each seed before taking the square root. Show both seeds and both
starting conditions even if an effect reverses. Examine surface height,
speed, velocity, flotation contours, area weighting, empirical CRPS,
spread and central 90% interval coverage alongside this endpoint.
For melt, stop at year 81 and separately check nodes with positive
reference melt. Distinguish lower mean error from calibrated uncertainty.
All comparisons reuse one synthetic observation realization and a known
family of melt profiles. These are retrospective sensitivity experiments.

## Forecast results

We checked 17 annual states per continuation. The two 12-rank replays
reproduced the 16-rank parent states exactly for every member, variable
and year. No further analysis entered any forecast. The trend policy
changes how members extrapolate melt, how residuals decay and how noise
is added. These runs estimate their combined effect.

| Scale | Seed | EnKF original → trend (m) | LETKF original → trend (m) |
|---|---:|---:|---:|
| 10 m | 137 | 1.427 → 1.060 | 1.193 → 0.894 |
| 10 m | 211 | 1.447 → 1.201 | 1.280 → 1.038 |
| 100 m | 137 | 2.861 → 2.686 | 3.851 → 3.959 |
| 100 m | 211 | 1.423 → 1.189 | 1.505 → 1.274 |

Thickness RMSE decreases in seven of eight paired forecasts. The same
seven improve under integration of the squared piecewise-linear error
over the finite-element mesh. The table below pools squared errors
over both seeds and all forecast years before taking square roots.
Melt ends at year 81. Contour distance is an arithmetic mean.

| Scale and filter | Thickness (m) | Elevation (m) | Speed (m/yr) | Melt (m/yr) | Contour distance (m) |
|---|---:|---:|---:|---:|---:|
| 10 m EnKF | 1.437 → 1.133 | 0.319 → 0.228 | 4.68 → 1.09 | 1.465 → 0.627 | 23.33 → 8.12 |
| 10 m LETKF | 1.238 → 0.969 | 0.276 → 0.186 | 4.30 → 0.97 | 1.413 → 0.574 | 20.92 → 5.65 |
| 100 m EnKF | 2.259 → 2.077 | 0.425 → 0.362 | 5.10 → 2.25 | 1.502 → 0.741 | 25.75 → 10.97 |
| 100 m LETKF | 2.924 → 2.941 | 0.581 → 0.571 | 7.12 → 6.93 | 1.550 → 1.359 | 29.95 → 19.64 |

![Forecast error with the original and member-trend policies](figures/pig-followup-errors.png)

### Uncertainty and the exception

CRPS uses the empirical member distribution at each node. Central 90%
intervals use linearly interpolated 5th and 95th sample percentiles.
Widths and coverage are node-date means. For conditional melt scores
we pool over all node-dates with positive reference melt. This excludes
most of the mesh and uses the reference only for verification. Nearby
nodes and successive dates are dependent. These node counts do not
measure the number of independent samples.

* At 10 m the pooled thickness spread divided by RMSE declines from
  3.67 to 1.74 for EnKF and from 4.02 to 1.71 for LETKF. Central 90%
  intervals still cover more than 99% of node-dates.
* At 100 m EnKF the ratio falls from 2.36 to 1.03, yet thickness
  coverage is 99.8%. At year 82 for seed 137, one vertex (39816)
  accounts for 81.9% of thickness squared error. An aggregate spread
  ratio near one can coexist with very different local errors.
* At 100 m LETKF the ratio falls from 1.78 to 0.65 and coverage from
  92.1% to 72.9%. For seed 137 the year-65 mean melt amplitude was
  81.75 m/yr and the continuation inherited a low estimate. The six
  recent amplitudes imply small short-term variability despite this
  persistent offset. Narrowing around a biased estimate can exclude
  almost the entire reference trajectory.

For that last seed and filter, whole-domain melt coverage under the
trend policy is **89.76%**. However, 89.11% of node-dates have identical
values across the ensemble. At nodes with positive reference melt,
coverage is **5.77%** (5,428 of 94,121), all at year 66. No positive
reference rate lies within the central interval at years 67–81. Mean
interval width there falls from 19.52 to 1.99 m/yr and CRPS worsens
from 1.63 to 1.90 m/yr. The other seed retains full coverage on melting
ice. Pooling just the two seeds conceals the severity of this failure.

At year 81 in the 100 m seed 137 continuations, the largest thickness
errors occur at different nodes. At 39816 (EnKF) and 30879 (LETKF), all
48 members have positive melt and the mean thickness is at the 30 m
floor. The reference has zero melt and thicknesses of 659 and 631 m
respectively. These nodes were identified from the errors after the run.
No nodes were removed or corrected. A practical investigation should
check local geometry, mask transitions and sparse spatial support before
relying on a domain-mean metric.

![Probability scores and central interval coverage](figures/pig-followup-uncertainty.png)

### Reproducibility

Preparation and solver revision `073133c` pins the year-65 manifests.
Scoring revision `6067ed5` checks child files and forecasts. The
[annual table](evidence/pig-matched-annual.csv) has 306 rows for eight
original forecasts, eight trend forecasts and two replay controls.
Both scoring jobs that read a given original must agree before the
duplicate is removed. Job 17848167 was a partial check and is excluded.

| Scale | Seed | Policy | EnKF | LETKF | Score |
|---|---:|---|---:|---:|---:|
| 10 m | 137 | Trend | 17847896 | 17847897 | 17847956 |
| 10 m | 211 | Trend | 17847889 | 17847890 | 17847954 |
| 100 m | 137 | Trend | 17847887 | 17847888 | 17847953 |
| 100 m | 211 | Trend | 17847891 | 17847894 | 17847955 |
| 100 m | 137 | Replay | 17847899 | 17847900 | 17847958 |

To rebuild [pooled and per-seed scores](evidence/pig-matched-summary.csv)
and the figures from the repository, run

```sh
python scripts/benchmarks/archive_pig_paired.py --from-annual
python scripts/benchmarks/plot_pig_followups.py
```

Replace `--from-annual` with the directory containing `score-ids.txt`
and the five scoring CSVs to rebuild the annual file from PACE.

## Exploratory combination after inspecting the forecast errors

One 100 m LETKF case had 5.8% coverage on melting ice under the trend
policy. Test an equal-weight linear pool of the original and member-trend
forecast distributions for **every** filter, scale and seed. At each
node the empirical distribution contains both sets of 48 values, each
with weight 1/96. Keep the member trajectories intact. The two samples
share their initial conditions and random streams. There are still only
48 initial members. This forecast costs two model integrations per
member. No observations after year 65 and no reference values enter
the combination.

Use the original scoring windows, and examine both interval width and
coverage together with mean error and CRPS. The mixing weight is fixed
before computing these scores. This retrospective test was motivated
by the observed failure and cannot validate an operational weight.
[Gneiting and Ranjan](https://arxiv.org/abs/1106.1638) discuss linear
pooling and the distinction between dispersion and calibration.

### What pooling recovered and what it cost

For the 100 m LETKF seed 137 case, the combination improves both
probability scores. It covers every reference melt value on melting ice
at the expense of a much wider interval. Its mean thickness error still
exceeds the original error.

| Forecast | Thickness RMSE (m) | Thickness CRPS (m) | Thickness coverage | Active melt CRPS (m/yr) | Active melt width (m/yr) | Active melt coverage |
|---|---:|---:|---:|---:|---:|---:|
| Original | 3.851 | 0.491 | 91.8% | 1.629 | 19.52 | 100% |
| Member trends | 3.959 | 0.543 | 53.6% | 1.902 | 1.99 | 5.8% |
| Equal mixture | 3.882 | 0.456 | 91.8% | 1.485 | 15.15 | 100% |

The other seven forecasts have lower thickness and active melt CRPS with
the trend treatment alone than with the mixture. The equal mixture covers
every active melt value in all eight cases. This is excessive for a nominal
90% interval on this sample. The combination provides a sensitivity
check on model uncertainty. No automatic switch or default was introduced.

Scoring revision `fa9bde2`, jobs 17852181, 17852182, 17852183 and
17852184, read existing trajectories for 10 m seeds 137 and 211 followed
by 100 m seeds 137 and 211. No model was rerun. Verify the
[136 combined distributions by date](evidence/pig-pool-annual.csv) and
rebuild the [summary](evidence/pig-pool-summary.csv) with
`python scripts/benchmarks/archive_pig_pool.py`. Pass the scoring
directory containing `jobs.txt` to reimport the PACE outputs.

## Retrospective check for an observable warning

We have seen the coverage failure. Using only information available by
year 65, examine the six most recent forecast minus observed elevation
arrays at years 55, 57, 59, 61, 63 and 65. At each node average the six
**signed** pre-update departures, then compute the RMS over nodes.
Compare this persistent component to the pooled RMS departure. Inspect
the median, upper quantiles and the contribution of the largest node to
avoid confusing a localized problem with domain-wide bias. No decision
cutoff is fitted. The observation-space perspective is related to
[Desroziers et al. (2005)](https://rainbow.ldeo.columbia.edu/~alexeyk/Desroisiers_etal2005.pdf).
We use a descriptive error decomposition, without estimating a full
observation or background covariance.

Job 17852488 at `e2a3c53` checked [48 prior–survey pairs](evidence/pig-surface-departures.csv).
The table gives elevation departures in metres. The fraction is the square
of the persistent RMS divided by the square of the pooled RMS. Positive
and negative errors at a fixed location can cancel in the time mean.
With only six dates, a nonzero fraction is expected even without bias.

| Case | Pooled RMS | Persistent RMS | Fraction | 95th percentile of absolute time means |
|---|---:|---:|---:|---:|
| 100 m LETKF, 137 | 0.574 | 0.540 | 88.7% | 0.318 |
| 100 m LETKF, 211 | 0.246 | 0.197 | 64.0% | 0.151 |
| Six remaining runs, range | 0.138–0.178 | 0.060–0.078 | 19.0–20.6% | 0.085–0.089 |

For 100 m LETKF seed 137 the forecast at vertex 30879 averaged 85.58 m
below the incoming elevations. That vertex contributes 46.33% of the
persistent sum of squares. It later has the largest absolute thickness
error at all 17 dates in the member-trend forecast, contributing 34.15%
of the nodal squared error at year 82. In five other runs the largest
persistent departure occurs at 41539, the largest thickness error on
13 or 14 dates. The worst departure **never** selects the largest
thickness error in the remaining two runs (100 m EnKF seed 137 and
100 m LETKF seed 211). The 100 m LETKF seed 211 trend forecast has
full active melt coverage despite elevated persistence. This is a
retrospective prompt to inspect local geometry. The comparison cannot
validate a classifier for forecast failure.

### Are repeated survey departures associated with the thickness floor?

Test all 26 surveys in each of the eight analysis histories. Check that
all forecast members respect the 30 m lower bound. At a node where their
mean is exactly 30 m to stored precision, the thickness perturbations
are effectively zero. A covariance update cannot move this row in exact
arithmetic. Multiplicative inflation cannot create an anomaly there.
See the [DART ensemble assimilation guide](https://docs.dart.ucar.edu/en/stable/guide/introduction-ensemble-da.html)
for the distinction between inflation and adding variability.

Count nodes at the bound where measured elevation exceeds the predicted
mean by more than five reported measurement standard deviations. Count
how many remain at the bound for every member after the update. Report
the largest positive departure at the bound and the fraction of squared
elevation departures contributed by the flagged nodes. This screen is
one-sided because a lower observed elevation cannot justify thinning
below the floor. The factor five is descriptive. It is neither a test
of statistical significance nor an operational data rejection rule.
No reference trajectory enters the screen.

The [208 survey checks](evidence/pig-survey-floor.csv) at `6483982`
(job 17854098) find just 11 flagged node-dates, all at 100 m and
seed 137. Three belong to EnKF and eight to LETKF. At any survey
their combined contribution to squared surface departures never exceeds
0.105%. Six remain exactly at 30 m in every member. At the other five
the mean differs from 30 m by less than 0.000000001 m. The large LETKF
departure at vertex 30879 precedes thinning to the floor. Its mean
thickness is still 280.88 m at year 66 in the original forecast.
The floor alone cannot explain the earlier discrepancy. Job 17854097
also reproduced the six-survey table byte for byte.

## A single geometry adjustment at forecast launch

We next test a constraint on the **mean thickness** at year 65. Keep
the original, unmodified forecasts as controls. Use the same eight
analyses and replay noise, including both filters and both sampling
seeds. Compare thickness RMSE over years 66–70 within each pair.
Also examine the area integral, surface, velocity, flotation, melt,
probability scores, spread and interval coverage. Keep failures in
the record. We chose this short experiment after seeing a large local
departure. It is exploratory and cannot establish 17-year performance.

For known bed elevation b and freeboard fraction f, Icepack's idealized
surface operator is max(h + b, f h). Its inverse is min(s − b, s / f).
Apply the inverse to each side of the final elevation survey ± three
measurement standard deviations. Respect the 30 m minimum. Move the
analyzed mean thickness to the nearest point of this interval, leaving
it unchanged inside the interval. Give every member the same displacement
and enforce the minimum again. Clipping can change the mean and spread.
The surface of the mean thickness need not equal the mean surface at
a grounding transition. Recompute surface, flotation, friction, velocity
and melt support while retaining the incoming member amplitudes and
the existing trend history. Use no reference state in this adjustment.

This experiment uses the final survey a second time as a constraint.
It is a heuristic consistency check, without a claim of an optimal
posterior or mass conservation. The interval width is prespecified for
this synthetic example. The [Icepack tutorial](https://icepack.github.io/notebooks/tutorials/04-synthetic-ice-stream-x/)
explains the surface calculation. [Albers et al. (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7677878/)
discuss constrained ensemble methods. Our direct mean adjustment may
leave the forecast ensemble subspace. The [Pine Island observations of
Shean et al. (2019)](https://tc.copernicus.org/articles/13/2633/2019/)
illustrate the importance of bed, firn and hydrostatic assumptions.
A three-sigma measurement band alone omits those uncertainties.

### Launch audit before inspecting forecast outcomes

The first implementation (`surface_band`, `2a5fb8c`) clipped individual
members **before** the model's usual 3 m projection guard. A separate
[reconstruction of all eight launches](evidence/pig-surface-band-launch.csv)
(job 17854605, `739622e`) matched the logged number of shifted nodes and
maximum and RMS shifts. Five launches needed no clipping. At three
LETKF starts, clipping affected 21, 120 and 44 member-node combinations
(10 m seed 211, 100 m seed 137 and 100 m seed 211, respectively). In the
100 m seed 137 run, the smallest proposed thickness was 6.72 m. The
23.28 m correction would fail the 3 m guard. Clipping alone added
0.01634 km³, measured by integrating linear nodal changes over the mesh
and averaging members. The full net change was +1.406 km³. Retain the
three clipped runs as diagnostics only.

For the corrected experiment (`bounded_surface`), limit the downward
shift at each node to the distance between the thinnest member and the
floor. This gives the closest feasible common translation, keeps the
member differences intact and leaves the finalizer's guard in place.
The analysis mean may stay outside the target band. Report any such
nodes. Repeat the three affected launches. The other five already
meet the stricter condition and have exactly the same initial member
states and forcing sequences. Reuse them. Verify the same endpoints
for all eight cases before drawing conclusions.

Job 17854870 [reconstructed the corrected launches](evidence/pig-bounded-launch.csv)
and checked them against the model logs. In the original case order the
shared shift was limited at 1, 6 and 2 nodes. The minimum member thickness
at launch was 30 m in all eight cases with **zero clipping**. The five
unchanged launches reproduce every original diagnostic. For 100 m LETKF
seed 137, the absolute shift reached 303.23 m at node 30879. Six of the
733 initial discrepancies remained outside the band. The net change in
ensemble-mean ice volume was +1.496 km³, with 4.549 km³ of absolute change.
In the seven other runs net changes ranged from −0.089 to +0.203 km³.
Launching with bounded thickness does not imply volume conservation.

| Scale | Seed | Initial EnKF | Initial LETKF | First scores | Bounded LETKF | Revised scores |
|---|---:|---:|---:|---:|---:|---:|
| 10 m | 137 | 17854454 | 17854456 | 17854461 | unchanged | unchanged |
| 10 m | 211 | 17854457 | 17854458 | 17854462 | 17854745 | 17854748 |
| 100 m | 137 | 17854446 | 17854447 | 17854459 | 17854743 | 17854746 |
| 100 m | 211 | 17854451 | 17854452 | 17854460 | 17854744 | 17854747 |

The first launches and scoring used `2a5fb8c`. Bounded reruns, scoring
and the final launch audit used `b6b8810`. All forecasts used 12 ranks
on a single node. The earlier replay checks covered that rank count.

### Five-year results

The bounded adjustment improved thickness RMSE for both filters, both
scales and both seeds at each of the five dates. These are 40 paired
annual scores sharing starts and observations. They do not represent
40 independent experiments. The table compares original → constrained
RMSE in metres. The five-year columns pool squared errors before taking
the square root.

| Scale | Seed | EnKF 66–70 | EnKF at 70 | LETKF 66–70 | LETKF at 70 |
|---|---:|---:|---:|---:|---:|
| 10 m | 137 | 0.680 → 0.599 | 0.906 → 0.841 | 0.535 → 0.499 | 0.748 → 0.717 |
| 10 m | 211 | 0.741 → 0.651 | 0.991 → 0.913 | 0.606 → 0.561 | 0.843 → 0.804 |
| 100 m | 137 | 1.617 → 0.655 | 2.315 → 0.924 | 3.033 → 1.308 | 3.562 → 1.751 |
| 100 m | 211 | 0.737 → 0.646 | 0.979 → 0.905 | 0.733 → 0.662 | 1.003 → 0.944 |

![Five-year geometry, speed and melt scores](figures/pig-followup-bounded.png)

In the 100 m LETKF start with seed 137, forecast thickness RMSE after
the adjustment rose from 0.61 m at year 66 to 1.75 m at year 70. The
untreated error grew from 2.50 to 3.56 m over those dates. The absolute
gain diminished but remained 1.81 m at year 70. The other seed had a
much smaller gain. At 10 m, pooling both seeds gives 12% lower thickness
RMSE for EnKF and 7% lower for LETKF. At 100 m, the corresponding
reductions were 48% and 53%.

The following scores pool both seeds. The area column integrates squared
thickness error for linear finite elements. Speed and vector velocity
are distinct diagnostics. Contour distance is an unsigned mean over
dates. All other columns are RMSEs.

| Scale and filter | Area (m) | Elevation (m) | Speed (m/yr) | Velocity (m/yr) | Melt (m/yr) | Contour (m) |
|---|---:|---:|---:|---:|---:|---:|
| 10 m EnKF | 0.266 → 0.233 | 0.188 → 0.171 | 1.600 → 1.601 | 1.700 → 1.701 | 0.995 → 0.997 | 12.150 → 11.915 |
| 10 m LETKF | 0.210 → 0.195 | 0.157 → 0.147 | 1.313 → 1.323 | 1.388 → 1.398 | 0.918 → 0.919 | 10.170 → 10.052 |
| 100 m EnKF | 0.542 → 0.245 | 0.260 → 0.176 | 1.748 → 1.700 | 1.857 → 1.801 | 1.037 → 1.008 | 14.210 → 12.226 |
| 100 m LETKF | 1.192 → 0.450 | 0.447 → 0.226 | 5.057 → 4.624 | 5.263 → 4.832 | 1.118 → 1.088 | 16.708 → 15.149 |

The integrated thickness error, surface error and contour distance all
improved in eight of eight pairs. The model surface balance residual
was zero throughout. Speed RMSE fell in two pairs, vector velocity
RMSE in three and melt RMSE in four. The shift addressed a geometric
inconsistency. It did not consistently improve motion or forcing.

Only three pairs improved in thickness CRPS. The thickness spread
divided by RMSE increased in all eight to between 2.12 and 5.05.
Even in the difficult 100 m LETKF case, the ratio rose from 0.92 to
2.12. Its interval covered 90.8% of thickness values. All eight nominal
90% melt intervals covered 100% of positive reference melt with mean
widths from 10.60 to 12.65 m/yr. Active melt CRPS improved in only one
case. The bounded treatment retains the original forcing policy. Its
coverage therefore cannot be used to claim that the separate member-trend
experiment recovered.

The [initial archive](evidence/pig-surface-band-annual.csv) retains
all 80 control and treatment rows, including the clipped trajectories.
The [corrected reruns](evidence/pig-bounded-reruns.csv) contain 30 rows.
The [final scores](evidence/pig-bounded-summary.csv) use the launch audit
to select the five unaffected runs and three corrected reruns, matching
each to the same original forecast. Twelve rows from the early checks
(17855554, 17855556 and 17855558) matched the final archive. They add
no samples. From the repository root, rebuild the two summaries with

```sh
python scripts/benchmarks/archive_pig_paired.py --surface-band --from-annual
python scripts/benchmarks/archive_pig_bounded.py
```

### Extension protocol for the two 100 m LETKF starts

The first two years of the revised runs suggested a large improvement
for seed 137. To test its persistence, repeat **both** stress seeds at
48 ranks from the original final analyses. The case label `bounded_long`
applies the same `bounded_surface` rule and removes the year-70 stop.
Check the first five years against the 12-rank forecasts. Record any
discrepancies and do not count repeated years as new replicates.
Assess thickness RMSE over years 71–82, at year 82 and across years
66–82 against the original forecasts. Also examine elevation, speed,
flotation and melt, including the interval on melting ice through year
81. This is a retrospective follow-up within the same synthetic case.

Before scoring the long reruns, fix vertex 30879 and its edge neighbors
for an additional diagnostic in both seeds. Split the total squared
thickness error into that vertex, its neighbors and the remaining mesh.
Calculate the signed error in volume by integrating the linear thickness
error over the triangles. This checks whether local improvement transfers
to other locations and to total mass at fixed ice density. Report all
nodes in the primary outcome.

### Completing the paired forecast design

After inspecting the five-year scores for the five launches that needed
no clipping, we extended the design to **all eight** original analyses
before obtaining any year-82 treatment results. Keep the two 100 m LETKF
runs already launched and add the other six with the same settings.
This avoids relying on the most promising case. The 100 m LETKF subset
remains identifiable in the tables. Apply the same endpoints and overlap
check to all eight pairs. The initial plan limits the vertex and volume
analysis to the two 100 m LETKF starts. All extensions are exploratory.

## Does the geometry adjustment last through year 82?

The main gain persisted for **one of the two 100 m starts** in both
filters. When both seeds are pooled, the reduction in thickness RMSE
over years 66–82 is 34.9% for EnKF and 38.1% for LETKF at 100 m, but
only 0.9% and 0.8% at 10 m. The effect at 100 m is therefore sensitive
to the particular initial geometry. The same result for two filters
on the same initial draw is not an independent replication.

The table shows thickness RMSE in metres, original → constrained.
The second window excludes the five years examined first. It still
uses the same trajectories. The year-82 column shows only the final
annual state.

| Scale | Seed | Filter | Years 66–82 | Years 71–82 | Year 82 |
|---|---:|---|---:|---:|---:|
| 10 m | 137 | EnKF | 1.427 → 1.416 | 1.641 → 1.641 | 1.8030 → 1.7958 |
| 10 m | 137 | LETKF | 1.193 → 1.185 | 1.378 → 1.373 | 1.4677 → 1.4662 |
| 10 m | 211 | EnKF | 1.447 → 1.432 | 1.654 → 1.652 | 1.7133 → 1.7165 |
| 10 m | 211 | LETKF | 1.280 → 1.269 | 1.473 → 1.466 | 1.5014 → 1.5011 |
| 100 m | 137 | EnKF | 2.861 → 1.532 | 3.241 → 1.774 | 3.3318 → 1.9049 |
| 100 m | 137 | LETKF | 3.851 → 2.086 | 4.145 → 2.335 | 4.2316 → 2.3431 |
| 100 m | 211 | EnKF | 1.423 → 1.409 | 1.625 → 1.624 | 1.6565 → 1.6585 |
| 100 m | 211 | LETKF | 1.505 → 1.485 | 1.727 → 1.715 | 1.7459 → 1.7423 |

![Annual thickness errors through year 82 for all eight starts](figures/pig-followup-long.png)

Over years 71–82 alone, pooled thickness error at 100 m fell from
2.564 to 1.701 m for EnKF and from 3.175 to 2.048 m for LETKF. The
other six cases outside 100 m seed 137 improved by less than 1% each
in this late window. The constrained forecast was better at 101 of
136 paired dates, including all 40 dates at years 66–70. It had a
slightly larger error at year 82 in both EnKF runs with seed 211.
The [annual records](evidence/pig-long-annual.csv) and
[window summaries](evidence/pig-long-summary.csv) retain these differences.
The [overlap check](evidence/pig-long-overlap.csv) found zero absolute
difference over every member and every field at the 40 repeated dates,
including the five starts whose earlier forecasts needed no clipping.

### Physical and probabilistic checks

Each row pools the two seeds for years 66–82. Melt stops at year 81.
Area refers to the RMS of the thickness error integrated over the
mesh. Contour distance is a mean. The other columns are ensemble-mean
RMSE.

| Scale and filter | Area (m) | Elevation (m) | Speed (m/yr) | Velocity (m/yr) | Melt (m/yr) | Contour (m) |
|---|---:|---:|---:|---:|---:|---:|
| 10 m EnKF | 0.556 → 0.552 | 0.319 → 0.314 | 4.678 → 4.694 | 4.865 → 4.881 | 1.465 → 1.469 | 23.331 → 23.066 |
| 10 m LETKF | 0.473 → 0.469 | 0.276 → 0.273 | 4.301 → 4.299 | 4.472 → 4.470 | 1.413 → 1.413 | 20.917 → 20.859 |
| 100 m EnKF | 0.964 → 0.576 | 0.425 → 0.321 | 5.101 → 4.791 | 5.320 → 4.981 | 1.502 → 1.478 | 25.754 → 23.587 |
| 100 m LETKF | 1.529 → 0.774 | 0.581 → 0.385 | 7.124 → 6.741 | 7.361 → 6.970 | 1.550 → 1.530 | 29.953 → 28.904 |

The area-integrated thickness and elevation scores improved in all
eight pairs. Speed, velocity and contour distance each improved in
seven. Some changes were very small. The model surface balance residual
remained zero. Melt improved in only three pairs. The 100 m reductions
in pooled melt RMSE were 1.6% and 1.3% for EnKF and LETKF, respectively.

Thickness CRPS improved in only three pairs and the ratio of thickness
spread to error rose in all eight. At 100 m, the pooled ratio rose from
2.36 to 3.63 for EnKF and 1.78 to 2.87 for LETKF. The original and
revised 90% intervals covered every positive reference melt value in
each pair. Mean widths were 17.5–19.6 m/yr. Only one pair had better
CRPS on melting ice. These results do not establish calibration.

### How much of the LETKF gain comes from one site?

The [fixed-site comparison](evidence/pig-long-site.csv) tracks the
100 m LETKF forecasts. Vertex 30879 was identified using a persistent
elevation departure in seed 137. It is a diagnostic selected after
examining earlier forecasts. In the original forecast the ice there
thinned to the 30 m floor. At year 82 the reference was 630.52 m and
the corrected prediction was 630.65 m. The correction is based on
the survey, bed and model densities. The forecast never reads this
reference thickness.

Sum the squared errors over the 17 annual dates within each treatment.
Of the reduction in that sum for seed 137, 56.3% occurred at vertex
30879, 17.9% at its six edge neighbors and 25.7% on the remaining
54,116 nodes. Percentages differ slightly from 100 due to rounding.
The RMSE on those remaining nodes decreased from 2.655 to 2.086 m.
The improvement is spatially concentrated but extends beyond the site.
For seed 211, both forecasts already tracked the thickness at that
location. The small net improvement comes from the rest of the mesh.

![Thickness, error away from the selected site and signed ice volume error](figures/pig-followup-site.png)

The right column shows a cost of the correction. The original ensemble
mean for seed 137 already had too much ice globally, despite a severe
local underestimate. RMS error of total volume rose from 12.86 to
16.10 km³. At year 82 the signed error grew from +15.99 to +19.73 km³.
For seed 211 the corresponding RMS decreased from 0.82 to 0.79 km³.
Local thickness and integrated volume answer different questions.
There is no independent volume measurement in this experiment that
would justify imposing the synthetic reference volume on the analysis.

### Can a lower thickness RMSE coincide with worse volume estimates?

Yes. After observing the preceding discrepancy we extended the volume
check to both filters and both scales. Compute each member's total
volume by integrating its piecewise-linear thickness. Subtract the
reference from the ensemble mean and take the RMS across years. Also
compute the area-weighted sum of **absolute nodal errors** at each date
using one third of each triangle's area per adjacent vertex. This last
diagnostic ignores cancellation and uses a nodal quadrature rule.

Across the eight pairs, total volume RMSE improved in only three.
For 100 m seed 137, EnKF improved from 5.93 to 5.09 km³. For LETKF
the mean absolute nodal volume error decreased from 29.33 to
23.92 km³ while the RMS error of total volume increased. Cancellation
of opposite signs accounts for the difference in interpretation.
Every central 90% volume interval covered the reference. The widths
averaged 135.4–154.2 km³ across individual runs. Inspect the
[annual volume errors](evidence/pig-long-volume.csv) and
[per-run volume scores](evidence/pig-long-volume-summary.csv) together.

**Recommendation.** Keep the geometry adjustment optional. It recovered
a severe local failure in one synthetic start. It did little for most
other starting conditions. For an independent test, freeze the method
before varying survey errors, bed uncertainty and the melt pattern.
Assess mass using an independent constraint with a defensible uncertainty
when one is available. A zero change in initial volume would preserve
existing bias if the background volume were wrong. Do not tune to the
reference or infer that the separate trend and geometry gains add.

### Reproduce the extended forecasts

Revision `ce8ac79` ran and scored all extensions. Each used four nodes
with 12 ranks per node, one spatial rank per member and 48 members.
Launch `prepare_pig_paired_forecast.py` with `--policy bounded_long`,
`--sd` and `--seed` plus the project, source and new case paths.
The project must contain the frozen inputs and parents named by
`parent_case`. The example's `pig_melt_experiment.sbatch` accepts
`--nodes=4 --ntasks=48 --ntasks-per-node=12` as **sbatch** options.
Use one submission per arm. These timings include the forecast. They
do not measure the strong scaling of a fixed LETKF analysis.

| Scale | Seed | EnKF | EnKF scoring | LETKF | LETKF scoring |
|---|---:|---:|---:|---:|---:|
| 10 m | 137 | 17856297 | 17856305 | 17856298 | 17856306 |
| 10 m | 211 | 17856300 | 17856307 | 17856301 | 17856308 |
| 100 m | 137 | 17856302 | 17856309 | 17855846 | 17855849 |
| 100 m | 211 | 17856303 | 17856311 | 17855848 | 17855850 |

Jobs 17855944 (`5ec3091`) and 17856352 (`f258e4d`) checked the common
five years. Job 17856250 (`38f2492`) partitioned the local errors.
Jobs 17857744 and 17857755 (`63e1ff1`) integrated the volume errors
for the 100 m and 10 m starts. The scripts check the forecast identity,
source manifest, observation file, physical inputs and previous controls.
To verify the published summaries and draw the figures, run

```sh
python scripts/benchmarks/archive_pig_long.py
python scripts/benchmarks/archive_pig_consistency.py
python scripts/benchmarks/plot_pig_followups.py
```

To import the PACE files instead, pass the score directory to both
archive commands. Its `all-scores.txt` lists one job per line with scale,
seed, policy, arm and score job ID. The `overlap-id.txt`, `remaining-id.txt`,
`site-id.txt`, `volume-10-id.txt` and `volume-100-id.txt` files identify
the auxiliary checks. The corresponding files are named `scores-<id>.csv`.
