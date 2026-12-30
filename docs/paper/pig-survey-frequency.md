# Can annual surface surveys improve Pine Island Glacier forecasts?

Annual elevation surveys **reduced EnKF forecast thickness RMSE by
59.7% and increased LETKF forecast thickness RMSE by 34.3%** in the
[100 m displacement experiment](pig-background-skill.md). The comparison
uses a ten-year melt trend history in both schedules. All eight annual
runs reached year 82 and passed independent checkpoint scoring. The
forecasts cover years 66–82 without observation updates.

![Independent forecast error by seed and filter](figures/pig-cadence-seeds.png)

EnKF improved in both starts. LETKF improved in seed 211 but deteriorated
in seed 137. Annual observations reduced early assimilation error for
both filters. The two seeds, one observation realization and one melt law
do not establish a general filter ranking or an optimal survey frequency.

[Annual scores and diagnostics](evidence/pig-cadence-series.csv) ·
[Window summaries by seed](evidence/pig-cadence-summary.csv) ·
[Analysis notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)

## EnKF through year 82

![Thickness errors and melt amplitude estimates for three EnKF survey schedules](figures/pig-cadence-enkf.png)

Annual surveys reduced both average thickness error and its rate of
growth during the 17-year independent forecast. The [checkpoint scores](evidence/pig-cadence-enkf.csv)
include the original surveys, both annual histories and the no-update
control. The primary comparison preserves a ten-year melt trend history.
The two annual curves almost coincide in the last six surveys.

| EnKF thickness | Every two years | Annual, 10-year trend | Annual, 5-year trend |
| --- | ---: | ---: | ---: |
| Years 15–25 RMSE (m) | 4.729 | 4.270 | 4.270 |
| Years 35–45 RMSE (m) | 0.830 | 0.221 | 0.169 |
| Years 55–65 before updates (m) | 0.491 | 0.203 | 0.201 |
| Years 55–65 after updates (m) | 0.343 | 0.238 | 0.239 |
| Year 65 RMSE (m) | 0.392 | 0.243 | 0.242 |
| Years 66–82 RMSE (m) | 2.259 | 0.910 | 0.934 |
| Years 66–82 RRMSE | 0.134% | 0.054% | 0.055% |
| Years 66–82 linear growth (m/yr) | 0.1220 | 0.0765 | 0.0718 |
| Year 82 RMSE (m) | 2.631 | 1.279 | 1.250 |

The primary annual schedule lowered forecast thickness RMSE by 59.7%
and the slope of pooled annual RMSE by 37.3%. Both seeds improved.
Seed 137 fell from 2.861 to 0.927 m and seed 211 from 1.423 to 0.893 m.
The no-update control had 100.209 m RMSE. Integrating squared thickness
error over mesh triangles also showed a reduction, from 0.964 to 0.361 m.
The shorter trend gave slightly lower final error and growth but higher
pooled error. Two seeds do not establish a preferred trend length.

**Late updates sometimes increase thickness error.** With the ten-year
annual history, the middle and late errors were 0.221 and 0.238 m.
Across the last six shared dates the slope was +0.0024 m/yr. The update
increased pooled thickness RMSE at five of those dates. Averaged over
the same dates, elevation RMSE fell from 0.114 to 0.071 m and melt-field
RMSE from 0.672 to 0.509 m during the updates. The observed elevation
and inferred thickness can respond differently.

**Melt amplitude and uncertainty remain unresolved.** During the free
forecast, the primary annual schedule reduced spatial melt RMSE from
1.502 to 1.348 m/yr. Amplitude RMSE changed only from 0.6322 to 0.6255 m/yr.
It fell for seed 137 and rose for seed 211. Mean grounding-line distance
fell from 25.75 to 15.72 m and speed RMSE from 5.101 to 4.228 m/yr.
The nominal 90% thickness interval covered 99.9% of node and date
pairs for the annual schedule. RMS spread was 4.336 m against 0.910 m
error. The improved mean still comes with excessive ensemble spread.

## LETKF through year 82

![LETKF thickness and amplitude errors under the three survey schedules](figures/pig-cadence-letkf.png)

Annual updates reduced early and middle errors relative to two-year
surveys, but the estimates drifted in the last decade. Each of the six
late updates reduced pooled thickness error relative to that day's
forecast. Between visits the error grew by more than the corrections
removed. Post-update error rose from 1.322 m at year 55 to 1.697 m at
year 65. The fitted late slope was +0.0352 m/yr.

| LETKF thickness | Every two years | Annual, 10-year trend | Annual, 5-year trend |
| --- | ---: | ---: | ---: |
| Years 15–25 RMSE (m) | 5.338 | 4.972 | 4.971 |
| Years 35–45 RMSE (m) | 1.245 | 1.090 | 1.091 |
| Years 55–65 before updates (m) | 1.825 | 1.533 | 1.519 |
| Years 55–65 after updates (m) | 1.604 | 1.470 | 1.454 |
| Year 65 RMSE (m) | 1.690 | 1.697 | 1.649 |
| Years 66–82 RMSE (m) | 2.924 | 3.928 | 3.862 |
| Years 66–82 RRMSE | 0.173% | 0.233% | 0.229% |
| Years 66–82 linear growth (m/yr) | 0.0903 | 0.2290 | 0.2285 |
| Year 82 RMSE (m) | 3.237 | 5.227 | 5.135 |

**The seed reversal persists under area weighting.** With annual surveys
and a ten-year trend, forecast RMSE rose from 3.851 to 5.457 m in seed
137 and fell from 1.505 to 1.038 m in seed 211. The corresponding
area-integrated errors changed from 2.084 to 2.705 m and from 0.577 to
0.437 m. The pooled area-integrated error rose from 1.529 to 1.937 m.
The shorter annual trend gave 1.902 m.

**Where the thickness error grew.** In the primary annual run for seed
137, nodes at the ends of mesh edges crossed by the reference grounding
line accounted for 82.3% of the squared thickness error during the free
forecast. At year 71 the largest absolute error was at vertex 30879.
Estimated thickness reached the 30 m floor while the reference was
633 m. By year 82 the largest error was at vertex 34696, with a 752 m
estimate against a 30 m reference. The latter vertex accounted for 18.4%
of that year's squared thickness error. The location of the largest error
changes. These diagnostics identify where to examine local geometry and
flotation, without establishing the cause. No sites were removed.

**Parameter recovery differs from thickness skill.** Primary annual
LETKF reduced forecast amplitude RMSE from 1.027 to 0.869 m/yr across
both seeds, while the five-year history gave 0.651 m/yr. With the primary
history, seed 137 improved from 1.419 to 1.185 m/yr and seed 211 worsened
from 0.310 to 0.327 m/yr. Spatial melt RMSE changed little, from 1.550
to 1.543 m/yr. Speed RMSE fell from 7.124 to 6.228 m/yr. Elevation RMSE
rose from 0.581 to 1.144 m, and mean grounding-line distance rose from
29.95 to 30.41 m.

## How reliable were the forecasts?

| Filter and survey history | Thickness RMSE (m) | RMS spread (m) | 90% interval coverage | CRPS (m) |
| --- | ---: | ---: | ---: | ---: |
| EnKF every two years | 2.259 | 5.337 | 99.87% | 0.382 |
| EnKF annual, 10-year trend | 0.910 | 4.336 | 99.88% | 0.312 |
| EnKF annual, 5-year trend | 0.934 | 4.335 | 99.88% | 0.315 |
| LETKF every two years | 2.924 | 5.195 | 92.13% | 0.431 |
| LETKF annual, 10-year trend | 3.928 | 4.459 | 98.33% | 0.413 |
| LETKF annual, 5-year trend | 3.862 | 4.509 | 98.38% | 0.397 |

The continuous ranked probability score (CRPS) averages the discrepancy
between the empirical distribution and the reference at each node. Lower
values indicate improvement. Squared error gives large local discrepancies
more weight. For annual LETKF, CRPS improved even as thickness RMSE rose.
Both annual filters covered more than 98% of reference values in nominal
90% intervals. Check spatial calibration before using these intervals for
decisions. No calibration parameters were fitted to the forecast period.

## Early assimilation through year 25

![Thickness error after each shared survey through year 25](figures/pig-cadence-year25.png)

The [eight annual runs](evidence/pig-cadence-year25.csv) completed the
first evaluation interval. The figure compares the primary annual schedule
with the two-year schedule using the same six dates, including year 15.
The green curves pool both seeds. Post-update thickness RMSE fell at
every shared date for both annual filters in this interval.

| Filter and schedule | Before update (m) | After update (m) | After update RRMSE | Melt field (m/yr) | Melt amplitude (m/yr) |
| --- | ---: | ---: | ---: | ---: | ---: |
| EnKF every two years | 16.093 | 4.729 | 0.269% | 4.872 | 38.638 |
| EnKF annual, 10-year trend | 14.016 | 4.270 | 0.243% | 4.768 | 38.018 |
| EnKF annual, 5-year trend | 14.016 | 4.270 | 0.243% | 4.768 | 38.018 |
| LETKF every two years | 14.199 | 5.338 | 0.304% | 0.721 | 1.673 |
| LETKF annual, 10-year trend | 13.587 | 4.972 | 0.283% | 0.602 | 1.203 |
| LETKF annual, 5-year trend | 13.587 | 4.971 | 0.283% | 0.601 | 1.204 |

Before and after refer to thickness. Values are pooled RMSEs for years
15–25, with relative thickness error shown as a percentage. For the
primary annual schedule, post-update thickness RMSE was 9.7% lower for
EnKF and 6.9% lower for LETKF than with surveys every two years. The EnKF
gain came from seed 137. Seed 211 went from 2.250 to 2.281 m. Both LETKF
seeds improved. Annual pre-update error fell for both filters and seeds.

At year 25 alone, thickness RMSE fell from 1.099 to 0.867 m for EnKF and
from 2.393 to 1.695 m for LETKF. The fitted amplitude still has mixed
results. Annual EnKF amplitude RMSE at that date was 2.856 m/yr against
2.829 m/yr with two-year surveys. LETKF improved from 1.538 to 0.656 m/yr.
Both trend histories gave similar early thickness scores.

## First shared survey after adding a measurement

All eight annual runs reproduced the archived year-15 state digests
at every analysis stage. The year-16 survey was the first addition.
At year 17 both filters saw the same original survey as the benchmark.
The [interim scores](evidence/pig-cadence-year17.csv) cover the primary
annual schedule for both seeds, with scoring jobs 17867721, 17867779,
17867780 and 17867782. Each pair below compares the original schedule
with the annual schedule. Errors pool the two seeds before taking the
square root.

| Year 17 RMSE | EnKF every two years | EnKF annual | LETKF every two years | LETKF annual |
| --- | ---: | ---: | ---: | ---: |
| Thickness before update (m) | 14.079 | 7.717 | 9.620 | 4.718 |
| Thickness after update (m) | 4.153 | 3.382 | 4.696 | 4.154 |
| Surface elevation after update (m) | 3.920 | 3.295 | 1.808 | 1.569 |
| Speed after update (m/yr) | 111.578 | 58.282 | 35.782 | 15.122 |
| Melt field after update (m/yr) | 6.678 | 6.970 | 0.859 | 0.725 |
| Melt amplitude after update (m/yr) | 52.676 | 55.388 | 2.316 | 0.889 |

The added survey reduced pre-update thickness error for each seed and
filter. After the update, EnKF thickness error increased for seed 211
from 1.60 to 2.31 m despite a lower pooled error. LETKF reduced thickness
and melt-field errors for both seeds. Its pooled amplitude error declined
but its absolute amplitude error grew for seed 211. The two trend windows
still use the same short history. One extra survey cannot establish late
stability, reliable parameter recovery or skill after year 65.

## What would count as improvement?

1. **Decreasing errors.** Compare post-update errors across years 15–25,
   35–45 and 55–65. Each period contains six dates shared by both schedules.
   Check thickness, elevation and melt immediately before each shared
   update as well. A lower error before the survey indicates that skill
   carried over to the next observation.
2. **Stable estimates.** Use the last six shared updates to examine drift
   and error magnitude. Compare with the middle period and inspect both
   seeds for reversals. A fixed late window avoids selecting a favorable
   convergence date. It does not establish convergence by itself.
3. **Independent forecasts.** Stop assimilation at year 65. Compare error
   at year 65, the slope of annual error against lead time from years 66–82,
   the pooled error over those years, and final error. Require lower growth
   and lower pooled error for a clear forecast gain. Compare each filter
   against its own two-year result and against a forecast with no updates
   or learned drift. The forecast is independent of later observations,
   but all trajectories share the same synthetic experiment.
4. **Physical recovery.** Compare the inferred coefficient of the
   depth-dependent melt law with the reference coefficient. Score the
   spatial melt field separately. Track speed, surface elevation and
   grounding-line distance alongside thickness. One successful amplitude
   estimate cannot establish that a different melt pattern is identifiable.

Look for agreement across both seeds. Report mixed outcomes by variable
and by seed. Do not select a setting using the free forecast and then treat
those same years as fresh validation. Two seeds and one realization of
survey errors support a sensitivity study only.

## Benchmark before annual assimilation

![Thickness through assimilation and forecast, with errors in the fitted melt amplitude](figures/pig-cadence-baseline.png)

The figures below pool squared errors across nodes, shared dates and
seeds 137 and 211 before taking the square root. The early interval includes
the large first-survey errors. Each pre-update value uses the forecast at
that date. The free forecast receives no updates. All distances are in
metres and rates in metres per year.

| Filter | Years | Thickness before | Thickness after or free | Elevation | Speed | Melt field | Melt amplitude |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EnKF | 15–25 | 16.093 | 4.729 | 4.636 | 219.501 | 4.872 | 38.638 |
| EnKF | 35–45 | 1.093 | 0.830 | 0.796 | 15.943 | 0.479 | 0.961 |
| EnKF | 55–65 | 0.491 | 0.343 | 0.099 | 0.734 | 0.831 | 0.155 |
| EnKF | 66–82 | — | 2.259 | 0.425 | 5.101 | 1.502 | 0.632 |
| LETKF | 15–25 | 14.199 | 5.338 | 3.936 | 82.340 | 0.721 | 1.673 |
| LETKF | 35–45 | 1.481 | 1.245 | 0.453 | 7.635 | 0.568 | 0.717 |
| LETKF | 55–65 | 1.825 | 1.604 | 0.374 | 2.338 | 0.889 | 1.083 |
| LETKF | 66–82 | — | 2.924 | 0.581 | 7.124 | 1.550 | 1.027 |

Source data are the [annual checkpoints of the stress experiment](evidence/pig-background-physics.csv).
Mean grounding-line distance falls from 130.69 to 6.00 m for EnKF and
170.72 to 9.76 m for LETKF between the early and late windows. LETKF
thickness error increases between the middle and late windows even as its
elevation and speed errors fall. During the free forecast, a linear fit to
the pooled annual thickness errors gives 0.122 m/yr for EnKF and 0.090 m/yr
for LETKF. LETKF begins with larger error and retains a higher pooled RMSE.
The matched no-update thickness RMSE is 100.21 m during that forecast.

The coefficient is fitted separately to each member on its active
depth profile and then averaged. Amplitude RMSE uses the signed difference
from the fitted reference before squaring. Reference melt is stored one
step after its geometry, so both melt scores end at year 81. Relative RMSE
is the ratio of pooled RMSE to the pooled reference root mean square,
reported as a fraction. It avoids dividing by individual zero-melt nodes.
Grounding-line distance is a mean symmetric contour distance.

## Experimental design

[An ISSM observing-system study](https://tc.copernicus.org/articles/19/5423/2025/)
motivates testing how long the benefit of more frequent observations lasts.
[Transient ice-sheet experiments](https://tc.copernicus.org/articles/14/811/2020/)
also show that uncertainties in basal conditions can persist into
grounding-line forecasts. Here only surface elevation is observed.

The reference simulation is reused. The offline survey builder retains all
26 original surveys in years 15, 17, …, 65 and inserts 25 even-year surveys.
Each added survey draws independent Gaussian noise with standard deviation
0.1 m at 54,123 nodes from NumPy 1.26.4 PCG64 seeded by [20261229, year].
No reference states are supplied to either filter. Stochastic EnKF retains
perturbation streams 1–26 at original dates and uses 27–51 at added dates.
The member and process-noise seeds are unchanged. Each update retains the
same inflation and relaxation settings, so annual runs apply these operations
more often per decade. The comparison measures the total effect of changing
the operational schedule, including these additional updates.

| Schedule | Surveys | Most recent estimates used in melt trend | Span once full |
| --- | ---: | ---: | ---: |
| Every two years | 26 | 6 | 10 years |
| Annual, primary | 51 | 11 | 10 years |
| Annual, sensitivity | 51 | 6 | 5 years |

The primary schedule preserves the time span for the bounded median of
pairwise slopes. Comparing the two annual schedules isolates the effect of
trend history length. All arms start from the initial state, with 48 members,
a nominal 100 m displacement and 10 m member perturbations. The extreme
initial velocities make this a stress test. The leading years before
observations measure model adjustment. The separate final geometry
adjustment and first-survey deferral experiments are disabled.

## PACE record

The offline survey job 17864930 used revision `5848541`. The frozen input
hashes are in [the builder](../../applications/icepack_model/examples/idealized_pig/pace/build_pig_annual.py).
The shared annual observation file has SHA-256
`da11157ffd7d35a8986ae8ca3b21bd8c90b3421482381c6734ea86bc71652602`.
The annual solver uses `5f523cb` with 48 ranks on four nodes. The archived
controls used 16 ranks. Audit 17865279 at revision `2d6677b` verified the
shared survey values, standard deviations and time coordinates. The
[observation errors](evidence/pig-cadence-survey-audit.csv) have pooled
RMS 0.09990 m on the 26 retained dates and 0.09999 m on the 25 added dates.
Across all eight runs, every member matched its no-update control exactly
at initialization and year 1 in thickness, both velocity components,
surface elevation and basal melt. These checks establish a matched start.

The scorers at revision `6308d49` also
compare each year-15 forecast mean against the no-update ensemble before
the first survey. Each score job depends on a successful solver exit.

| Trend span | Seed | EnKF | Score | LETKF | Score |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 years | 137 | 17864966 | 17865058 | 17864967 | 17865059 |
| 10 years | 211 | 17864968 | 17865060 | 17864969 | 17865061 |
| 5 years | 137 | 17864970 | 17865062 | 17864971 | 17865063 |
| 5 years | 211 | 17864972 | 17865064 | 17864973 | 17865065 |

All eight solver jobs and their eight dependent score jobs exited
successfully. Each simulation accepted 51 surveys, with no rejected
analysis or forecast retry recorded. Every scoring job produced 68
annual records. The final checks matched all 88 interim annual checkpoints
through year 25, as well as the EnKF forecast archive. The pooled slopes
in the tables fit the pooled error at each year. The summary CSV instead
gives a separate slope for each seed.

The PACE project directory contains `pig-annual-20261229` with the job
lists, observation audit and score files. Each solver case is named
`pig82-annual-5f523cb-100-<seed>-w<window>`. The [eight original scoring files](evidence/pig-cadence-pace/score-jobs.txt)
and their job list have identical SHA-256 digests on PACE and in the
repository. To reproduce the comparison without a cluster, run the
following from the repository with ICESEE importable, then execute the
[results notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb).

```sh
SCORES=docs/paper/evidence/pig-cadence-pace
(cd "$SCORES" && shasum -a 256 --check SHA256SUMS)
python scripts/benchmarks/archive_pig_cadence.py --directory "$SCORES"
python -m ICESEE.scripts.benchmarks.plot_pig_cadence
```

The importer joins the [original forecast diagnostics](evidence/pig-matched-annual.csv)
by seed, filter and year, checking the manifest digest against the
[stress experiment](evidence/pig-background-physics.csv). Area, probability
and peak-error columns are available for every annual solver record and
for biennial forecasts after year 65. They are blank where the matching
control diagnostics are unavailable. The importer requires 68 dates for
all 14 trajectories. It checks the
schedule, reference, survey identity, first forecast and scales before
writing the comparison. Calendar years 15–65 between shared survey dates
are retained for diagnostics and excluded from the primary windows.
