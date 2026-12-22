# Paired Pine Island Glacier study

The [results notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)
shows the 60% relaxation runs through the last observation at year 65.
The [ensemble mean RMSE](figures/pig-rtpp60-rmse-y65.pdf),
[before and after each update](figures/pig-rtpp60-updates-y65.pdf) and
[spread and spread–skill ratio](figures/pig-rtpp60-spread-y65.pdf) use the
[same two seeds and 26 dates](evidence/pig-rtpp60-y65.csv). Each RMSE
pools squared differences from the reference across nodes and seeds before
taking the square root. Each spread pools the sample variances of the
48-member ensembles in the same way. Both melt errors use the forcing
aligned to the geometry at the survey time. No free forecast is included.

| Analysis RMSE at year 65 | Thickness (m) | Surface (m) | Basal melt (m/yr) |
| --- | ---: | ---: | ---: |
| EnKF | 0.340 | 0.065 | 0.748 |
| LETKF | 0.128 | 0.057 | 0.651 |

The pooled LETKF analysis reduced RMSE relative to its incoming forecast
on all 26 dates for all three fields. EnKF reduced thickness and surface
RMSE on 25 dates each and melt RMSE on 24. Melt RMSE still peaked at
year 53 for both filters. At year 65 the ratio of thickness spread to
RMSE was 5.41 for EnKF and 10.46 for LETKF. This indicates substantial
spread relative to the observed errors in this two-seed experiment.

PACE scoring tasks `17447366_137` and `17447366_211` ran the offline scorer
from `ee0d120` through year 65. Each passed the run checks for the 48-member
experiments at `75f7925` and used the same archived truth and observation
files. The CSV retains checkpoint and forecast file digests for each row.
The source reports are `paired-<seed>-17447366.json` in
`pig82-long-ee0d120-summary/surface-and-state-y65`.

## Why analyzed melt error peaks at year 53

The [error partition](evidence/pig-rtpp60-melt-partition.csv) uses the
60% relaxation runs and the reference forcing aligned to current geometry.
A mixed node is one where at least one member has positive basal melt and
at least one has zero melt. Each date and seed uses its own set of mixed
nodes. The right panel divides squared error at mixed nodes summed across
both seeds by the corresponding total. Percentages refer to mesh nodes.
The mesh is nonuniform, so they cannot be read as fractions of glacier area.

![Melt error, mixed nodes and their contribution to squared error](figures/pig-rtpp60-melt-attribution.png)

| Filter | Seed | Mixed nodes out of 54,123 | Share of squared melt error | Estimated amplitude (m/yr) |
| --- | ---: | ---: | ---: | ---: |
| EnKF | 137 | 377 | 99.9860% | 71.6508 |
| EnKF | 211 | 395 | 99.9771% | 71.6336 |
| LETKF | 137 | 255 | 99.9998% | 71.7138 |
| LETKF | 211 | 276 | 99.9584% | 71.6142 |

The reference amplitude at year 53 is 20 + 80 × 53/82 = 71.7073 m/yr.
The [stage diagnostics](evidence/pig-rtpp60-year53-stages.csv) give the
mean of the 48 estimated amplitudes. With the same fixed draft profile
and reference activity at every point, the absolute error of that mean
bounds the rate-only RMSE from above, since the unit profile ranges from
zero to one. Pooling those upper bounds across the two seeds gives less
than 0.067 m/yr for each filter. The measured RMSEs exceed 1.13 m/yr.
Amplitude errors alone cannot explain the peak under this matched law.

| Pooled melt RMSE (m/yr) | Year 51 after update | Year 53 before update | Year 53 after update | Reduction at year 53 |
| --- | ---: | ---: | ---: | ---: |
| EnKF | 1.109 | 1.570 | 1.202 | 23.4% |
| LETKF | 1.038 | 1.483 | 1.136 | 23.4% |

For both filters the error accrued during two years of forecast exceeded
the correction at year 53. In the model, a member's fixed draft profile
is multiplied by an estimated amplitude and a binary flotation mask.
`modelfunc/flotationMask.py` classifies a node as floating when the smoothed
surface minus flotation height is below −1 m. Small surface changes near
that threshold can switch a member's melt from zero to the full local
rate. The mixed-node partition establishes where the errors occur. It
does not establish how close the reference was to the threshold or why
so many nodes changed classification in this period.

### Spread and the physical update

At year 53 LETKF thickness spread was 1.084 m and thickness RMSE was
0.054 m. EnKF spread was 1.568 m and RMSE was 0.271 m. The resulting ratios
were 19.93 and 5.78. LETKF has the larger ratio despite its smaller spread
because its mean error is very small. Pooling the 13 dates from years
41 to 65 gives ratios of 12.04 and 5.46 respectively.

For LETKF seed 137 at year 53 the raw thickness update reduced spread
from 1.818 to 0.042 m. The configured controls, including inflation and
relaxation toward prior perturbations, brought it back to 1.098 m. The
final spread was 1.097 m. EnKF seed 137 went from 2.185 to 0.461 to
1.371 to 1.592 m. The final stage includes both the thickness guard and
physical rebalancing. The guard accepted 72.3% and 68.1% of the proposed
EnKF increments across the domain, and 100% of both LETKF increments.
Global attenuation alone therefore cannot account for the shared peak.

The stage CSV records year-53 diagnostics from `analysis_00001059.json`
and the analysis increment records in the solver logs. Spread values are
rounded to three decimals and mean amplitudes to four. To regenerate the
figure run `python scripts/benchmarks/plot_pig_melt_attribution.py`.
The separate offline `pace/audit_melt_support.py` checks the smoothed
flotation rule against member fields at year 53 and recomputes melt
errors holding rate or activity fixed. The PACE task is `17450437` in
`pig82-long-ee0d120-summary/surface-and-state-y65`. The [completed audit and forecast scores](pig-rtpp60-endpoints.md)
include checks of the reconstructed activity masks.

The [thickness and flotation experiments](pig-thickness-flotation.md)
vary the thickness relaxation weight, then contract thickness anomalies
at surveyed nodes with uncertain flotation. The protocol includes
uncertainty calibration and counts of unanimous mistakes in melt activity.

The [forecast experiments](pig-reforecast.md) restart the last accepted
analysis with five melt uncertainty models. They include paired RMSE,
distribution scores, active-melt interval coverage and annual error
traces through year 82.

## Earlier experiments

The [completed 82-year comparison](pig-melt-forecast-20261220.md)
compares two EnKF configurations that changed several
assumptions together. The LETKF comparison uses the revised configuration.
Year 65 is the final analysis, and year 82 is a forecast without additional
observations. Report both endpoints and the field-specific time histories.

## What the next runs test

Vary the model and ensemble random streams while holding the observation
file, reference, mesh, time grid and 48-member count fixed. Each seed has
its own EnKF and LETKF. A paired score requires identical first forecasts
in thickness, both velocity components, surface elevation and melt. Only
the offline scorer reads the frozen synthetic reference. Each scored pair
has 26 analyses and four forecast dates. Preserve unsuccessful cases in
the run log to avoid selecting only favorable outcomes.

| Variant | Change from the same-seed control |
| --- | --- |
| `control` | Revised forcing, bounded updates, 1.15 inflation, existing prior relaxation |
| `no-trend` | Remove the learned slope and keep prescribed drift at zero |
| `no-noise` | Set melt process noise to zero and retain the uncertain initial melt |
| `no-rtpp` | Disable relaxation to prior perturbations |
| `lower-inflation` | Reduce inflation from 1.15 to 1.05 |
| `geometry` | Sample spatially correlated initial thickness and rebalance each member |
| `shifted-melt` | Move the fixed draft transition from 450–500 m to 400–450 m in the forecast |
| `geometry-shifted-melt` | Combine the last two changes to test their interaction |

The geometry sensitivity uses 32 random Fourier modes with a nominal
5 m standard deviation and 20 km correlation length. The amplitude tapers
within 15 m of the 30 m thickness floor. Surface, floating mask, velocity
and melt support are recomputed before the first forecast. The shared
inflow boundary, bed and initial draft used for the melt profile remain
fixed. The scale and length are exploratory choices. The shifted profile
changes the assumed forecast relation while reusing the existing synthetic
observations. A genuinely independent reference geometry, melt history or
measurement realization requires a separate dataset.

For each field and endpoint, average the within-seed RMSE differences.
Report the sample standard deviation of those differences divided by the
square root of the number of seeds. Negative values favor the left-hand
entry. Compare each ablation with its own filter's control. The pooled
spread–skill ratio is the square root of the sum of squared RMS spreads
divided by the sum of squared RMSEs, with both sums inside the square root.
Two seeds provide an initial replication check. Statistical precision is
limited and the dates and nodes cannot substitute for independent seeds.

## Retrospective surface uncertainty check

The [innovation diagnostics](evidence/pig-analysis-diagnostics.csv) contain
forecast residuals before each surface update. All 1,407,198 active entries
in the frozen observation-error array had a standard deviation of 0.1 m.
For residual $d$ and forecast ensemble variance $P$ at observed nodes,
fit $c=(\overline{d^2}-0.1^2)/\overline{P}$ over years 15–39.
For years 41–65 calculate $\sqrt{\overline{d^2}/(c\overline{P}+0.1^2)}$.
The unadjusted value uses $c=1$. A ratio near one indicates consistency
of these pooled second moments.

| Filter | Fitted variance multiplier | Before | After |
| --- | ---: | ---: | ---: |
| Revised EnKF | 0.03499 | 0.191 | 1.014 |
| LETKF | 0.03210 | 0.197 | 1.087 |

This retrospective split uses one trajectory. No ensemble, gain or RMSE
changed. These multipliers apply only to the observation-space diagnostic.
They do not establish a calibrated state ensemble, spatial reliability or
forecast coverage. Test a live change on distinct seeds and check RMSE,
signed bias and spread for each field before recommending a new default.

## Reproduction

Set `source` to the clean ICESEE checkout and `storage` to the PACE
project directory containing the original runs. Use a new case path per
variant and seed. The following commands reproduce one full pair with
the project environment active and ICESEE on the Python import path.

```bash
pace="$source/applications/icepack_model/examples/idealized_pig/pace"
case_dir="$storage/pig82-study-137-control"
python "$pace/prepare_pig_melt_experiment.py" --source "$source" --case "$case_dir" \
    --frozen "$storage/pig82-enkf-spread125-truthfree-20261218" --study-seed 137 --variant control
enkf=$(sbatch --parsable "$pace/pig_melt_experiment.sbatch" "$source" "$case_dir" enkf)
letkf=$(sbatch --parsable "$pace/pig_melt_experiment.sbatch" "$source" "$case_dir" letkf)
sbatch --dependency="afterok:$enkf:$letkf" --kill-on-invalid-dep=yes \
    "$pace/pig_melt_score.sbatch" "$source" "$case_dir" "$storage/pig82-paired48-20261217" letkf
```

Supply all `scores-letkf.json` files for the same seed set to
`summarize_pig_melt_study.py`. The score file contains both revised filters.
Each variant needs a matching control for every seed. To reproduce the
offline check, use the following command for each filter.

```bash
for alg in enkf letkf; do
    python "$pace/pig_innovation_calibration.py" \
        "$source/docs/paper/evidence/pig-analysis-diagnostics.csv" --filter "$alg" --sigma 0.1
done
```

## Original runs and forecast diagnostics

PACE scoring job `17430637` checked the original EnKF (`17260170`) and
50 km LETKF (`17260171`) against the same frozen truth. The first forecasts
matched in all five fields. The [original LETKF scores](evidence/pig-original-letkf-y35.json)
cover the 11 committed analyses through year 35. The last saved model state
was at year 36.95. The year-37 analysis was rejected and is excluded.
The [original forecast and analysis diagnostics](evidence/pig-original-analyses.csv)
contain 26 EnKF and 11 LETKF dates. Each record identifies the original
diagnostic by its SHA-256 digest. The archived comparison helpers check the accepted analysis
errors and spreads against offline scores before plotting.

| Year 35 | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) |
| --- | ---: | ---: | ---: |
| Original EnKF | 4.868 | 0.972 | 5.062 |
| Original LETKF | 16.276 | 5.264 | 4.744 |
| Revised EnKF | 1.260 | 0.336 | 1.179 |
| Revised LETKF | 1.176 | 0.579 | 1.212 |

The two original runs already differed in their update methods and the
LETKF radius changed from 50 to 20 km in the revision. These comparisons
cannot isolate a localization effect.

## PACE run record, 21 December 2026

All six pilot jobs at revision `9ca8106` completed three steps and two
analyses with four members on four ranks. The first forecasts matched
exactly between filters in all five fields within each pair. All three
pairs had distinct first thickness forecasts. Each checkpoint retained
members 0–3, the accepted analyses respected the 30 m floor, and the
diagnostics reported no access to truth. These checks verify execution.

| Pilot | Seed | EnKF job | LETKF job | First forecast thickness RMS spread (m) |
| --- | ---: | ---: | ---: | ---: |
| Control | 137 | 17430452 | 17430453 | 0.095 |
| Geometry and shifted melt | 137 | 17430448 | 17430449 | 4.515 |
| Geometry and shifted melt | 211 | 17430450 | 17430451 | 6.090 |

The first full replications use the control variant, 16 ranks per filter
and one annual checkpoint. For each filter the only configuration changes
from the completed experiment were the two seed settings and file paths.
The original observation file was copied byte for byte. The archived
comparison uses base seed 42 and seed 1. These replications set both seed
keys to the value in the table. Each pair has a separate scoring job
dependent on successful completion of both filters. No accuracy threshold
is applied when selecting pairs.

| Seed | EnKF job | LETKF job | Paired score |
| ---: | ---: | ---: | ---: |
| 137 | 17430558 | 17430569 | 17430570 |
| 211 | 17430571 | 17430572 | 17430573 |

The simulation source is `letkf-r3-study-9ca8106` in project storage.
The two case directories are `pig82-study-9ca8106-137-control` and
`pig82-study-9ca8106-211-control`. Summary job `17430597` depends on both
scores. Its output directory is `pig82-study-9ca8106-summary`.
The job identifiers record submission only. The notebook uses completed
experiments and excludes these replications until the scores are verified.

## Long-term estimation, 21 December 2026

The large reductions relative to the original EnKF coexist with rising
errors within the revised runs. Each value below is the square root of the
mean squared error across equally weighted nodes and saved dates. The first
two periods each have 13 analysis dates. The last covers the four free
forecasts at years 70, 75, 80 and 82. These are the completed runs with the
original seed settings, scored with the archived time convention.

| Filter | Field | Years 15–39 | Years 41–65 | Free forecasts |
| --- | --- | ---: | ---: | ---: |
| Revised EnKF | Thickness (m) | 1.003 | 1.583 | 4.946 |
| Revised EnKF | Surface (m) | 0.291 | 0.318 | 1.094 |
| Revised EnKF | Melt (m/yr) | 0.833 | 2.208 | 2.332 |
| LETKF | Thickness (m) | 0.827 | 1.264 | 4.728 |
| LETKF | Surface (m) | 0.467 | 0.612 | 1.036 |
| LETKF | Melt (m/yr) | 0.867 | 2.005 | 2.098 |

### Time convention and spatial concentration

PACE job 17431344 reproduced the archived RMSE for both filters at all
30 dates using the 48 members at each checkpoint. The frozen reference
saves the melt applied during step k at k+1. Native depth-law estimates
at k use the geometry at k. For the [time-aligned comparison](evidence/pig-melt-timing.csv)
we therefore compare estimated melt at k to forcing stored at k+1.
Thickness and surface keep their original time indices. The last reference
column is at year 82, so the final aligned comparison is year 80. At year
82 the historical metric uses the reference forcing from 0.05 years earlier.
The audit checks reference identity, the first two forcing columns, and
the maximum of each successive field against the prescribed ramp.

At year 53, time alignment changed the EnKF melt RMSE from 3.112 to 3.094
m/yr and the LETKF value from 2.837 to 2.857 m/yr. On that date, some
members had zero melt and others had positive melt at 2,165 of 54,123
nodes for EnKF and 1,802 for LETKF. These nodes accounted for 99.989%
and 99.999% of spatial squared melt error, and 88.0% and 59.0% of
thickness squared error, respectively. The node set is computed separately
for each filter and time. These are node counts, not fractions of glacier
area. A zero melt value alone cannot identify grounded ice. Also record
where all members agree on melt activity and disagree with the reference.
A narrower ensemble can reduce disagreement while making that error worse.

### Matched test of relaxation to prior perturbations

The retrospective surface check above and the concentration of melt error
motivate testing less retention of forecast perturbations. Relaxation
and model error have distinct effects on ensemble uncertainty, as discussed by
[Whitaker and Hamill (2012)](https://journals.ametsoc.org/view/journals/mwre/140/9/mwr-d-11-00276.1.xml).
For thickness and melt the control uses 90% prior anomalies and 10% analysis
anomalies. The sensitivity uses 60% and 40%. This exploratory coefficient
was chosen before scoring the new seeds. This operation preserves the
analysis mean before bounds and physical rebalancing. Changes to the mean
can arise through those operations and through subsequent forecast cycles.

The 48-member simulations use 16 ranks per filter. Both observations and
the full parameter sets were checked against each same-seed control,
allowing the weights, diagnostic export and output/input paths to change.
The same observation file is used for both seeds. Each new run also saves
pre-update means for offline scoring. The solver has no access to the
synthetic truth. An update is scored only after its forecast archive hash
matches both the committed checkpoint and the analysis diagnostic.

1. Compare each seed and filter to its own control. Primary outcomes are
   thickness RMSE pooled over years 41–65 and over the four free forecasts.
   Retain per-seed results, surface and melt RMSE, bias, spread relative to
   error, activity disagreements and the year-65 and year-82 endpoints.
   Report any tradeoffs. Two seeds sharing one observation realization
   provide a preliminary sensitivity test.
2. At each update, subtract balanced analysis RMSE from prior forecast
   RMSE on the same date. Positive values measure immediate improvement.
   Separately subtract each analysis RMSE from the next prior RMSE to
   measure regrowth over 25 intervals. For melt these comparisons use
   time-aligned forcing. The earlier controls lack pre-update means.
3. Compare early and late errors within each run. A smaller error than
   the control can coexist with an upward trajectory. Starting farther
   from the reference cannot establish an improvement. No monotonicity
   constraint, truth-dependent gain or truth-based restart is used.

| Variant | Seed | EnKF job | LETKF job | Paired score |
| --- | ---: | ---: | ---: | ---: |
| Three-step pilot, moderate relaxation | 137 | 17431432 | 17431433 | — |
| Three-step pilot, uncertain background and moderate relaxation | 137 | 17431434 | 17431435 | — |
| Full moderate relaxation | 137 | 17431495 | 17431574 | 17431575 |
| Full moderate relaxation | 211 | 17431497 | 17431576 | 17431577 |

The four pilots completed with four members, three checkpoints, two
verified forecast archives each, finite fields and a 30 m thickness floor.
The first forecast matched in all five fields within each filter pair.
The shared-geometry pilot reproduced the earlier control's first forecast.
The uncertain-background pilot drew a common smooth error in addition to
independent member errors. Each draw used a nominal 5 m SD and 20 km
correlation length with a taper near the floor. First forecast thickness
RMS spread was 4.511 m compared with 0.095 m for shared geometry. The
initial inflow, bed and underlying melt profile remain fixed. The pilots
check execution only. The full runs use the shared starting geometry.

Full solver source is pinned to 75f7925. Case names follow
`pig82-long-75f7925-<seed>-moderate-rtpp`. Use `pig_long_term_summary.sbatch`
with an analysis checkout, the frozen baseline and alternating paths to
the control and moderate-relaxation directories for both seeds. It checks
the first forecast across treatments and reproduces the earlier controls
before computing the time-aligned diagnostics.

Other available sensitivities are `background` and `background-moderate-rtpp`
for a matched uncertain prior, `centered-noise` for zero ensemble-mean
melt amplitude innovations before masking or clipping, and `local-limits`
for local handling whenever a global thickness constraint would attenuate
the update. Centering rescales noise by the square root of N/(N−1) and
induces negative pairwise correlation. None of these settings change the
production defaults or the full moderate-relaxation runs.

The joint PACE summary job `17431596` depends on successful completion of
all four paired scores (`17430570`, `17430573`, `17431575`, `17431577`).
The analysis checkout is `letkf-r3-long-ee0d120`. Its expected report path
is `pig82-long-ee0d120-summary/report-17431596/long-term.json`.
Submission establishes no accuracy result. The archived melt activity panel
uses the completed archived runs only.

### Surface forecasts through year 63

The [figure](figures/pig-surface-innovations-y63.pdf) shows the RMS
difference between the prior ensemble mean surface and each incoming
survey. The [diagnostic snapshot](evidence/pig-surface-innovations-y63.csv)
records the 25 matched surveys, job identifiers and diagnostic hashes for
all eight runs. Year 15 precedes any treatment effect. Both filters and
both weights produced identical forecasts for all five fields at that
date within each seed. The two periods in the figure each contain 12
subsequent surveys, with 54,123 nodes per survey.

From years 17–39 to years 41–63, the pooled RMS difference fell by 23.0%
and 8.5% for the 60% EnKF runs and 21.5% and 20.6% for the 60% LETKF runs
(seeds 137 and 211, respectively). It increased by 24.9–35.0% for the 90%
controls. The initial drop contributes to this difference. The trajectories
fluctuate after year 29, including a rise to 0.397 m at year 43 in EnKF
seed 211. Measurement noise contributes to these discrepancies. Assess
state RMSE against the independent scoring file separately, especially
after the last surface survey.
