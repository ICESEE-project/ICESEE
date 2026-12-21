# Pine Island Glacier melt forecasts with an evolving floating mask

The [results notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)
now shows the 60% relaxation runs. The figures below preserve the earlier
82-year experiment. The [paired study](pig-paired-study.md)
describes replication, sensitivities and an offline uncertainty check.

## Completed 82-year comparison

Both filters completed all 1,640 model steps, including 17 years without
observations. At year 82, LETKF reduced thickness RMSE by 11.2%, surface
RMSE by 9.0% and melt RMSE by 7.3% relative to the revised EnKF. These
differences are much smaller than the gains from changing the forcing and
uncertainty model in the EnKF. The latter comparison changed several
settings together and cannot isolate their individual contributions.

| Year | Filter | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) |
| ---: | --- | ---: | ---: | ---: |
| 65 | Original EnKF | 24.425 | 3.362 | 20.910 |
| 65 | Revised EnKF | 1.886 | 0.214 | 1.893 |
| 65 | LETKF | 1.806 | 0.550 | 1.670 |
| 82 | Original EnKF | 73.691 | 15.243 | 28.076 |
| 82 | Revised EnKF | 5.470 | 1.303 | 2.447 |
| 82 | LETKF | 4.860 | 1.186 | 2.269 |

![Pine Island Glacier analysis and free forecast errors and spread ratios](figures/pig-melt-comparison.png)

The [figure](figures/pig-melt-comparison.pdf) uses logarithmic vertical axes.
Markers show 26 analyses and four free forecasts at years 70, 75, 80 and
82. Lines connect sampled dates. Run
`python scripts/benchmarks/plot_pig_melt_comparison.py` from the repository
root to regenerate it from the [paired scores](evidence/pig-paired-y82-17395118.json).

**The ranking depends on the field and date.** Compared with revised EnKF,
LETKF had lower thickness RMSE at 22 of 26 analyses and lower melt RMSE
at 18. Revised EnKF had lower surface RMSE at 25 of 26 analyses. The
mean of the 26 surface RMSEs was 0.290 m for revised EnKF and 0.525 m for
LETKF. At the four free-forecast dates LETKF had lower thickness, surface
and melt RMSE on two, three and four dates respectively. The year-82
advantage does not establish a uniformly better filter.

**Uncertainty remains poorly calibrated.** At year 82 revised EnKF and
LETKF thickness RMS spreads were 12.683 and 11.364 m, both more than
twice the corresponding error. Their signed thickness biases were +0.012
and +0.081 m. The original EnKF had too little late spread. Both revised
ensembles have excess spread in this experiment. Multiple seeds, an
independent prior and withheld measurements are needed to assess robustness.

**Numerical recovery.** The 20 km LETKF completed both previous failure
dates. At year 23 the full update was accepted to numerical precision.
At year 37 local limiting affected four of 54,123 nodes with a minimum
factor of 0.291. Across the 26 analyses, local limiting occurred 15 times,
affected at most 26 nodes in one analysis and never suppressed an update
entirely. Both filters retained the 30 m thickness floor at all scored
dates. The new melt model also changed the forecasts, so the comparison
does not isolate the effect of the limiter.

**Checks and retained evidence.** The [EnKF scores](evidence/pig-enkf-y82-17395116.json)
exactly reproduced all 26 prior analysis scores. The paired scorer reproduced
the EnKF and original baseline values at all 30 dates. Both filters had
identical first-forecast digests for all five fields, used the same physical
inputs and surface observations, and reported no truth access in their
52 analysis records. Both final checkpoint manifests contain member IDs
0–47 exactly once. The [analysis diagnostics](evidence/pig-analysis-diagnostics.csv)
record surface innovations, melt amplitudes and slopes, and increment limits.
Blank limit columns indicate which of the uniform or local policies was
inactive. Recomputing slopes from each filter's previous and current
accepted means reproduced all 52 values. LETKF entered the free forecast
at 83.785 m/yr with a slope of +0.996 m/yr². Its final analysis had RMS
surface innovation 0.523 m against 1.999 m expected.

## What failed in the earlier EnKF

The 48-member EnKF remained numerically stable and improved on the
no-assimilation control. Its late thickness spread was much smaller than its
error. During the 17 years after the last analysis, its mean melt across all
mesh nodes stayed near 4.57 m/yr while the synthetic reference increased
from 8.06 to 11.55 m/yr. All reference comparisons here are retrospective.

| Quantity | Year | Inflation 1.15 | Inflation 1.25 |
| --- | ---: | ---: | ---: |
| Thickness RMSE (m) | 65 | 24.43 | 26.98 |
| Thickness RMS ensemble SD (m) | 65 | 1.22 | 0.68 |
| Surface RMSE (m) | 65 | 3.36 | 3.60 |
| Thickness RMSE (m) | 82 | 73.69 | 74.09 |
| Surface RMSE (m) | 82 | 15.24 | 15.29 |

The [scored data](evidence/pig-enkf-inflation.csv) contain 180 records.
Each row describes one date, variable and inflation setting. RMSE and
signed bias use the ensemble mean minus the reference. Spread is the square
root of the mean sample variance. All means weight nodes equally. Thickness
and surface use metres, basal melt uses m/yr. Stage columns are empty on
forecast-only dates. PACE job `17394195` verified the 26 analysis dates and
years 70, 75, 80 and 82 against the saved checkpoints. Increasing inflation
raised thickness RMSE on 20 of 26 analysis dates and surface RMSE on 19,
while reducing melt RMSE on 22. Dates are serially dependent.

At year 15 the original thickness RMS spread went from 8.036 m before
assimilation to 0.321 m after the raw analysis and 7.188 m after controls.
Melt spread went from 1.444 to 0.0058 to 1.300 m/yr. With relaxation to
prior perturbations (RTPP) of 0.9 applied after inflation, the direct
coefficient on raw anomalies changes from 0.115 to 0.125. This explains
the weak immediate response to the larger multiplier. Nonlinear dynamics
and subsequent controls also affect the later spread.

Both earlier runs used `estimated_field`. A formerly grounded node can
start floating with zero stored melt. After year 65 there were no further
analysis increments or observation-scheduled model perturbations to populate
the field. This mechanism is consistent with the observed bias. The
experiment below changes multiple assumptions together and cannot attribute
the bias to one cause.

## Forecast and analysis

[NCAR DART](https://docs.dart.ucar.edu/en/latest/guide/inflation.html)
distinguishes forecast and analysis sources of error. [ECMWF's ensemble
assimilation study](https://www.ecmwf.int/en/elibrary/73929-representing-model-error-ensemble-data-assimilation)
motivates representing forecast uncertainty separately from observation
uncertainty. Here we perturb an uncertain ice-shelf forcing. The ice-specific
model, time scales and bounds below are experimental choices.

1. Keep each member's initial draft as a fixed control profile. The unit
   profile is zero at drafts shallower than 450 m, ramps linearly to one
   at 500 m and remains one at greater depth. Multiply by the member's
   current floating mask. The warm chronology is inactive for this profile.
2. For analyzed melt field $m$ and pre-update unit profile $b$, estimate
   amplitude $a=\int m b\,dA/\int b^2\,dA$ using finite-element integrals.
   Refuse zero support. Apply the recovered amplitude on the updated mask.
   Fitting against newly expanded support would include zeros where no
   melt had been carried. This correction applies to the depth-law option.
3. After an accepted analysis, retain the ensemble mean of the bounded
   member amplitudes. Use zero drift until three dates are available.
   Compute the [Theil–Sen slope](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.theilslopes.html)
   from the most recent six or fewer accepted means, clipping the median
   pairwise slope to ±3 m/yr². Apply it only to subsequent physical time
   increments. Continue the final slope beyond year 65. Checkpoint the
   dated means and verify their times and bounds before restart.
4. Add one spatially coherent stationary AR(1) increment per member per
   0.05-year step with marginal SD 0.05 m/yr, correlation time 2 years and
   lag-one correlation exp(−0.05/2). Use the unit profile to distribute it.
   In the absence of clipping this gives about 1.72 m/yr SD for the sum of
   40 increments. The value is specific to this time step. Recalibrate
   when changing the time grid. Keep amplitude in [0, 120] m/yr.
5. Use inflation 1.15, the shared initial geometry, original seed 42, 30 m
   thickness floor and 3 m projection limit. Use the [adaptive increment
   policy](adaptive-analysis-recovery.md) in both filters. The stochastic
   EnKF uses collocated thickness updates and a global melt update. LETKF
   uses a 20 km outer cutoff for the Gaspari–Cohn taper. Both project their
   melt fields to a single amplitude per member after analysis.

This low-dimensional prior assumes a known spatial shape and a shared
initial geometry. It cannot represent the full variability documented by
[Shean et al. (2019)](https://tc.copernicus.org/articles/13/2633/2019/tc-13-2633-2019.html).
The reference also uses the fixed initial draft. This makes the experiment
a matched synthetic sensitivity. A real-data test will require uncertain
initial geometry, independent evaluation and sensitivity to the melt profile,
trend persistence and observation-error correlations.

## What is measured

The model reads the frozen surface observations and their errors. It has
no input path to the truth trajectory and uses zero prescribed amplitude
drift. The offline scorer reads the existing synthetic reference. No new
truth run is required. The 48 members run on 16 ranks with one model rank
per member at a time. Each filter advances 1,640 steps over 82 years with
54,123 surface values every two years from year 15 to 65 inclusive.

Following [DART observation diagnostics](https://github.com/NCAR/DART/blob/main/guide/creating-obs-seq-real.rst),
compare observations to the forecast **before** each analysis. For each row,
let $d=y-\overline{Hx}$ and $v=\mathrm{var}(Hx)+\sigma_o^2$. Report
mean innovation, RMS innovation, square root of mean $v$, mean $d^2/v$
and counts of valid and nonfinite rows. These are marginal checks. Spatial
correlation precludes treating the row count as independent degrees of
freedom. A small analysis residual alone does not demonstrate forecast skill.

The comparison uses identical physical inputs, observation values, errors,
time grids and seeds. The scorer requires exact first-forecast field digests
between the **new** filters. The previous 1.15 run used a different model
error policy, so it is a sensitivity baseline. The full LETKF job depends
on both thickness and surface RMSE being strictly below that baseline at
years 65 and 82 for EnKF. This screening rule selects a synthetic case and
does not demonstrate generalization or statistical significance. Any paper
comparison must include the earlier unsuccessful runs, spread, signed bias,
the full error trajectory and the 17-year free forecast. The [scaling
measurements](letkf-strong-scaling.md) are separate from accuracy.

## Forecast-only comparison before the first observation

The offline [checkpoint scores](evidence/pig-preanalysis-17395266.json)
from job `17395266` use the same mesh permutation, archived reference and
48 member IDs for both runs. Each entry below is the original field forecast
followed by the depth-law forecast. Neither run had assimilated observations
at these dates.

| Year | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) |
| ---: | ---: | ---: | ---: |
| 1 | 0.0721 → 0.0301 | 0.0233 → 0.0183 | 0.1805 → 0.0973 |
| 2 | 0.2583 → 0.1522 | 0.0695 → 0.0382 | 0.3618 → 0.2131 |
| 3 | 0.5627 → 0.3623 | 0.1296 → 0.0532 | 0.5120 → 0.3098 |

The year-3 thickness RMS spread was 3.662 m and 3.646 m respectively.
Both exceed the corresponding errors. Early improvement in the ensemble
mean does not establish calibration. This comparison tests the combined
forcing and noise changes before the first analysis at year 15. The
learned trend cannot contribute until after the year-19 analysis.

## First three EnKF analyses

[Offline scoring job 17398624](evidence/pig-enkf-y19-17398624.json)
verified the original 1.15 and revised EnKF at all three committed analysis
dates. Each pair gives the original and revised ensemble-mean RMSE after
diagnostic balance. The last two columns describe the revised forecast
before assimilation.

| Year | Thickness (m) | Surface (m) | Melt (m/yr) | Surface RMS innovation / expected RMS (m) | Mean squared standardized innovation |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 2.977 → 0.567 | 1.733 → 0.161 | 1.540 → 0.466 | 1.426 / 2.877 | 0.386 |
| 17 | 1.615 → 0.686 | 0.455 → 0.239 | 1.799 → 0.540 | 0.413 / 2.954 | 0.264 |
| 19 | 1.176 → 0.999 | 0.301 → 0.281 | 2.074 → 0.565 | 0.523 / 3.145 | 0.264 |

Each event included 54,123 finite surface rows. All nine errors improved
relative to the original run, but the thickness and surface advantages
narrowed. The revised year-19 thickness RMS spread was 7.602 m against
0.999 m error. The innovations also suggest excessive early spread.
The analyzed amplitudes were 34.599, 37.223 and 37.601 m/yr. The first
learned slope of +0.751 m/yr² applies after year 19. These three analyses
therefore cannot establish its contribution to forecast skill.

## First analyses after trend activation

[Scoring job 17400103](evidence/pig-enkf-y25-17400103.json) reproduced the
first three scores exactly. The next three comparisons use the same original
and revised EnKF runs. The slope in each row applies to the next forecast.

| Year | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) | Next slope (m/yr²) |
| ---: | ---: | ---: | ---: | ---: |
| 21 | 1.308 → 0.845 | 0.201 → 0.225 | 2.383 → 0.576 | 0.756 |
| 23 | 1.419 → 1.064 | 0.202 → 0.569 | 2.601 → 0.487 | 0.799 |
| 25 | 1.752 → 0.710 | 0.263 → 0.231 | 2.830 → 0.570 | 0.933 |

Thickness and melt errors decreased relative to the baseline at each date.
Surface error increased at years 21 and 23, then fell below the baseline
at year 25. At year 23 the revised surface bias was only +0.0045 m despite
0.569 m RMSE. Examine spatial residuals before attributing this discrepancy
to a uniform offset. At year 25, the thickness safeguard scaled the increment
by 0.9594 and the minimum balanced thickness remained 30 m. The surface
RMS innovation of 0.500 m was still well below the expected 3.265 m.
This EnKF result cannot establish recovery of the earlier LETKF failure
at year 23. The completed LETKF results above address that test directly.

## EnKF at the midpoint of the observation sequence

[Offline scoring job 17403567](evidence/pig-enkf-y39-17403567.json) verified
13 of 26 analysis dates and reproduced the six earlier comparisons exactly.
The revised EnKF reduced thickness and basal melt RMSE on every date and
surface RMSE on 11 of 13 dates. The exceptions were years 21 and 23.

| Year | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) | Revised thickness RMS spread (m) |
| ---: | ---: | ---: | ---: | ---: |
| 37 | 6.056 → 1.559 | 1.211 → 0.421 | 5.851 → 1.251 | 7.900 |
| 39 | 7.151 → 1.327 | 1.477 → 0.251 | 6.710 → 1.134 | 8.049 |

At year 37 the EnKF accepted 65.3% of the proposed increment and retained
the 30 m thickness floor. The learned melt trend was +1.464 m/yr² after
year 37 and +1.316 m/yr² after year 39. The earlier failure at year 37 was
in LETKF. At year 39 the surface RMS
innovation was 0.732 m against 4.574 m expected, with 54,123 finite rows.
The marked excess spread persists despite smaller errors in the ensemble
mean.

## Last EnKF analysis and start of the free forecast

[Offline scoring job 17408953](evidence/pig-enkf-y65-17408953.json)
verified all 26 paired analysis dates. The first 13 results matched the
midpoint scores exactly. Relative to the original 1.15 EnKF, the revised
run reduced thickness and melt RMSE on all 26 dates and surface RMSE on
24. The two surface exceptions remained years 21 and 23.

| Year 65 | Original RMSE | Revised RMSE | Reduction | Revised RMS spread |
| --- | ---: | ---: | ---: | ---: |
| Thickness (m) | 24.425 | 1.886 | 92.3% | 9.104 |
| Surface (m) | 3.362 | 0.214 | 93.6% | 2.431 |
| Melt (m/yr) | 20.910 | 1.893 | 90.9% | 3.434 |

All 26 forecasts had 54,123 finite surface observation rows. At year 65
the RMS innovation was 0.608 m against an expected 2.556 m and the mean
squared standardized innovation was 0.172. Ensemble spread still appears
excessive. The final update used an increment factor of 0.674 and the
minimum balanced thickness was 30 m. The last analyzed melt amplitude
was 84.444 m/yr. Its estimated trend of +0.955 m/yr² carries into the
17-year free forecast without further observations.

Both year-65 errors required by the EnKF screen decreased. The subsequent
year-82 comparison passed and released the paired LETKF. These
single-seed synthetic results do not establish real-data performance.

## PACE evidence on 20–21 December 2026

The simulation source is `e824691` and the hardened launch wrappers are
at `644c7ea`. Main was current at `7afc3c1`. Case directories relative to
the ICESEE project root are `pig48-melt-smoke-20261220-e824691` and
`pig82-melt-20261220-e824691`. The source directory is
`letkf-r3-melt-20261220-e824691`. The full observation file has SHA-256
`49678f2217bb24abdfd516af4b7682f32513c02d4bf7d3a7501d1ac4b6b25867`.
The frozen truth file has SHA-256
`b043c19f4d3b9600e3a85f8e69270489d4111f992573c71cccb21acc26cf5e19`.

| Job | Evidence |
| --- | --- |
| 17394490 | 244 tests and a four-rank input consistency probe passed on PACE. The expanded Mac run passed 277 tests with the Firedrake integration module skipped locally. |
| 17394473, 17394568 | EnKF and LETKF four-member, three-step Icepack pilots completed. Initial forecast digests agreed in h, u, v, s and melt. All three checkpoints retained the expected amplitude history. |
| 17394692 | A deliberately inconsistent third event drove amplitude to zero and trend to −3. A fresh process reproduced all 20 member-field arrays exactly. |
| 17394803 | With the pilot's own forecast surface as an artificial third event, RMS innovation was zero, amplitude 33.2187 m/yr and trend +3. All 20 restarted arrays matched exactly away from the lower bound. |
| 17394566 | EnKF completed in 10 h 07 min 54 s. |
| 17395116 | EnKF passed all four endpoint comparisons. This replaced pending job 17394567 to enforce input-check failures after environment activation. |
| 17395117 | LETKF completed in 11 h 34 min 03 s. |
| 17395118 | Paired scoring passed all 30 dates. Both filters completed 78,720 member forecasts each on the first attempt. |

The short pilots used two events at 0.05 and 0.10 years. Their respective
mean squared standardized innovations were 1.00024 and 1.00253 for EnKF,
1.00024 and 1.00008 for LETKF. Every event had 54,123 finite forecast rows.
The restart tests were software fixtures only. Early attempts `17394612`
and `17394638` exposed a required example directory name and missing
time-grid metadata in the test harness. Both were corrected.

Each case retains input hashes in `provenance.json`. The launch logs, exact
configuration, run pin, annual checkpoints and per-event diagnostics are
under `<filter>/full/`. Verified comparisons are written to
`scores-enkf.json` and `scores-letkf.json` in the case directory. A failed
accuracy screen preserves the scores. If execution stops, inspect the
last complete annual checkpoint and the Slurm exit status before continuing.
