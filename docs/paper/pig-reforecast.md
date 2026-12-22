# Pine Island Glacier forecasts from the final survey

After the last survey, accumulating correlated perturbations increased
melt uncertainty and degraded the forecasts. Bounding those perturbations
reduced pooled thickness RMSE by 15% in EnKF and 34% in LETKF. An
exploratory treatment that also modeled uncertainty in the melt trend
increased those reductions to 19% and 40%. Uncertainty calibration remains
unresolved. [See the annual error curves](figures/pig-reforecast-annual.pdf)
and [the coverage check](figures/pig-reforecast-coverage.pdf).

## Study design

The [thickness experiment](pig-thickness-flotation.md) improved the LETKF
ensemble mean, yet free-forecast thickness spread remained 5.23 times
the error. The EnKF response to contraction was unfavorable. This
experiment tests whether the stochastic melt forcing contributes to
the growth of uncertainty after observations stop.

Each run restores all 48 members at year 65 from the last accepted
analysis. We selected the EnKF 60% control and the LETKF 35% plus
flotation treatment because each had the lowest pooled forecast thickness
RMSE for its filter in the earlier experiment. Compare each treatment
to the replay of its own filter and seed. These starting ensembles differ
between filters. This is a retrospective sensitivity experiment on a
common synthetic case, with two sampling seeds and one observation
realization. It cannot establish a general ranking of the filters.

The new solver checks the parent run identity and analysis schedule,
retains all 26 completed updates and restores the most recent six analyzed
melt amplitudes to compute the existing median pairwise slope. A fresh
run ID includes the policy and the digest of the parent manifest. No
additional survey or reference state is assimilated. The forecast runs
for 340 steps of 0.05 years, with a checkpoint at each year through year
82. All runs use 16 ranks on one node with one spatial rank per model.
The melt support, depth profile, bounds and physical model remain fixed.

## Hypothesis and perturbations

Let $a=\exp(-0.05/2)$ and $z_k = a z_{k-1}+\sqrt{1-a^2}\epsilon_k$,
with independent standard normal innovations keyed by seed, member,
step and melt variable. The original model uses the correlated series
as increments. The marginal variance of their unbounded sum over $n$
steps is $s^2[n + 2\sum_{j=1}^{n-1}(n-j)a^j]$ for a stationary start.
Stationary increments can therefore produce a growing amplitude variance.

* **Replay** reconstructs the original scalar noise from step zero and
  adds $s z_k$ at every forecast step, with $s=0.05$ m/yr. Before
  clipping, the marginal SD of the sum is 1.716 m/yr over two years
  and 7.746 m/yr over 17 years.
* **Reduced** uses the same sequence, scaled by one quarter only after
  year 65. The 17-year added SD becomes 1.937 m/yr. This is a test of
  noise magnitude. Variance still grows with time.
* **Stationary** places a mean-reverting residual on the amplitude
  trajectory. Start the residual at zero at the last survey, then add
  $b(z_k-z_{k-1})$ using the future innovations. Choose $b=1.8451$
  m/yr so that $b\sqrt{1-a^{80}}=1.7157$ m/yr, matching the
  original two-year perturbation SD. The residual approaches its
  stationary distribution over time. Only its variance is bounded by
  this construction. The physical amplitude retains the existing
  clipping limits, which can interrupt exact cancellation.

These are scales of the added terms alone. The ensemble also carries
its inherited amplitude and geometry uncertainty and the learned trend.
No late reference values were used to set the scales. The distinction
between a parameter perturbation and an incremental forcing is informed
by [Ollinaho et al. on correlated parameter perturbations in the ECMWF ensemble](https://rmets.onlinelibrary.wiley.com/doi/10.1002/qj.2931).
The two-year scale and the magnitudes are choices specific to this study.

## Evaluation

Evaluate thickness and surface at years 70, 75, 80 and 82 and melt at
70, 75 and 80. The aligned melt reference stops before the year-82
estimate. Pool squares equally across 54,123 nodes, retained dates and
seeds for ensemble mean RMSE and RMS ensemble spread. Also report
signed bias and mean [empirical continuous ranked probability score](https://scores.readthedocs.io/en/stable/tutorials/CRPS_for_Ensembles.html)
(CRPS). Lower CRPS indicates a better predictive distribution. Estimate
central interval coverage as the fraction of reference values between
the linearly interpolated 5th and 95th ensemble percentiles, inclusive.
Report interval width and the fraction of nodes where all members
coincide. Ties, especially zero melt, can raise coverage substantially.
Overlapping grid nodes and time steps are dependent. Two seeds cannot
support claims of statistical significance.

Check the replay against the parent at all four evaluation dates for
every member and all five fields. Evaluate gains in thickness and surface
alongside aligned melt, CRPS and spread. A lower spread-to-error ratio
alone can reflect increased RMSE. Retain failures and report any tradeoffs.

## PACE record for December 22, 2026

Solver revision `4b0d73b285f661ef4893e7a6745744ba1baa5521`.
Cases are in `pig82-rf-4b0d73b-<seed>-<policy>` under the ICESEE project.
The solver only reads the external surveys and model inputs. The separate
scorer verifies the original reference file and uses it offline.

| Seed | Policy | EnKF | LETKF | Score |
| --- | --- | ---: | ---: | ---: |
| 137 | replay | 17483566 | 17483567 | 17483568 |
| 137 | reduced | 17483706 | 17483707 | 17483708 |
| 137 | stationary | 17483703 | 17483704 | 17483705 |
| 211 | replay | 17483715 | 17483716 | 17483717 |
| 211 | reduced | 17483712 | 17483713 | 17483714 |
| 211 | stationary | 17483709 | 17483710 | 17483711 |

The year-66 replay check is job `17483967`. Distribution audit job
`17483916` depends on all six scores. Its output directory is
`pig82-rf-4b0d73b-summary`.

At year 66 both seed 137 replays matched every member and all five
fields exactly. The maximum absolute difference was zero in thickness,
surface elevation, both velocity components and basal melt.

## Reproduction

Set `project` to the physical PACE project directory and `root` to
the clean solver checkout. For each seed and policy, prepare a fresh
case and run the existing paired solver launcher once per filter.

```bash
pace="$root/applications/icepack_model/examples/idealized_pig/pace"
case_dir="$project/pig82-rf-4b0d73b-$seed-$policy"
python3 "$pace/prepare_pig_reforecast.py" --source "$root" --project "$project" \
    --seed "$seed" --policy "$policy" --case "$case_dir"
for alg in enkf letkf; do
    sbatch --time=05:30:00 --output="$case_dir/$alg/slurm-%j.out" \
        "$pace/pig_melt_experiment.sbatch" "$root" "$case_dir" "$alg"
done
```

After each pair succeeds, submit `pig_reforecast_score.sbatch` with
the checkout, case and original `pig82-paired48-20261217` directories.
The final audit uses the two audit files from the study directory. Copy
`audit_pig_reforecast.py` into `$project/pig82-rf-4b0d73b-summary`
and run `sbatch pig_reforecast_audit.sbatch "$project" 4b0d73b` after
the six scores are available. The early check takes `--early` as an
additional argument and only requires the first year of the seed 137
replay pair.

## Primary results

All 12 primary forecasts reached year 82. Reconstructing the original
noise produced a maximum absolute replay difference of zero for every
member in all five fields at the four scheduled dates. All 36 interim
year-70 scores matched the final audit. Each of the two changes improved
both RMSE and CRPS over replay in every one of the 44 paired comparisons
of filter, seed, field and date. These contrasts share data and are
statistically dependent.

| Filter | Noise | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) | Thickness spread / RMSE |
| --- | --- | ---: | ---: | ---: | ---: |
| EnKF | Replay | 1.479 | 0.340 | 1.389 | 4.05 |
| EnKF | Quarter | 1.265 | 0.283 | 1.031 | 2.86 |
| EnKF | Bounded | 1.252 | 0.278 | 1.033 | 2.76 |
| LETKF | Replay | 1.058 | 0.238 | 1.348 | 5.23 |
| LETKF | Quarter | 0.718 | 0.154 | 0.909 | 3.84 |
| LETKF | Bounded | 0.701 | 0.148 | 0.912 | 3.59 |

The bounded residual gave the lowest pooled geometry errors in this
comparison. Quarter-strength increments gave slightly lower melt RMSE
and melt CRPS. For both filters the quarter-strength treatment recovered
most of the improvement in geometry. These results implicate the
magnitude of accumulated perturbations. They provide limited evidence
that changing the time correlation structure itself is essential.
A comparison matched on 17-year variance would help separate those
effects.

At year 82, the bounded residual reduced EnKF thickness RMSE from 1.628
to 1.271 m and LETKF from 1.166 to 0.520 m. With this policy the LETKF
error rose from 0.570 m at year 70 to 0.957 m at 75 before falling again.
The EnKF error was 0.905, 1.346, 1.423 and 1.271 m at the four
verification dates. A temporary decline does not establish that forecasts
will keep improving with lead time.

The bounded treatment increased EnKF mean signed thickness error from
+0.020 m to +0.068 m. All three policies covered more than 99.9% of
the reference values within nominal central 90% intervals on average
for each field. Spread still substantially exceeded error. This
synthetic case provides evidence of lower error and a better predictive
score, with residual bias and poor interval calibration.

## Exploratory follow-up

Job `17484748` evaluated the first three policies at year 70. Both changes
lowered ensemble mean RMSE in all three fields for each filter and seed.
Spread remained high, and about 89% of nodes had identical melt across
members. After inspecting those scores, we added a fourth policy and
a regional audit. This is an exploratory sensitivity on the same case.
The follow-up cannot serve as independent validation.

**Fitted residual.** Let $m$ be the ensemble mean amplitude at year 65,
$g$ the same slope used in the other experiments and $c(t)=m+g(t-65)$.
A member with amplitude $A$ moves to
$c(t+\Delta t)+e^{-\Delta t/\tau}[A-c(t)]$ before bounds and noise.
Use $\tau=2$ years and add one innovation of SD
$\hat b\sqrt{1-a^2}$ per full step. Internal recovery substeps advance the
deterministic term only. From the six analyzed means at years 55 through
65, estimate the variance using

$$\hat b^2=\frac{1}{5}\sum_{j=1}^5
\frac{(m_{j+1}-m_j-g\Delta t_j)^2}{2(1-e^{-\Delta t_j/\tau})}.$$

This estimate uses the variance of a difference of two stationary
residuals. Only five increments are available and they include analysis
error. The trend is common across members. After 17 years the initial
offset has weight $e^{-17/2}$, about 0.02%, before clipping. This can
produce underdispersion. The follow-up changes both the inherited
amplitude spread and innovation strength, so it cannot separate their
contributions.

Solver revision `0bf22a3b20c52c8e05065357f88236e3d59b9bd8` uses the
same preparation and run commands with hash `0bf22a3` and policy `fitted`.

| Seed | EnKF | LETKF | Score |
| --- | ---: | ---: | ---: |
| 137 | 17484904 | 17484905 | 17484906 |
| 211 | 17484907 | 17484908 | 17484909 |

The fitted audit `17484913` uses the additional flag `--fitted`. The
regional audit `17485075` takes `--regions` followed by both audited CSV
paths. For this last job, copy `audit_pig_melt_coverage.py` and the
updated audit batch script to the fitted summary directory. Score the
same nodes in each forecast by dividing the grid according to positive
and zero reference melt separately at each date. These labels enter
offline verification only. Conditional coverage within these regions is
a diagnostic. The overall Brier score averages squared differences
between member fractions with positive melt and the observed binary
outcome. The regional checks must recover the full-grid scores when
recombined using node counts.

Annual trace job `17485188` uses `--annual` with the same audit inputs
and the companion script `pig_reforecast_series.py` in the fitted summary
directory. It compares all five replay fields to the parent every year,
includes the year-65 analysis once per filter and seed, and checks the
plotted RMSE against the scored dates. The annual series is descriptive.
We retain the original evaluation dates in all pooled comparisons.

### Results with one estimated trend

In the fitted runs, residual amplitude SD ranged from 0.154 to 0.247
m/yr. Forecast RMSE declined further in both seeds and both filters.
The [regional audit](evidence/pig-reforecast-melt-regions.csv) shows why
this is insufficient evidence for deployment.

| Filter | Thickness RMSE (m) | Surface RMSE (m) | Melt RMSE (m/yr) | Melt coverage, full grid | Melt coverage, active | Active mean bias (m/yr) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EnKF | 1.201 | 0.254 | 0.710 | 94.3% | 48.2% | −0.411 |
| LETKF | 0.638 | 0.116 | 0.514 | 98.1% | 82.4% | −0.219 |

Active melt occurred at 35,824 of 324,738 node–date–seed combinations
per filter and policy. Pooling the other nodes with these can conceal
poor interval coverage. At year 80 the fitted EnKF missed every active
melt value with its central interval on both seeds. LETKF did so on seed
211. The members agreed on an incorrect binary melt classification at
zero nodes in all four treatments. Errors in magnitude remain even where
the members agree about the presence of melt. Since melt is driven by a
common scalar amplitude, an error in that scalar can affect thousands of
nodes together. Node counts do not represent independent trials.

## Second exploratory check

After the regional audit, we varied the estimated trend across members
while retaining the same fitted residual noise and mean slope. The
analysis history is the same six-point series. Let X have a constant
column and a column of centered analysis times, and let
$R_{ij}=\exp(-|t_i-t_j|/\tau)$. Use the square root of the slope diagonal
of $\hat b^2(X^T R^{-1}X)^{-1}$ as a sensitivity scale. This is the
[generalized least squares design variance](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.GLS.html) under the assumed covariance.
It approximates uncertainty around the existing median slope. It is
not a confidence interval for that robust estimator.

Place 48 normal quantiles at the midpoints of equal-probability intervals,
rescale for the target sample SD and assign them by a reproducible
permutation for each seed. Clip deviations symmetrically to preserve
the ensemble mean within the existing slope limits. Each member keeps
its slope throughout the forecast, including across restarts. This
preserves the pre-65 inputs, innovations and amplitude bounds.

| Seed | EnKF | LETKF | Score |
| --- | ---: | ---: | ---: |
| 137 | 17488337 | 17488338 | 17488339 |
| 211 | 17488340 | 17488341 | 17488342 |

Use policy `trend` at revision `4338dbd032222ea1f4f4bca287d0d6cc6c45af87`
and audit flag `--trend` (job `17488356`). Run the annual and regional
checks with all three audited CSV files in study order. The combined
jobs are `17488358` and `17488359`. Compare this method directly with
the single-trend fitted forecast on the same seeds. The principal
question is whether it improves active melt coverage at acceptable cost
in RMSE, distribution score and interval width.

### Results with member-specific trends

Run-time sample SDs of the 48 slopes were 0.03349 and 0.02801 m/yr²
for EnKF and 0.02763 and 0.02093 m/yr² for LETKF (seeds 137 and 211).
This table compares the member-trend forecasts with the corresponding
unchanged replay. Scores pool both seeds.

| Filter | Field | Replay RMSE | Member trends RMSE | Reduction | Spread / RMSE | CRPS | Signed bias |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EnKF | Thickness (m) | 1.479 | 1.201 | 18.7% | 1.61 | 0.1049 | +0.099 |
| EnKF | Surface (m) | 0.340 | 0.254 | 25.3% | 1.77 | 0.0437 | +0.031 |
| EnKF | Melt (m/yr) | 1.389 | 0.686 | 50.6% | 1.23 | 0.0281 | −0.041 |
| LETKF | Thickness (m) | 1.058 | 0.638 | 39.6% | 1.74 | 0.0492 | +0.047 |
| LETKF | Surface (m) | 0.238 | 0.116 | 51.1% | 1.83 | 0.0189 | +0.014 |
| LETKF | Melt (m/yr) | 1.348 | 0.523 | 61.2% | 1.26 | 0.0153 | −0.022 |

The primary and exploratory treatments each beat their own replay in
RMSE and CRPS on both seeds, for every scored variable and date. At
year 82 the member-trend thickness errors were 1.251 m for EnKF and
0.465 m for LETKF. The corresponding surface errors were 0.282 m and
0.096 m. Pooled thickness gains relative to replay ranged from 17.0%
to 20.7% across the two EnKF seeds and from 34.4% to 45.8% across the
two LETKF seeds. The average signed thickness error increased in
absolute value for both filters.

**Effect of varying the trend alone.** Relative to the fitted common
trend, the change in pooled thickness and surface RMSE was under
0.001 m for each filter. Melt RMSE fell from 0.710 to 0.686 m/yr for
EnKF and rose from 0.514 to 0.523 m/yr for LETKF. The full-grid melt
CRPS improved for both. Surface CRPS increased for both and LETKF
thickness CRPS increased slightly. Most of the RMSE improvement came
before introducing slope uncertainty.

| Filter | Active-melt diagnostic | Replay | One fitted trend | Member trends |
| --- | --- | ---: | ---: | ---: |
| EnKF | Coverage of 90% interval | 100% | 48.2% | 99.997% |
| EnKF | Mean width (m/yr) | 20.54 | 0.91 | 1.39 |
| EnKF | Mean bias (m/yr) | −0.198 | −0.411 | −0.411 |
| LETKF | Coverage of 90% interval | 100% | 82.4% | 100% |
| LETKF | Mean width (m/yr) | 19.81 | 0.68 | 1.07 |
| LETKF | Mean bias (m/yr) | +0.006 | −0.219 | −0.220 |

Member-specific trends brought the active-melt RMS spread / RMSE to
1.01 for EnKF and 1.08 for LETKF. Almost all the reference values fell
within the nominal 90% intervals. The near-unity RMS ratios therefore
coexist with excessive coverage. Both methods still underestimate mean
active melt. The full-grid Brier score for occurrence improved from
0.000222 to 0.000054 for EnKF and from 0.000205 to 0.000031 for LETKF.

**Decision.** Retain the bounded residual as the primary geometry result
and the member-trend runs as exploratory candidates for independent
testing. Leave standard ICESEE settings unchanged. A new test should
freeze these choices and vary the initial geometry, temporal and spatial
melt patterns, survey errors and ensemble seeds. Coverage should be
reported separately in the active area, with the full grid retained for
unconditional scores. Both analyses here use the same idealized glacier,
observation realization and prescribed spatial dependence. The strong
within-case result cannot establish operational calibration or an
intrinsic advantage of either filter.

### Annual cross-check

The final audit verified all 20 runs. Every value in all five replay
fields matched the corresponding archived member at each of 17 annual
checkpoints. Both fitted treatments had lower annual RMSE than replay
in all 200 matched field–year–seed–filter comparisons. Quarter noise
did so in 199 and bounded noise in 184. Some early errors therefore
increased even though the four-date comparison favored both primary
changes. The largest annual increase with bounded noise was 0.0345 m/yr
for EnKF melt on seed 211 at year 66.

The member-trend thickness RMSE rose from 0.340 m at the last EnKF
analysis to 1.560 m at year 77, then fell to 1.251 m by year 82.
The corresponding LETKF values were 0.076, 0.914 and 0.465 m.
These are improvements relative to the same starting ensemble under
the original forecast rule. Final thickness error still exceeds the
error at the last survey. The annual series cannot determine the reason
for the peak without a separate process attribution experiment.

## Reproducing the figures

The [run identities](evidence/pig-reforecast-runs.csv) pin the source,
parameter, observation, reference and parent hashes. The
[220 scores](evidence/pig-reforecast.csv) contain each field, year,
filter, seed and policy. The [annual traces](evidence/pig-reforecast-annual.csv)
include the final analysis and 17 free years, with 16 aligned annual
melt values after the last survey. The [regional table](evidence/pig-reforecast-melt-regions.csv)
contains both active and inactive masks. Archive verification uses
`python scripts/benchmarks/collect_pig_reforecast.py PROJECT`, where
`PROJECT` contains the PACE score reports and study summaries above.
Use `python scripts/benchmarks/plot_pig_reforecast.py` to redraw every
figure directly from the archived tables. Open the
[results notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)
to inspect the [annual errors](figures/pig-reforecast-annual.pdf),
[pooled RMSE](figures/pig-reforecast-rmse.pdf),
[spread ratios](figures/pig-reforecast-ratio.pdf),
[CRPS](figures/pig-reforecast-crps.pdf) and
[active-melt intervals](figures/pig-reforecast-coverage.pdf).
