# When should the first elevation survey change the melt estimate?

## Protocol before rerunning the first survey

In the [displaced-background experiment](pig-background-skill.md),
the first EnKF analysis of the 100 m cases gives melt amplitudes of
113.88 and 2.42 m/yr for the same reference amplitude of 34.63 m/yr.
The errors have opposite signs. A larger spread alone cannot tell us
whether the elevation innovation mainly reflects geometry or melt.
[Jung, Xue and Zhang (2010)](https://doi.org/10.1175/2009MWR2748.1)
found that early parameter updates could be harmful while the atmospheric
state was still inaccurate in simulated radar assimilation. We test
a related idea on a glacier. Elevation, ice motion and thickness all
matter for interpreting melt, as illustrated by the mass balance
calculation of [Wei et al. (2020)](https://tc.copernicus.org/articles/14/1399/2020/).

We restore the eight 48-member ensembles at year 14. For each first
survey, retain the regular thickness analysis, diagnostic surface and
velocity solve. Project each member's **forecast** melt onto the
unit-amplitude depth law over its forecast floating area using the
model's finite-element integral. Apply that amplitude on the new
floating area. Thus the mask may change immediately, even when the
rate parameter is held. Retain the resulting amplitude in the trend
history. From the second survey onward use ordinary joint updates.
Nothing in this rule queries the synthetic reference or adjusts the
hold length based on a score. All regular runs keep their existing policy.

Use the same 16 ranks and observation file. Verify unchanged year-15
geometry and velocity, and compare the forecast just **before** the
year-17 survey. The primary endpoint is year-17 prior thickness RMSE for
the two 100 m EnKF runs. Report both seeds. Also score the 10 m cases,
both LETKF cases per scale, the intervening years and the six surveys
through year 25 to check for displaced errors. For 100 m seed 137
rerun the usual update in both filters to year 17 as restart controls.
A result that depends on displacement, filter or seed will be reported
as conditional. Even a consistent improvement in this short experiment
cannot establish performance through year 82.

As an observation-only diagnostic, score the saved **pre-update** mean
elevation against each incoming survey. Compute RMS residual, signed
forecast minus observed mean and RMS residual in units of reported
measurement standard deviations. At the first survey also divide each
innovation by the square root of summed prior and measurement variances
using the matched open ensemble. These are marginal checks. Spatial
correlation prevents treating nodes as independent trials. This check
uses no synthetic truth. The same survey subsequently enters the update,
so this is sequential prediction rather than permanent withholding.

## Replication design fixed after the first two year-17 scores

The two exploratory 100 m starts showed lower EnKF thickness RMSE before
the second survey when the first melt update was deferred. LETKF errors
increased slightly. Test the EnKF finding on two additional sampling
seeds, 307 and 401, with no change in amplitude rule, geometry scale,
inflation, localization or survey file. Run the first 14 years once per
seed on 24 ranks and fork both policies from the same 48-member state.
Compare pre-update thickness RMSE at year 17 within each pair. Report
both regardless of direction. Check year 19, survey residuals, speed,
melt and the flotation contour as secondary outcomes. The same reference
and observation errors are reused. These additional seeds check sensitivity
to ensemble draws only. They do not create independent glacier scenarios.

## Results for the original sampling seeds

The ordinary-update replays for seed 137 reproduced all five fields
exactly for all members at years 15, 16 and 17. All eight deferrals
preserved thickness, surface and both velocity components exactly at
the first analysis. A changed melt field was the only immediate
difference among the five tracked variables. This isolates the treatment
at year 15. The subsequent changes include dynamical feedback and the
effect of retaining the deferred amplitude in the trend history.

The pairs below show ordinary update → deferred update. The first and
last thickness columns use the synthetic reference. The middle column
compares the saved forecast with incoming surface elevation, including
its measurement error. All three are RMSE in metres **before** the
indicated survey.

| Scale | Seed | Filter | Thickness at 17 | Elevation at 17 | Thickness at 25 |
|---|---:|---|---:|---:|---:|
| 10 m | 137 | EnKF | 1.501 → 1.831 | 0.436 → 0.504 | 0.938 → 0.754 |
| 10 m | 211 | EnKF | 3.657 → 1.585 | 0.602 → 0.451 | 0.552 → 0.994 |
| 10 m | 137 | LETKF | 0.985 → 1.659 | 0.360 → 0.418 | 0.519 → 0.612 |
| 10 m | 211 | LETKF | 1.033 → 1.400 | 0.358 → 0.403 | 0.542 → 0.898 |
| 100 m | 137 | EnKF | 18.133 → 6.263 | 3.461 → 2.905 | 2.617 → 2.045 |
| 100 m | 211 | EnKF | 8.222 → 3.204 | 2.232 → 1.963 | 1.131 → 1.017 |
| 100 m | 137 | LETKF | 7.139 → 7.265 | 2.834 → 2.844 | 3.457 → 3.441 |
| 100 m | 211 | LETKF | 11.582 → 11.624 | 10.677 → 10.697 | 1.700 → 1.845 |

![Impact of the first amplitude update on the year-17 and year-25 forecasts](figures/pig-followup-first.png)

For 100 m EnKF, deferring the first amplitude update reduced year-17
thickness RMSE by 65.5% and 61.0% and reduced melt RMSE from 9.91 to
1.07 and from 4.21 to 0.98 m/yr. Incoming elevation residuals were
smaller at every follow-up survey in these two cases. The benefit is
smaller at year 25. The year-25 pre-update melt error increases in one
case, and the post-update thickness error increases in the other.
At 10 m the EnKF response changes sign across seeds. All four LETKF
forecasts have larger thickness RMSE at year 17 with deferral.

The RMS of the first normalized innovation was 0.63 and 0.83 at 10 m,
compared with 6.12 and 5.11 at 100 m. In the latter cases 37.8% and
26.5% of observed nodes had absolute normalized innovations above three.
This describes an observable mismatch between the predicted surface and
the survey. It does not identify its cause. The EnKF applied a global
melt update to these residuals. LETKF already localized them. The
different responses are consistent with excessive sensitivity of the
global parameter update, but changing the whole filter also changes
the analysis transform. These four cases cannot determine an automatic
trigger threshold.

## Verification and provenance

The [annual states](evidence/pig-first-melt.csv) and
[pre-update survey scores](evidence/pig-arriving-surveys.csv) are
keyed to the [original states](evidence/pig-background-physics.csv).
Preparation and integration used `bad4e44`, offline physical verification
used `11b395c` and the survey-only comparison used `968bd65`. The
analysis-enabled models loaded a file containing the external surveys.
They never loaded the truth trajectory.

| Scale | Seed | Treatment | EnKF job | LETKF job | Scoring job |
|---|---:|---|---:|---:|---:|
| 10 m | 137 | Defer | 17848304 | 17848305 | 17848368 |
| 10 m | 211 | Defer | 17848299 | 17848300 | 17848366 |
| 100 m | 137 | Defer | 17848297 | 17848298 | 17848365 |
| 100 m | 211 | Defer | 17848301 | 17848302 | 17848367 |
| 100 m | 137 | Replay | 17848306 | 17848307 | 17848369 |

Job 17848454 verified 48 forecast and incoming-survey pairs. Jobs
17849516 and 17849517 were partial checks. The archive excludes both.
Use `python scripts/benchmarks/archive_pig_first.py` to verify the
published tables. Supply the directory containing `score-ids.txt`,
`next-id.txt` and the six score CSVs to rebuild from the PACE record.

## Replication on new 100 m EnKF starts

Both new runs improved on the primary outcome. Across seeds 307 and
401, prior thickness RMSE at year 17 fell from **7.23 to 3.87 m** (46%).
At year 19 it fell from 6.16 to 1.96 m (68%). These are square roots of
the mean of the two squared RMSEs. The original two seeds motivated the
experiment and are excluded from those estimates.

| Seed | Year | Thickness (m) | Elevation residual (m) | Melt (m/yr) | Speed (m/yr) | Contour distance (m) |
|---|---:|---:|---:|---:|---:|---:|
| 307 | 17 | 6.175 → 4.456 | 2.645 → 2.593 | 2.362 → 0.895 | 19.43 → 13.52 | 59.41 → 63.70 |
| 307 | 19 | 3.052 → 1.559 | 0.809 → 0.711 | 1.510 → 0.534 | 8.56 → 6.95 | 57.55 → 57.63 |
| 401 | 17 | 8.148 → 3.183 | 1.102 → 0.763 | 4.251 → 1.182 | 5.86 → 15.86 | 87.90 → 113.27 |
| 401 | 19 | 8.159 → 2.295 | 1.126 → 0.766 | 4.326 → 1.047 | 10.43 → 6.68 | 72.81 → 82.09 |

The arrows compare joint and deferred updates. Thickness and melt use
the prior ensemble mean and the reference. Elevation uses the same
prior and the arriving survey. Speed RMSE and mean contour distance
use the **analysis after** each survey. Those two diagnostics reveal a
tradeoff. Speed error increased sharply at year 17 for seed 401. The
estimated flotation contour was farther from the reference at both
dates for both seeds. Delaying a parameter update can improve a
prediction without improving every component of the next analysis.

![Thickness and melt predictions in the four 100 m EnKF pairs](figures/pig-followup-replication.png)

At year 15 only the melt field changed between paired analyses.
The inferred amplitude changed from 18.30 to 31.51 m/yr for seed 307
and from 2.26 to 28.56 m/yr for seed 401. The reference was 34.63 m/yr.
All four seeds improved in thickness and melt at years 17 and 19.
Initial thickness RMSE was 106.23 and 122.45 m for the new starts.
Maximum initial member speeds reached 23.8 and 46.7 km/yr, respectively.
These are deliberately severe stress tests sharing one survey realization.
The two new trajectories end at year 19. They do not establish a
long-range benefit or a policy for LETKF.

The [20 annual records](evidence/pig-enkf-replication.csv) include the
six survey comparisons per seed, the initial and year-14 manifests,
and the largest member differences at the first update. Preparation and
execution used `47b6098` on 24 ranks. Job 17849705 at `0361abb` verified
the input and checkpoint identities and equality of the first priors.

| Seed | Parent through 14 | Joint update | Deferred update |
|---|---:|---:|---:|
| 307 | 17849667 | 17849670 | 17849671 |
| 401 | 17849668 | 17849672 | 17849673 |
