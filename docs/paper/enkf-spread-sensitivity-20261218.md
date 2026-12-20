# PIG EnKF inflation sensitivity, 18 December 2026

The completed 48-member synthetic EnKF became underdispersed and inaccurate at
late times. To test one possible contributor, a second 82-year EnKF experiment
raises multiplicative anomaly inflation from **1.15 to 1.25**. This is a
preselected sensitivity, not a calibrated optimum or established correction.
RTPP and physical controls remain active, so effective field spread need not
increase everywhere. The existing estimated-field melt model is unchanged;
inflation alone cannot establish that its structural forecast bias is fixed.

The experiment preserves the original 48 members, 16 ranks, physical inputs,
seeds, forecast settings, observation values/errors and observation schedule.
Observation-only mode is used with source commit `5c97e69`, whereas the
original full EnKF used an earlier source revision. Short observation-only
EnKF and LETKF pilots passed exact field/stage digest comparison; the full
sensitivity's first forecast matched the baseline's recorded digests for all
five fields. The only intentionally changed scientific setting is inflation.
Its cold start still uses shared physical geometry; it is not a calibrated
uncertain prior.

The frozen input contains synthetic surface observations only, not a truth
trajectory or unobserved fields. The original observation artifact lacked
explicit times, so the 26 times were reconstructed as years 15, 17, ..., 65
from the frozen configuration and verified against the original run's 26
analysis diagnostics. Years 65–82 remain a forecast without observations.
No truth is regenerated. A separate post-run evaluator reads the existing
synthetic truth solely to compare error, bias and spread; these results are not
evidence of skill with actual measurements. Report the preselected metrics,
uniform-node weighting, physical bounds and any diagnostic failures.

PACE preparation job `17299646` feeds EnKF job `17299647` (16 ranks, 24-hour
limit), followed on success by offline validation `17299648`. Both completed
successfully: the simulation took 9 h 33 min and offline validation passed.
Outputs, provenance, input hashes and logs are isolated in
`pig82-enkf-spread125-truthfree-20261218`; the scripts are in
`worker-probe-src/enkf-spread125-20261218` under the ICESEE PACE project root.

## Results

The offline comparison used uniform node weights against the frozen synthetic
truth. RMSE is for the ensemble mean; spread is the root mean square of the
nodewise member standard deviation. Values are in metres.

| Year | Measure | Original inflation 1.15 | Sensitivity inflation 1.25 |
| --- | --- | ---: | ---: |
| 25 | Thickness RMSE | 1.75 | 1.90 |
| 25 | Surface RMSE | 0.26 | 0.43 |
| 65 | Thickness RMSE | 24.43 | 26.98 |
| 65 | Surface RMSE | 3.36 | 3.60 |
| 65 | Thickness spread | 1.22 | 0.68 |
| 82 | Thickness RMSE | 73.69 | 74.09 |
| 82 | Surface RMSE | 15.24 | 15.29 |

The increased inflation did not solve this case: both reported errors are
higher, and the year-65 thickness spread is smaller. This single sensitivity
does not establish how other inflation settings would perform or isolate why
the spread changed. All 26 new analysis records report no available truth,
zero nonfinite rows at the recorded stages, and a 30 m minimum balanced
thickness. The final validator confirms observation inputs, first-forecast
digests and selected native checkpoints.

The separate no-assimilation control and its validator, `17296035` and
`17296509`, also completed. At year 65, original EnKF thickness/surface RMSE
was 24.43/3.36 m versus 129.31/72.07 m without assimilation; at year 82 it was
73.69/15.24 m versus 170.02/89.90 m. That controlled comparison supports a
benefit from assimilation while the late EnKF error remains large. The control
forked from the same verified year-14.95 pre-analysis checkpoint; it does not
by itself establish skill for real observations.
