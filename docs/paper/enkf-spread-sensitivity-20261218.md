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
sensitivity's first forecast must still be compared with the baseline. The
only intentionally changed scientific setting is inflation. Its cold start
still uses shared physical geometry; it is not a calibrated uncertain prior.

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
limit), followed on success by offline validation `17299648`. Preparation
completed successfully and the simulation started; the offline validation was
waiting on the run. Outputs, provenance, input hashes and logs are isolated in
`pig82-enkf-spread125-truthfree-20261218`; the scripts are in
`worker-probe-src/enkf-spread125-20261218` under the ICESEE PACE project root.
Do not report improvement or first-forecast equivalence before the relevant
checks complete.
