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
