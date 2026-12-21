# Pine Island Glacier forecasts with 60% relaxation to prior perturbations

All four 48-member runs completed 82 years. EnKF and LETKF used the same
synthetic surface surveys through year 65. No further observations entered
the 17-year forecast. RMSE pools squared ensemble mean errors over 54,123
equally weighted mesh nodes and seeds 137 and 211, then takes the square
root. The two seeds share a single synthetic reference and observation
realization.

| Year | Thickness EnKF / LETKF (m) | Surface EnKF / LETKF (m) | Time-aligned melt EnKF / LETKF (m/yr) |
| ---: | ---: | ---: | ---: |
| 65, last analysis | 0.340 / 0.128 | 0.065 / 0.057 | 0.748 / 0.651 |
| 70 | 0.951 / 0.820 | 0.261 / 0.233 | 1.266 / 1.229 |
| 75 | 1.527 / 1.440 | 0.328 / 0.295 | 1.269 / 1.232 |
| 80 | 1.691 / 1.582 | 0.361 / 0.332 | 1.606 / 1.611 |
| 82 | 1.628 / 1.545 | 0.394 / 0.350 | unavailable |

Both filters lost accuracy after observations stopped. LETKF had lower
pooled thickness and surface RMSE on all four forecast dates. At year 82,
thickness RMS spread was 7.20 m for EnKF and 7.01 m for LETKF, about
4.4 and 4.5 times the corresponding error.

**Year 82 melt uses a separate convention.** The reference stores forcing
for step k in column k+1. The last available reference forcing applies
from year 81.95 to 82. Comparing the terminal estimates with this earlier
forcing gives 1.685 m/yr for EnKF and 1.666 m/yr for LETKF. The
[forecast records](evidence/pig-rtpp60-forecast.csv) keep historical melt
scores separate. Aligned melt bias is unavailable. The analysis series
ends in the [year 65 records](evidence/pig-rtpp60-y65.csv).

## Year 53 flotation audit

The [audit](evidence/pig-rtpp60-flotation.csv) reproduced reference melt
activity at all 26 survey dates and member activity in all 192 member
fields at year 53 using the model's smoothed flotation threshold. The
offline calculation held one factor at its reference value at a time.

| Year 53 melt RMSE (m/yr) | EnKF | LETKF |
| --- | ---: | ---: |
| Measured | 1.202 | 1.136 |
| Estimated activity with reference amplitude | 1.188 | 1.133 |
| Estimated amplitude with reference activity | 0.017 | 0.017 |

Uncertainty in where melt was active explains most of the peak. These
counterfactual RMSEs need not add because activity and amplitude can
covary. The 69 melt-eligible nodes within 1 m of the reference threshold
accounted for 56.3% of pooled squared melt error for EnKF and 64.7% for
LETKF. This is a vertical margin in the smoothed surface criterion. The
reference mask was available only to the offline audit.

## Verification

PACE simulation revision `75f7925` used the `moderate-rtpp` treatment.
Scoring jobs `17431575` and `17431577` produced the two paired reports.
All 104 analysis checkpoint and forecast archive digests matched the
saved year-65 records. All 312 field scores through year 65 and 104
flotation audit rows from job `17450437` agreed with the completed
reports. The 12 filter, seed and field trajectories and six paired
endpoint comparisons reproduced summary job `17431596` using its historical
melt convention. Both reports identified the same truth and observations.
