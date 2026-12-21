# Thickness and flotation sensitivity on Pine Island Glacier

## Question and comparison

The [year 53 audit](pig-rtpp60-endpoints.md) located most of the peak
basal melt error in the estimated area of active melt. The working
hypothesis is that the thickness ensemble retains excessive variability
near the transition between floating and grounded ice. Shrinking the
ensemble can also produce confident mistakes, so fewer nodes with
disagreement alone will not count as improved estimation.

The primary comparison is within filter and within seed. The archived
60% control used revision `75f7925`. The two new treatments use
`ff7a13aa5737b2d5e6b103b0fc392cdb657e305f`. They are opt-in treatments.

| Treatment | Thickness relaxation | Melt relaxation | Additional step |
| --- | ---: | ---: | --- |
| `moderate-rtpp` | 60% | 60% | None |
| `thickness-rtpp` | 35% | 60% | None |
| `flotation-rtpp` | 35% | 60% | Contract thickness anomalies where the forecast disagrees about flotation |

The percentages are the weights given to prior perturbations in relaxation
to prior perturbations (RTPP). We selected 35% and a maximum additional
contraction of 50% as sensitivity settings before examining the new scores.
The second contrast estimates the effect of contraction **at 35% RTPP**.
This design cannot determine its interaction with the 60% setting.

At each active surface survey, compute the fraction $p$ of forecast
members classified as floating at each surveyed node. Use the model's
existing smoothed surface, bed and flotation threshold. For controlled
analysis thickness $h_i$ with node mean $\bar h$, set

$$h'_i = \bar h + [1 - 0.5\,(4p(1-p))](h_i - \bar h).$$

This step leaves unanimous and unsurveyed nodes unchanged and preserves
the local mean before the existing increment bounds and physical balance
step. Those later steps may change the mean or spread. The saved
`controlled_analysis` stage precedes contraction and `balanced_analysis`
follows all three steps. The solver logs record the number of mixed
forecast nodes and minimum applied factor. The physical melt law and the
flotation diagnostic remain unchanged. No contraction occurs during the
free forecast.

## Protocol

Both EnKF and LETKF use 48 members and 16 MPI ranks on one node in
mode 3. Seeds 137 and 211 vary ensemble sampling under the same realization
of 26 external surface surveys from year 15 through 65. The free forecast
ends at year 82. Both filters share the frozen physical inputs and
observation values. The original synthetic truth is read only by offline
scoring. No initial error was added to produce a declining RMSE curve.

Compute RMSE of the ensemble mean using equal weight per mesh node and
report RMS ensemble spread and spread divided by RMSE. Evaluate thickness
and surface elevation at years 70, 75, 80 and 82, and time-aligned basal
melt at 70, 75 and 80. Pool by averaging squared errors over the selected
dates and taking the square root. Year 82 melt uses the earlier forcing
from year 81.95 and is reported separately. Inspect the year 53 peak,
the last analysis at 65 and the whole analysis interval. Check both the
number of nodes with mixed melt activity and the number where all members
agree on the wrong activity. Record RMSE differences for the two successive
comparisons in the table. Negative differences indicate improvement.
Two seeds with shared observations provide a sensitivity check and cannot
establish statistical robustness or generality to other glaciers.

## Verification and job record

All 371 targeted local tests passed. For each new seed and treatment,
the input hashes matched the archived control. The configuration comparison
excluded the output and observation file paths, the changed thickness
weight and the optional flotation contraction. All other values matched.

Four three-step PACE pilots completed on December 21, 2026. The
thickness pilots were jobs `17457415` and `17457450`. The flotation
pilots were `17457457` and `17457459`, in EnKF then LETKF order.
All five initial forecast field digests agreed across all four runs.
Each pilot saved three checkpoints, matched both forecast mean archives
to the analysis and checkpoint records, reported no truth access and
kept the minimum balanced thickness at 30 m. The EnKF pilot had no mixed
forecast nodes. LETKF had one at the second survey, with factor 0.625.

The separate [snapshot check](../../applications/icepack_model/examples/idealized_pig/pace/check_pig_flotation_snapshot.py)
used the completed seed 137 control at year 53 as both arguments of
the contraction operator. PACE job `17457598` superseded `17457551`,
whose input path was misread by the solver's argument parser. The check
recomputed masks from saved surfaces. At the 377 EnKF and 255 LETKF
nodes with mixed activity, the mean of the nodewise population standard
deviations of thickness changed from 6.369 to 4.836 m and from 4.827
to 3.562 m, respectively. Maximum absolute change in node mean was
below $5\times10^{-13}$ m. This verifies the isolated numerical operation.
It provides no evidence yet about forecast RMSE.

| Treatment | Seed | EnKF | LETKF | Paired scoring |
| --- | ---: | ---: | ---: | ---: |
| Thickness | 137 | 17457640 | 17457642 | 17457643 |
| Flotation | 137 | 17457644 | 17457645 | 17457646 |
| Thickness | 211 | 17457647 | 17457648 | 17457649 |
| Flotation | 211 | 17457650 | 17457651 | 17457652 |

The PACE project root is
`/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE`.
Each `pig82-float-ff7a13a-<seed>-<treatment>` directory contains
the configuration, provenance and job IDs. The treatment suffix includes
`-rtpp`. The paired scoring jobs write `scores-letkf.json` after both
solvers succeed. This file includes both filters. Summary job `17457653`
depends on all four scoring jobs. Its target is
`pig82-float-ff7a13a-summary/results-17457653.csv`. Check the PACE job
states before using the results. The expected table contains 180 rows
plus a header. The full runs and scores were outstanding at submission.

To rebuild the comparison from completed score files, run
`python3 applications/icepack_model/examples/idealized_pig/pace/pig_flotation_summary.py "$PROJECT_ROOT" ff7a13a`
from the repository root with the PACE project directory in
`PROJECT_ROOT`. The submitted wrapper also verifies initial forecast
digests across treatments and all 26 contraction records per flotation run.
