# Paired Pine Island Glacier study

The [results notebook](../../applications/icepack_model/examples/idealized_pig/read_results.ipynb)
shows the [completed 82-year comparison](pig-melt-forecast-20261220.md).
Its large RMSE reduction compares two EnKF configurations that changed several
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
diagnostic by its SHA-256 digest. The notebook checks the accepted analysis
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
