# Observation times, coverage and ensemble inflation

The shared schedule accepts explicit model times and intervals. The dense
observation operator and streamed Mode 2 operator use the same field selectors.
The native PIG runner selects available rows at each event and records actual
analyses separately from consumed observation columns. These controls have local
array/MPI tests; a new PIG experiment still needs backend validation before a
long run. Custom model observation hooks must implement the same selection
contract; these settings do not replace those hooks automatically.

## Choose observation times

In the `enkf-parameters` section, choose one explicit schedule:

```yaml
observation_times: [5, 10, 15, 20, 25, 30, 51, 52, 53]
```

or windows, including each endpoint when the step reaches it:

```yaml
observation_time_windows:
  - {start: 5, stop: 30, step: 5}
  - {start: 51, stop: 82, step: 1}
```

The second example produces 38 events: six in years 5–30 and 32 in years 51–82.
There are no observations in years 31–50. The values are physical model times,
not step numbers. With `dt=0.05`, year 5 is state column 100 and year 82 is
column 1640. With another `dt`, the column indices change accordingly.

Explicit times must be finite, strictly increasing, unique, within the model
horizon and on the model grid after the initial state. Off-grid times raise an
error rather than being rounded silently. An empty list means no events.
Supplying both explicit keys is an error. If neither is supplied, the existing
`obs_start_time`, `obs_max_time` and `freq_obs` schedule remains active. Explicit
schedules override those three keys for event selection; retain sensible legacy
values for older plotting tools, and use `/obs_t` and `/obs_index` in the artifact
as the authoritative schedule.

A gap also matters for model error. `process_noise_schedule: observations` applies
noise only at the configured event times, including an event whose observations
are all missing. It does not apply noise at every forecast step during an
observation gap. Choose any different noise schedule as a separate scientific
decision, with amplitudes and correlation times reviewed for that schedule.

## Choose observation locations

Selectors are keyed by an observed field name. Fields omitted from this mapping
retain their usual coverage. A selector chooses one of `indices`, `mask` or
`coordinates`. Indices are zero-based within that field, not global packed-state
rows. Indices must be unique and in range; boolean masks must have one entry per
field node. Selection never changes canonical row ordering.

```yaml
observed_vars: []
observed_params: [s]
observation_selection:
  s:
    indices: [0, 12, 48]
observation_selection_by_time:
  - time: 20
    fields:
      s:
        indices: [12, 48]
  - time: 25
    fields:
      s:
        indices: []
```

At year 20, the override replaces the surface selector. At year 25 no surface
observations are used. Unmentioned fields retain their static selection. Every
override time must belong to the observation schedule. Bed selectors intersect
the existing bed survey, snapshot and grounded-ice masks.

Coordinates select the nearest existing node; this is not interpolation:

```yaml
observation_selection:
  s:
    coordinates: [[45000, 0], [55000, 1000]]
    tolerance: 100
```

Coordinates and tolerance use the mesh's physical units. An explicit tolerance
is required. Ambiguous equidistant nodes, points outside tolerance and duplicate
node matches are rejected. Native PIG supplies canonical serial-reference
coordinates before generating observations and translates those node IDs to
spatial ownership. Other adapters must supply coordinates in the same ordering
as each field, through `observation_node_coordinates` or an already populated
`mesh_coords` array. A dictionary of coordinate arrays can be used for fields
with different node layouts. Missing coordinates raise an error; observation
selection does not start an unexpected MPI collective from an analysis root.

## Missing observations and uncertainties

Use NaN for an unavailable observed value. A real zero is valid data and remains
active. At each time, the value, predicted observation, standard deviation and
perturbed-observation row use the same active IDs and ordering. An infinite
active observation or a nonpositive/nonfinite active standard deviation raises
an error. `R` in the synthetic artifact stores standard deviations, not variances;
the new metadata states its orientation and quantity explicitly.

If an event has no active observations, the drivers forecast and save the state
but skip assimilation, analysis inflation and inference. Native PIG restart
metadata counts only analyses that actually ran. The scheduled column is still
consumed, so later observations keep their original times and random-stream
identities. In the legacy drivers, `km` remains the consumed-column cursor;
performance counters report actual analyses separately.

## Rebuild observations without rerunning truth

In the Idealized PIG example, `observation_design.yaml` samples surface elevation
(`s`) and the two horizontal velocity components (`u`, `v`). The example has
surface-only coverage at year 5, a gap in years 31–50, and velocity-only
coverage at year 51. Replace its illustrative node IDs or supply coordinates
from your survey in the mesh coordinate system. The example inherits the
per-field observation standard deviations from the truth configuration. Select
errors appropriate to your data before using the observations in an analysis.

From the PIG example directory, with the ICESEE package on the Python path:

```bash
python -m ICESEE.scripts.data_management.regenerate_observations \
  --design observation_design.yaml \
  --truth-params /path/to/truth/params.yaml \
  --truth /path/to/truth/data/true_nurged_states.h5 \
  --output "$PWD/pace_runs/observations-01"
```

The new directory contains the resolved YAML and `synthetic_obs.h5`.
Check `obs_t` for event dates and count the finite entries in each field's
`hu_obs` block for coverage. For the example, the first event has three
elevations and zero velocities. Year 51 has two observations of each velocity
component. A full PIG run and MPI are unnecessary for this step.

Changing the observation dates, locations or error model creates a new
observation artifact and experiment. Do not edit a closed run's observations in
place or resume its checkpoints with a changed schedule. The new coverage
identity is checked before reuse. Older unmarked artifacts remain usable with
legacy configurations; they cannot establish that new selectors were applied.

From the repository root in an environment with NumPy, SciPy, h5py and PyYAML:

```bash
python -m ICESEE.scripts.data_management.regenerate_observations \
  --params /path/to/new-experiment.yaml \
  --truth-params /path/to/original-reference/params.yaml \
  --truth /path/to/original-reference/true_nurged_states.h5 \
  --output /path/to/new-reference
```

For coordinate selection, add `--coordinates /path/to/canonical-nodes.npy`.
The array must have shape `(number_of_nodes, coordinate_dimension)` and follow
the saved truth's node ordering. Obtain it from the same mesh/reference setup;
do not substitute distributed rank numbering or a different mesh.

The utility checks the declared truth-generating settings, reads selected time
columns from the closed truth and writes a separate `synthetic_obs.h5` plus a
resolved `params.yaml`. It links to the original truth, leaves that file unchanged
and refuses an existing output directory. It does not import Firedrake, PETSc,
MATLAB or the command-line runtime configuration. Keep the original truth: the
link is a dependency, not a copy. A matching declared configuration is necessary
but cannot prove the provenance of an incorrectly labeled input file.

For a fresh PIG assimilation, set `reference_data_path` to the new directory and
`reference_params_file` to its `params.yaml`. Keep the same physical horizon and
truth-generating inputs. Disable reference regeneration and use a fresh output
path. Reusing truth does not imply reusing the old analyzed ensemble: changed
observations require a new assimilation experiment.

## Inflation, forcing uncertainty and physical balance

Multiplicative inflation scales each row's ensemble anomalies:

\[
x_j \leftarrow \bar{x}+\lambda(x_j-\bar{x}).
\]

For `inflation_factor: 1.15`, the anomaly amplitude increases by 15% at that
operation. It preserves the row mean before later constraints. It cannot create
spread from exactly identical values. Correct initial thickness and uncertain
basal-melt forcing are therefore compatible with inflation: forcing uncertainty
can generate thickness spread during the forecast, which can subsequently be
inflated. An unassimilated wrong-forcing trajectory is a comparison run, not a
requirement for inflation.

`state_inflation_factor` and `param_inflation_factor` can override the common
factor by configured block category. In the PIG estimated-field experiment,
`basal_melt_field` is a full spatial control field. Its spread is not just a
single maximum-melt amplitude. Check `vec_inputs` and `num_state_vars` to determine
which inflation category it belongs to.

RTPP/RTPS are separate operations that restore some prior spread after analysis;
they are not initial perturbations. RTPP blends prior and posterior anomalies
while preserving the analyzed mean. Bounds, frozen fields and physical
projection can change the final spread again. With
`pig_analysis_state_policy: diagnostic_balance`, thickness and melt are free
controls; surface and velocity are reconstructed consistently from the updated
geometry rather than treated as independent inflated physical fields. Inspect
forecast, raw-analysis, controlled and balanced diagnostics separately.

A completed MPI run, finite output or a wider ensemble does not establish
scientific skill. Compare state/forcing errors and spread with truth across
several analyses, including velocity after diagnostic balance. Forecast recovery
cannot repair an inadmissible EnKF update. Do not loosen the acceptance guard
merely to get past a negative thickness proposal.

## Review run directories before cleanup

From the repository root:

```bash
python -m ICESEE.scripts.data_management.run_inventory \
  applications/icepack_model/examples/idealized_pig/pace_runs \
  > /path/outside/pace_runs/run-inventory.json
```

The command reports sizes, exit-status files, symlinks and absolute paths found
in small text/configuration records. A referenced run is marked for retention.
The report never deletes or moves files, and `review before archiving` does not
mean safe to delete. Review external references, HDF5 virtual/external datasets,
notebooks, relative paths, active jobs and unpublished evidence separately.
Moving a run can break absolute links just as deletion can. Preserve the truth,
observation source, restart ancestors, failed-run evidence and any results still
being compared until their dependencies and backup have been checked.
