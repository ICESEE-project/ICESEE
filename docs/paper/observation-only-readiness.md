# Observation-only PIG mode 3: development record

Weather-style data assimilation combines a background forecast and its
uncertainty with observations and their errors; it does not need the unknown
future true state. See [ECMWF's data-assimilation overview](https://www.ecmwf.int/en/research/data-assimilation)
and [NCAR DART's introduction](https://github.com/NCAR/DART/blob/main/guide/introduction-ensemble-da.rst).
Synthetic-truth experiments remain useful for controlled verification, but are
not themselves evidence of performance with actual observations.

The original PIG mode 3 filter consumed `hu_obs` and `R` rather than the truth
trajectory, and used truth for optional RMSE diagnostics. However, its cached
reference startup still required a truth file. The experimental external-input
path removes that requirement for a limited, explicitly declared observation
contract. Truth-based RMSE is unavailable in this mode; diagnostics record
`truth_available: false` and report spread and physical checks instead.

## Packed, model-node-aligned input

`observation_data_file` selects a read-only HDF5 file outside the writable
output directory. Set all three synthetic generation flags to false, omit
`reference_data_path` and synthetic diagnostic-fork options, and select a
configured model-time schedule. EnKF requires `stochastic_R`; LETKF requires
the diagonal observation-error model. The file must contain:

- `hu_obs[state,event]` and `R[event,state]`, with active missing observations
  represented by NaN. The entries of `R` are **standard deviations**, not
  variances; active values require finite positive errors. ICESEE does not
  infer correlated errors from this interface.
- `obs_index` and `obs_t`, exactly matching the configured model grid and
  schedule. `observation_time_units` must be `model_years_since_start` and the
  file's `observation_time_origin` and `observation_calendar` must match the
  explicit configuration. The
  importer performs no calendar or time-unit conversions.
- Attributes `observation_operator=identity_state_rows`,
  `R_quantity=standard_deviation`, `R_layout=observations_by_state`,
  `observed_fields`, `observed_field_layout`, and `observation_units` (the last
  three are JSON). `observation_expected_units` must exactly match the units
  declared for observed fields. No physical-unit conversion is performed.
- `observation_coordinate_system` and `observation_coordinate_units`, which
  must exactly match the independently configured model coordinate system and
  units. `observation_node_coordinates_sha256` pins the full canonical node
  coordinate array in row order: SHA-256 of the two-element shape encoded as
  little-endian int64, followed by the C-contiguous coordinates encoded as
  little-endian float64. The current model coordinates must be finite, unique,
  and have the same shape and digest. No coordinate conversion is performed.

This is a **node-aligned identity operator**, not a general satellite-footprint,
off-grid interpolation, or correlated-error adapter. Quality control and
conversions must be performed and documented before preparing the artifact.
The artifact contents are hashed into checkpoint identity; rank-divergent
loaded arrays are refused. An analysis-enabled run with no active observations
is refused. The configuration loader protects the observation file against
output cleanup, including CLI, home-directory and symlink paths.

## Initial-state limitation

The present PIG mode 3 cold initializer copies its background thickness,
surface and velocity into every member; in the estimated-field case it can
vary melt. It does not implement `initial_perturbation_vars` for those native
physical fields. The external-input path refuses a nonempty request rather than
silently ignoring it and requires an explicit `pig_allow_shared_geometry_prior`
acknowledgement for a cold start. This makes a limited software demonstration
possible; it is **not a calibrated uncertain initial ensemble**. Same-run
restart can continue an existing native ensemble.

A separate [external-prior validation contract](external-prior-contract.md)
checks native time-zero prior artifacts, hashes, units, layout and basic bounds.
It is **not yet an integrated mode 3 prior importer** and does not certify
geometry or velocity balance. A practical cold start still needs an independently
justified ensemble, physically consistent perturbations or a validated prior
import, plus observation operators and error/QC models appropriate to the data.

Local tests cover malformed metadata, no-truth diagnostic invariance for EnKF
and LETKF, immutable input paths, source hashing and rank-divergent observation
arrays. On PACE, 162 regression tests and a four-rank MPI probe passed at
commit `5c97e69`. A short, full-Icepack 48-member test of each filter was
submitted with 16 ranks per run on 2026-12-18. Preparation copies only the
surface values and errors from the earlier **synthetic** observation fixture;
unobserved rows are missing, and no truth trajectory is supplied. The jobs
are preparation `17297141`, EnKF `17297142`, LETKF `17297143`, and dependent
validation `17297147`. Preparation and EnKF completed successfully. EnKF's
two diagnostic records report `truth_available: false`, and all field/stage
digests match the earlier controlled pilot. LETKF and the independent combined
validation were still running or pending at the latest check. These are not
evidence from real measurements. The validation checks diagnostics and native
checkpoints and compares state digests against the earlier synthetic pilot.
Real observations and a credible uncertain prior must still be checked before
calling this path operational.
