# Experimental PIG external-prior validation contract

This describes the standalone validation helper, **not an integrated mode-3
import**. An operational prior must come from independently justified model
estimates or a previous assimilation, not from unknown future truth. The helper
validates a native PIG pre-forecast checkpoint and pinned provenance. It cannot
prove that the supplied uncertainty is calibrated, that surface agrees with
thickness and bed, that velocity satisfies the diagnostic solver, or that a
source did not use inaccessible truth. A caller must perform model-specific
geometry, dynamic-consistency, trust and leakage checks before the first model
step. Do not silently project an invalid imported prior.

The native checkpoint must be `checkpoint_00000000` in the PIG five-field block
layout (`h`, `u`, `v`, `s`, `basal_melt_field`) with complete coverage for all
members, complete metadata (`checkpoint_role=initial`, `completed_step=-1`,
`next_step=0`, `analysis_events_completed=0`, `did_analysis=false`,
`model_time=0`), and per-shard `coords-sha256:` fingerprints. The run's
reference time and calendar may be a nonzero real-world date, but the imported
ensemble is a pre-forecast state at model elapsed time zero.

A separately pinned provenance JSON has this schema (replace every placeholder
with actual values):

```json
{
  "schema": "icesee-pig-initial-prior-v1",
  "source": {"id": "prior-product-id", "description": "independent initial ensemble provenance"},
  "source_run_id": "checkpoint-manifest-run-id",
  "reference_time": "2026-01-01T00:00:00Z",
  "calendar": "gregorian",
  "field_units": {"h": "m", "u": "m/yr", "v": "m/yr", "s": "m", "basal_melt_field": "m/yr"},
  "physical_input_sha256": {"mesh": "<sha256>", "bed": "<sha256>", "surface_mass_balance": "<sha256>"},
  "manifest_sha256": "<sha256>",
  "shard_sha256": {"shard_00000000.h5": "<sha256>"}
}
```

List **every** shard exactly once. `mesh`, `bed`, and `surface_mass_balance`
identify actual current physical assets; when multiple quantities originate in
one immutable file, their hashes can match. SHA-256 detects changes; it does not
establish authenticity or scientific independence. The trusted expected digest
of this provenance file must be pinned separately, and the expected physical
hashes must be calculated independently from the current model inputs.
Prior field datasets must store their values inside their hashed shard: virtual
datasets and HDF5 external raw storage are rejected because their backing data
would not be covered by that shard's digest.

The CLI's independent expected-identity JSON accepts these exact keys:

```json
{
  "expected_provenance_sha256": "<independently pinned sha256>",
  "number_of_members": 48,
  "field_units": {"h": "m", "u": "m/yr", "v": "m/yr", "s": "m", "basal_melt_field": "m/yr"},
  "physical_input_sha256": {"mesh": "<current mesh sha256>", "bed": "<current bed sha256>", "surface_mass_balance": "<current SMB sha256>"},
  "reference_time": "2026-01-01T00:00:00Z",
  "calendar": "gregorian",
  "h_floor": 30.0,
  "melt_bounds": [0.0, 120.0]
}
```

With the scientific environment and `ICESEE` package importable:

```bash
python -m ICESEE.applications.icepack_model.examples.idealized_pig._external_prior \
  /absolute/path/to/checkpoint_00000000 /absolute/path/to/prior-provenance.json \
  /absolute/path/to/expected-identity.json
```

The caller must validate that the prior checkpoint, provenance, and observation
inputs cannot be removed by output cleanup **before any cleanup occurs**; it
must recheck pinned inputs after reading to address concurrent modification. It
must then use native restore with current-adapter coordinate/layout fingerprint
checks and verify physical consistency. The existing checkpoint compatibility
rule allows old fingerprint-free single-rank checkpoints; this import helper
intentionally does not. Normal same-run resume is a separate operation.
