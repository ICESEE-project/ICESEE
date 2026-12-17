# Pine Island Glacier: 82-year mode 3 LETKF comparison

Research record updated 17 December 2026. The objective is to compare a new
mode 3 LETKF experiment against Jules's 82-year Icepack/Pine Island Glacier
stochastic-EnKF experiment using the same physical problem, data and experiment
settings. The user subsequently selected a new paired 48-member EnKF and LETKF
comparison and authorized 16 or 48 ranks. Jules's existing 32-member run is a historical
reference, not the matched 48-member EnKF comparator. This record separates
completed checks from the planned full runs.
**The full LETKF experiment has not yet been submitted or validated.**

## Matched reference and inputs

Jules's baseline job `17256813` was running when last checked. Its frozen
configuration uses 32 ensemble members on eight MPI ranks, one spatial rank per
model, 82 years at a 0.05-year step (1,640 steps), and observations every two
years from year 15 through year 65. Its truth and observations are synthetic
and frozen; this is a controlled comparison, not a validation against field
measurements. The baseline uses estimated-field melt forecasting, physical
AR(1) process noise on the observation schedule, base seed 42, inflation 1.15,
analysis diagnostics, diagnostic balance, a bounded uniform analysis increment,
and RTPP factors of 0.9 for thickness and basal melt. Preserve its forecast
recovery, physical bounds, ensemble initialization, observation definition and
ensemble-history policy when constructing the LETKF case.

The reference was copied directly between the authorized PACE accounts into a
separate private directory, leaving Jules's files and running job unchanged:

`/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/pig82-fixed-reference-20261217`

SHA-256 checksums of the copied files match the source:

| Input | SHA-256 |
| --- | --- |
| `data/true_nurged_states.h5` | `b043c19f4d3b9600e3a85f8e69270489d4111f992573c71cccb21acc26cf5e19` |
| `data/synthetic_obs.h5` | `e727c8de46ca38c836ab9921d0e92e81197344fcbb3e3e9c86708a7f7627113a` |
| Reference-generating `params.yaml` | `c3e36703cc8583abffab77a59a8eb22830efccacc11a96ebf2222aa8eba96722` |
| Jules's compact initialization checkpoint | `d67d5a9538057fdb1965443a5e0d4dd28441441d4236246ef77c4bd16f7b01b7` |
| Geometry `PigFull2017GeomFull.exp` | `d84a38f2b37624e6f8de40c1322204fac1db9d467350ffdd9234d1389e9a8a02` |
| Surface mass-balance raster `OLS_Trend_plus_Resid_9b9.tif` | `3358abc7a3822f3c0e750c57cd0427763cae819df2daeb67acbd86e3f3ef8bf7` |

The geometry and raster in the continuation checkout matched Jules's files.
Its compact initialization checkpoint **did not** have the same hash as
Jules's, so his exact checkpoint was copied and verified under the private
reference directory. The legacy initialization YAML was also copied and
verified. A separate case working directory should preserve the reference
configuration's relative input paths while resolving them to these matched
inputs. Validate reference configuration and file availability before launch.

## Verification completed and still required

- Post-merge PIG store-backed LETKF job `17257175` completed successfully with
  two analyses; its deep reader checked all five fields and 54,123 nodes per
  member.
- Fresh-process restart job `17259279` completed the model but failed its
  original exact-bitwise comparison. The compared fields agree at the existing
  numerical tolerance (`rtol=1e-10`, `atol=1e-8`); maximum absolute difference
  was approximately `9.095e-13`. This is numerical agreement, **not bitwise
  reproducibility**. The validator now reports both results and still supports
  requiring exact equality. Same-node exact rerun `17259451` was cancelled while
  still queued so the checkout could be updated for the matched pilot; no
  same-node exact result was produced.
- Resident mode 3 LETKF now accepts the baseline's analysis diagnostics and
  ensemble-wide increment safeguard. The focused local suite passed 72 tests,
  and a four-rank synthetic MPI probe passed with uneven spatial ownership.
  These checks do not establish behavior in the real PIG configuration.
- Matched-input pilot job `17259938` failed before model execution because its
  isolated working directory was named `work`, but mode-3 application
  dispatch requires the real directory basename `idealized_pig`. The failed
  evidence remains in the original case directory
  `/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/pig82-letkf-matched-20261217`.
  The case preparer and launcher now use the required directory name. Retry
  job `17260000` started with the corrected application dispatch, using the case
  `/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack/ICESEE/pig82-letkf-matched-20261217-v2`.
  It was cancelled at the user's direction to avoid regenerating any truth.
  Both 48-member experiments must reuse the copied 82-year truth and observations;
  real matched-control analyses and a fresh-process restart remain unverified.
  A separate short software pilot can reuse the existing truth and observations
  from job `17257175` without regeneration. That pilot must also use the older
  input checkpoint and evolving-depth melt policy that generated those files,
  so it is not an accuracy comparison or a validation of the full trajectory.
- Before the full run, execute a separate short real Icepack/PIG pilot with the
  intended ensemble, resource layout and physical controls, including analyses
  and a fresh-process restart. Verify its output and physical constraints. Any
  shortened horizon or newly generated observations make that pilot a software
  check rather than a result comparable to the full baseline.

## Scientific comparison and launch plan

Prepare the full LETKF configuration from Jules's frozen baseline. Retain the
same input hashes, reference truth and observations, experiment timings,
48-member ensemble size in both filters, seeds, physical model, safeguards and diagnostic/output
policies. Record the exact source commit, complete configuration, environment,
command, input checksums, job ID and checkpoint locations alongside the run.
Use separate output and checkpoint directories. Confirm storage and wall-time
requirements before submission; retaining the full five-field ensemble history
is substantial (roughly 170.5 GB of raw float64 state values per 48-member
experiment for 1,641 time columns). Checkpoints plus exported history could
therefore require about 682 GB for the pair, before additional files and
overhead. PACE's available CPU nodes have 24 or 32 cores. Sixteen ranks fit on
one node with three members per rank; 48 ranks require at least two nodes.
Choose the same layout for both filters and measure runtime and memory rather
than assuming that more ranks will be faster.

There are unavoidable algorithmic differences to report. Jules's baseline uses
a stochastic EnKF with a collocated thickness analysis and global treatment of
other fields. The planned LETKF applies local transforms to all fields, with a
50 km Gaspari–Cohn localization radius as a stated method choice. Its
thickness-policy setting disables the EnKF-specific collocated algorithm; it
does not make LETKF's transform unlocalized. EnKF-only observation-error and
gain options must be replaced with LETKF's diagonal observation-error model.
Thus the comparison matches experiment inputs and physical controls, while
testing different filtering and localization methods; it does not isolate
localization or algorithm choice separately.

After a successful uninterrupted or properly continued 82-year run, inspect
the whole trajectory, observation fit, ensemble spread, physical bounds,
analysis diagnostics, failures and checkpoint continuity before drawing paper
conclusions. Preserve failed evidence and state any missing or divergent
settings. Design and report strong-scaling experiments for both PIG/Icepack
and ISSM separately from numerical-accuracy experiments; see
[the strong-scaling plan](letkf-strong-scaling.md).
