# When should the first elevation survey change the melt estimate?

## Protocol before rerunning the first survey

In the [displaced-background experiment](pig-background-skill.md),
the first EnKF analysis of the 100 m cases gives melt amplitudes of
113.88 and 2.42 m/yr for the same reference amplitude of 34.63 m/yr.
The errors have opposite signs. A larger spread alone cannot tell us
whether the elevation innovation mainly reflects geometry or melt.
[Jung, Xue and Zhang (2010)](https://doi.org/10.1175/2009MWR2748.1)
found that early parameter updates could be harmful while the atmospheric
state was still inaccurate in simulated radar assimilation. We test
a related idea on a glacier. Elevation, ice motion and thickness all
matter for interpreting melt, as illustrated by the mass balance
calculation of [Wei et al. (2020)](https://tc.copernicus.org/articles/14/1399/2020/).

We restore the eight 48-member ensembles at year 14. For each first
survey, retain the regular thickness analysis, diagnostic surface and
velocity solve. Project each member's **forecast** melt onto the
unit-amplitude depth law over its forecast floating area using the
model's finite-element integral. Apply that amplitude on the new
floating area. Thus the mask may change immediately, even when the
rate parameter is held. Retain the resulting amplitude in the trend
history. From the second survey onward use ordinary joint updates.
Nothing in this rule queries the synthetic reference or adjusts the
hold length based on a score. All regular runs keep their existing policy.

Use the same 16 ranks and observation file. Verify unchanged year-15
geometry and velocity, and compare the forecast just **before** the
year-17 survey. The primary endpoint is year-17 prior thickness RMSE for
the two 100 m EnKF runs. Report both seeds. Also score the 10 m cases,
both LETKF cases per scale, the intervening years and the six surveys
through year 25 to check for displaced errors. For 100 m seed 137
rerun the usual update in both filters to year 17 as restart controls.
A result that depends on displacement, filter or seed will be reported
as conditional. Even a consistent improvement in this short experiment
cannot establish performance through year 82.

As an observation-only diagnostic, score the saved **pre-update** mean
elevation against each incoming survey. Compute RMS residual, signed
forecast minus observed mean and RMS residual in units of reported
measurement standard deviations. At the first survey also divide each
innovation by the square root of summed prior and measurement variances
using the matched open ensemble. These are marginal checks. Spatial
correlation prevents treating nodes as independent trials. This check
uses no synthetic truth. The same survey subsequently enters the update,
so this is sequential prediction rather than permanent withholding.

## Replication design fixed after the first two year-17 scores

The two exploratory 100 m starts showed lower EnKF thickness RMSE before
the second survey when the first melt update was deferred. LETKF errors
increased slightly. Test the EnKF finding on two additional sampling
seeds, 307 and 401, with no change in amplitude rule, geometry scale,
inflation, localization or survey file. Run the first 14 years once per
seed on 24 ranks and fork both policies from the same 48-member state.
Compare pre-update thickness RMSE at year 17 within each pair. Report
both regardless of direction. Check year 19, survey residuals, speed,
melt and the flotation contour as secondary outcomes. The same reference
and observation errors are reused. These additional seeds check sensitivity
to ensemble draws only. They do not create independent glacier scenarios.
