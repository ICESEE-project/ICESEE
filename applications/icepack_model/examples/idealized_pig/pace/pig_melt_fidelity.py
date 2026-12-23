"""Retrospective PIG melt diagnostics. No reference data enter the solver.

Use the reference forcing at k+1 for the geometry and native estimates at
step k. No aligned forcing exists at the last step. All scores use equal
weight per node, unlike the finite-element projection inside the solver.
"""
import numpy as np


def _mask(mask, field):
    if mask is None:
        return field > 0
    mask = np.asarray(mask)
    if mask.shape != field.shape or not np.isin(mask, (0, 1)).all():
        raise ValueError("Expected a binary flotation mask in reference order")
    return mask.astype(bool)


def _rms(x):
    return float(np.sqrt(np.mean(x*x)))


def _spatial_check(target, control, warm, xy, support):
    """Fit on three spatial bands and evaluate only on the excluded band.

    These scores condition on reference flotation (or positive reference
    melt if flotation is unavailable). They test rate structure, not forecast
    skill. The alternative allows amplitude to vary linearly in both spatial
    coordinates. Pool errors over held-out nodes rather than averaging folds.
    """
    use = support & ((warm > 0) | (target > 0))
    coords, values = xy[use], target[use]
    result = dict(cv_nodes=len(values), cv_folds=0, cv_scalar_rmse=None,
                  cv_spatial_rmse=None, cv_warm_rmse=None)
    if len(values) < 4:
        return result
    span = np.ptp(coords, axis=0)
    axis = coords[:, span.argmax()]
    cuts = np.quantile(axis, [.25, .5, .75])
    bands = np.searchsorted(cuts, axis, side="right")
    # Keep coincident coordinates in the same band.
    if len(np.unique(bands)) != 4:
        return result
    centered = (coords - coords.mean(axis=0)) / np.maximum(span, 1.)
    scalar = control[use, None]
    designs = {"scalar": scalar, "spatial": np.column_stack((scalar, scalar*centered)),
               "warm": warm[use, None]}
    result["cv_folds"] = 4
    for name, design in designs.items():
        predictions = np.empty_like(values)
        for band in range(4):
            held = bands == band
            beta, _, rank, _ = np.linalg.lstsq(design[~held], values[~held], rcond=None)
            if rank < design.shape[1]:
                break
            predictions[held] = np.maximum(0., design[held] @ beta)
        else:
            result[f"cv_{name}_rmse"] = _rms(predictions - values)
    return result


def melt_fidelity(members, target, depth, xy, *, profile="control", floating=None,
                  member_floating=None):
    """Separate errors in activity, maximum melt rate and spatial shape.

    Inputs are rates [node, member] and [node], fixed initial h0-s0 [node]
    and metric coordinates [node, 2], all in reference order. Optional
    masks use True for floating. Otherwise activity is inferred from
    positive rates. An all-zero member then contributes zero amplitude
    and no melt activity, without establishing whether it was grounded.

    Fit a scalar separately to each member and to the reference. Compare
    counterfactual errors after changing either the reference amplitude
    or the reference activity alone. These RMSEs are not additive.
    """
    members, target, depth, xy = [np.asarray(a, dtype=float) for a in (members, target, depth, xy)]
    if (members.ndim != 2 or not members.size or target.shape != (len(members),)
            or depth.shape != target.shape or xy.shape != (len(members), 2)
            or not all(np.isfinite(x).all() for x in (members, target, depth, xy))
            or members.min() < 0 or target.min() < 0 or profile not in ("control", "warm")):
        raise ValueError("Invalid fixed-depth PIG melt inputs")

    # BasalMeltRate in _icepack_model.py uses z=s0-h0 and a 50 m ramp.
    control = np.clip((depth-450.) / 50., 0., 1.)
    warm = np.clip((depth-400.) / 50., 0., 1.)
    support = _mask(floating, target)
    masks = _mask(member_floating, members)
    basis = control * support
    denom = basis @ basis
    if denom == 0:
        raise ValueError("Reference amplitude unidentifiable on this support")
    ref = float((basis @ target) / denom)
    model = (control if profile == "control" else warm)[:, None] * masks
    weights = np.einsum("ij,ij->j", model, model)
    rates = np.divide(np.einsum("ij,ij->j", model, members), weights,
                      out=np.zeros_like(weights), where=weights > 0)
    mean = float(rates.mean())
    activity = members > 0
    mixed = activity.any(axis=1) & ~activity.all(axis=1)
    wrong = ~mixed & (activity[:, 0] != (target > 0))
    error = members.mean(axis=1) - target
    squared = error**2
    total = squared.sum()
    predicted_basis = control * masks.mean(axis=1)
    return dict(
        melt_rmse=_rms(error), reference_amplitude=ref, forecast_amplitude=mean,
        amplitude_bias=mean-ref, zero_amplitude_members=int((rates == 0).sum()),
        reference_scalar_rmse=_rms(ref*basis - target),
        forecast_profile_rmse=_rms(model*rates - members),
        activity_only_rmse=_rms(ref*(predicted_basis - basis)),
        amplitude_only_rmse=_rms((mean-ref)*basis),
        mixed_error_fraction=float(squared[mixed].sum()/total) if total else None,
        mismatch_error_fraction=float(squared[wrong].sum()/total) if total else None,
        **_spatial_check(target, control, warm, xy, support),
    )
