"""Bound a global EnKF increment before physical model finalization."""
from __future__ import annotations

import json
import numpy as np

from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble

from ._flotation_relaxation import contract_thickness, flotation_strength


def validate_increment_routing(world, options):
    """Refuse rank-divergent callback routing before entering the DA cycle.

    All ranks must call this, including when the increment policy is disabled.
    It validates configuration collectively before a rank can skip a callback
    or take a different communicator path.
    """
    error, descriptor = None, None
    try:
        settings = analysis_increment_settings(options)
        from ._geometry_prior import geometry_prior
        from ._melt_forcing import melt_forecast_mode, trend_settings
        from ICESEE.src.parallelization.native_process_noise import canonical_noise_identity
        from ._reforecast import reforecast_policy
        from ._first_survey import survey_policy
        prior = geometry_prior(options)
        descriptor = (
            str(options.get("filter_type", "EnKF")).upper(),
            str(options.get("pig_analysis_increment_policy", "unchanged")).lower(),
            settings, flotation_strength(options), bool(options.get("use_store_streaming_analysis", False)),
            str(options.get("pig_analysis_state_policy", "independent_fields")).lower(),
            bool(options.get("analysis_stage_diagnostics", False)),
            str(options.get("pig_thickness_analysis", "auto")).lower(),
            bool(options.get("analysis_enabled", True)),
            bool(options.get("pig_analysis_rejection_diagnostics", False)),
            options.get("pig_local_fallback_threshold"),
            options.get("pig_local_min_analysis_step"),
            options.get("pig_max_local_limited_fraction"),
            options.get("pig_local_collocation_verified"),
            melt_forecast_mode(options), options.get("basal_melt_noise_basis", "field"),
            options.get("basal_melt_spatial_policy", "evolving_depth"),
            options.get("basal_melt_amplitude_trend"), trend_settings(options),
            (prior, options.get("hThresh")) if prior else None,
            canonical_noise_identity(options), reforecast_policy(options), survey_policy(options),
        )
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    reports = world.allgather((error, descriptor))
    failures = [item[0] for item in reports if item[0]]
    if failures:
        raise ValueError("analysis increment routing invalid: " + "; ".join(failures))
    if any(item[1] != descriptor for item in reports):
        raise ValueError("analysis increment routing differs across ranks")


def analysis_increment_settings(options):
    policy = str(options.get("pig_analysis_increment_policy", "unchanged")).lower()
    if policy not in {"unchanged", "bounded_uniform", "bounded_adaptive"}:
        raise ValueError("pig_analysis_increment_policy must be unchanged, bounded_uniform or bounded_adaptive")
    if policy == "unchanged":
        return None
    if (int(options.get("execution_mode", 3)) != 3
            or options.get("use_store_streaming_analysis", False)
            or options.get("pig_analysis_state_policy") != "diagnostic_balance"):
        raise ValueError("bounded_uniform requires resident native Mode 3 with diagnostic_balance")
    floor = float(options.get("hThresh", np.nan))
    guard = float(options.get("pig_max_thickness_projection", np.nan))
    minimum = float(options.get("pig_min_analysis_step", .05))
    if not np.isfinite([floor, guard, minimum]).all() or floor <= 0 or guard < 0 or not 0 < minimum <= 1:
        raise ValueError("bounded_uniform requires a positive floor, nonnegative projection guard and minimum step in (0, 1]")
    if policy == "bounded_adaptive":
        if options.get("pig_local_collocation_verified") is not True:
            raise ValueError("bounded_adaptive requires an explicit PIG adapter collocation attestation")
        # Explicit choices prevent a local fallback from silently accepting
        # arbitrarily small updates or an arbitrarily large affected region.
        required = ("pig_local_fallback_threshold", "pig_local_min_analysis_step",
                    "pig_max_local_limited_fraction")
        if any(key not in options for key in required):
            raise ValueError("bounded_adaptive requires explicit local fallback threshold, minimum step and maximum limited fraction")
        trigger, local_min, max_fraction = (float(options[key]) for key in required)
        if (not np.isfinite([trigger, local_min, max_fraction]).all()
                or not minimum <= trigger <= 1 or not 0 <= local_min <= 1
                or not 0 <= max_fraction <= 1):
            raise ValueError("invalid bounded_adaptive local fallback limits")
    return floor, guard, minimum


def constrain_analysis_increment(analysis, forecast, *, topology, icesee_kwargs, surface_rows=None):
    """Use one factor for every field, member and rank; never change the guard.

    Interpolate along the proposed member-wise increment from the accepted
    forecast. The largest feasible factor keeps thickness projection within
    its existing limit. Tiny feasible factors are refused instead of silently
    switching assimilation off. This is an explicit scientific policy.
    """
    # Agreement must precede every policy-dependent return/collective. This
    # makes a mismatched optional policy a collective refusal, not a hang.
    preflight_error = None
    preflight = None
    settings = None
    try:
        settings = analysis_increment_settings(icesee_kwargs)
        policy = str(icesee_kwargs.get("pig_analysis_increment_policy", "unchanged")).lower()
        strength = flotation_strength(icesee_kwargs)
        preflight = (policy, settings, strength,
                     icesee_kwargs.get("pig_local_fallback_threshold"),
                     icesee_kwargs.get("pig_local_min_analysis_step"),
                     icesee_kwargs.get("pig_max_local_limited_fraction"),
                     icesee_kwargs.get("pig_local_collocation_verified"),
                     bool(icesee_kwargs.get("pig_analysis_rejection_diagnostics", False)),
                     getattr(analysis.layout, "layout_id", None))
    except Exception as exc:
        preflight_error = f"{type(exc).__name__}: {exc}"
    peers = topology.world.allgather({"error": preflight_error, "policy": preflight})
    failures = [p["error"] for p in peers if p["error"]]
    if failures:
        raise RuntimeError("analysis increment preflight failed: " + "; ".join(failures))
    if any(p["policy"] != preflight for p in peers):
        raise RuntimeError("analysis increment control ranks disagree on policy or layout")
    if settings is None:
        return analysis
    if strength:
        analysis = contract_thickness(analysis, forecast, topology, icesee_kwargs, strength, surface_rows)
    error = None
    factor, proposed_min = 1., np.inf
    collect_detail = bool(icesee_kwargs.get("pig_analysis_rejection_diagnostics", False))
    detail = {"total": 0, "affected": 0, "minimum": None, "limiting": None}
    try:
        floor, guard, minimum = settings
        lower = floor - guard*(1-1e-6)
        if analysis.member_ids != forecast.member_ids or analysis.layout != forecast.layout:
            raise ValueError("analysis and forecast ownership differ")
        spans = [rows for name, rows, interval in analysis.layout.iter_owned_global_intervals() if name == "h"]
        for member in analysis.member_ids:
            prior, target = forecast.members[member], analysis.members[member]
            if not np.isfinite(prior).all() or not np.isfinite(target).all():
                raise FloatingPointError("non-finite analysis increment")
            for rows in spans:
                h, proposed = prior[rows], target[rows]
                if np.any(h < floor-1e-8):
                    raise ValueError("forecast thickness is below the accepted physical floor")
                if proposed.size:
                    proposed_min = min(proposed_min, float(proposed.min()))
                delta = proposed-h
                bad = proposed < lower
                if collect_detail:
                    detail["total"] += int(proposed.size)
                    detail["affected"] += int(np.count_nonzero(bad))
                    if proposed.size:
                        position = int(np.argmin(proposed))
                        candidate = _diagnostic_point(
                            analysis.layout, rows, position, member, h[position],
                            proposed[position], icesee_kwargs)
                        if detail["minimum"] is None or candidate["proposed"] < detail["minimum"]["proposed"]:
                            detail["minimum"] = candidate
                if np.any(bad):
                    candidates = (h[bad]-lower)/(-delta[bad])
                    factor = min(factor, float(np.min(candidates)))
                    if collect_detail:
                        position = int(np.flatnonzero(bad)[np.argmin(candidates)])
                        candidate = _diagnostic_point(
                            analysis.layout, rows, position, member, h[position],
                            proposed[position], icesee_kwargs)
                        candidate["admissible_factor"] = float(np.min(candidates))
                        if detail["limiting"] is None or candidate["admissible_factor"] < detail["limiting"]["admissible_factor"]:
                            detail["limiting"] = candidate
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    reports = topology.world.allgather((error, factor, proposed_min))
    if any(item[0] for item in reports):
        raise RuntimeError("analysis increment control failed: " + "; ".join(item[0] for item in reports if item[0]))
    factor = min(item[1] for item in reports)
    if not np.isfinite(min(item[2] for item in reports)):
        raise ValueError("analysis increment control found no owned thickness rows")
    policy = str(icesee_kwargs.get("pig_analysis_increment_policy", "unchanged")).lower()
    if policy == "bounded_adaptive" and factor < float(icesee_kwargs["pig_local_fallback_threshold"]):
        return _bounded_collocated_fallback(analysis, forecast, topology, icesee_kwargs,
                                            floor, guard, factor)
    if not minimum <= factor <= 1:
        if collect_detail:
            details = topology.world.allgather(detail)
            if topology.world_rank == 0:
                total = sum(item["total"] for item in details)
                affected = sum(item["affected"] for item in details)
                minimum_points = [item["minimum"] for item in details if item["minimum"] is not None]
                limiting_points = [item["limiting"] for item in details if item["limiting"] is not None]
                report = dict(timestep=int(icesee_kwargs.get("k", -1)), lower_bound=float(lower),
                              total_member_nodes=total, affected_member_nodes=affected,
                              affected_fraction=(affected/total if total else None),
                              minimum=min(minimum_points, key=lambda point: point["proposed"]) if minimum_points else None,
                              limiting=min(limiting_points, key=lambda point: point["admissible_factor"]) if limiting_points else None)
                print("[ICESEE] analysis_increment_rejection " + json.dumps(report, allow_nan=False), flush=True)
        raise RuntimeError(f"admissible analysis step {factor:g} is below pig_min_analysis_step={minimum}; no update committed")
    if topology.world_rank == 0:
        print("[ICESEE] analysis_increment_control " + json.dumps(dict(
            timestep=int(icesee_kwargs.get("k", -1)), factor=factor,
            proposed_min_thickness=min(item[2] for item in reports),
            h_floor=floor, projection_guard=guard)), flush=True)
    if factor == 1:
        return analysis
    return LocalMemberEnsemble(analysis.layout, {member:
        forecast.members[member] + factor*(values-forecast.members[member])
        for member, values in analysis.members.items()})


def _bounded_collocated_fallback(analysis, forecast, topology, options, floor, guard, global_factor):
    """Locally damp all fields/members together at collocated thickness nodes.

    This is a heuristic constrained increment, not a Kalman-optimal or
    mass-conserving projection. Reject layouts that cannot establish the
    required one-to-one ownership using block metadata. PIG's adapter and
    explicit attestation establish the intended physical co-location; block
    indices alone are not proof of shared coordinates.
    """
    error = None
    vector = metadata = None
    try:
        blocks = analysis.layout.blocks
        if analysis.layout.layout_id != "icepack-idealized-pig-v1":
            raise ValueError("bounded_adaptive requires the attested idealized PIG layout")
        h = analysis.layout.block("h")
        metadata = (h.global_size, h.owned_start, h.owned_stop)
        if any((b.global_size, b.owned_start, b.owned_stop) != metadata for b in blocks):
            raise ValueError("bounded_adaptive requires all state blocks collocated with thickness")
        hrows = analysis.layout.local_slice("h")
        vector = np.ones(h.owned_size, dtype=float)
        lower = floor - guard * (1 - 1e-6)
        for member in analysis.member_ids:
            prior = forecast.members[member][hrows]
            target = analysis.members[member][hrows]
            bad = target < lower
            if np.any(bad):
                ratios = (prior[bad] - lower) / (prior[bad] - target[bad])
                vector[bad] = np.minimum(vector[bad], ratios)
        if not np.isfinite(vector).all() or np.any(vector < 0) or np.any(vector > 1):
            raise ValueError("invalid local admissible increment")
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    errors = topology.world.allgather(error)
    if any(errors):
        raise RuntimeError("adaptive analysis layout failed: " + "; ".join(e for e in errors if e))
    # Same spatial partition across ensemble slots; each contributes the
    # member-local admissible factors, including slots with no members.
    parts = topology.ensemble_comm.allgather((metadata, vector))
    error = None
    try:
        if any(m != metadata or np.asarray(v).shape != vector.shape for m, v in parts):
            raise ValueError("ensemble groups disagree on collocated ownership")
        factor = np.minimum.reduce([np.asarray(v, dtype=float) for _, v in parts])
        count = int(factor.size)
        limited = int(np.count_nonzero(factor < 1. - 1e-12))
        smallest = float(factor.min()) if count else 1.
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        count, limited, smallest = 0, 0, 1.
    zero_count = int(np.count_nonzero(factor == 0)) if error is None else 0
    reports = topology.world.allgather((error, count if topology.ensemble_slot == 0 else 0,
                                        limited if topology.ensemble_slot == 0 else 0, smallest,
                                        zero_count if topology.ensemble_slot == 0 else 0))
    if any(item[0] for item in reports):
        raise RuntimeError("adaptive analysis reduction failed: " + "; ".join(item[0] for item in reports if item[0]))
    total = sum(item[1] for item in reports)
    affected = sum(item[2] for item in reports)
    minimum = min(item[3] for item in reports)
    zero_nodes = sum(item[4] for item in reports)
    if not total:
        raise ValueError("adaptive analysis found no owned nodes")
    fraction = affected / total
    if minimum < float(options["pig_local_min_analysis_step"]) or fraction > float(options["pig_max_local_limited_fraction"]):
        raise RuntimeError(f"adaptive local analysis refused: minimum factor {minimum:g}, limited fraction {fraction:g}")
    output, error = {}, None
    try:
        with np.errstate(over="ignore", invalid="ignore"):
            for member in analysis.member_ids:
                prior = forecast.members[member]
                proposed = analysis.members[member]
                values = prior.copy()
                for block in analysis.layout.blocks:
                    rows = analysis.layout.local_slice(block.name)
                    values[rows] += factor * (proposed[rows] - prior[rows])
                if not np.isfinite(values).all():
                    raise FloatingPointError("adaptive analysis produced nonfinite state")
                h = values[analysis.layout.local_slice("h")]
                if np.any(h < floor - guard * (1 - 1e-6) - 1e-10):
                    raise ValueError("adaptive analysis violated its thickness projection bound")
                output[member] = values
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    errors = topology.world.allgather(error)
    if any(errors):
        raise RuntimeError("adaptive analysis postcondition failed: " + "; ".join(e for e in errors if e))
    if topology.world_rank == 0:
        print("[ICESEE] analysis_increment_control " + json.dumps(dict(
            timestep=int(options.get("k", -1)), policy="bounded_adaptive",
            global_factor=float(global_factor), local_min_factor=minimum,
            limited_nodes=affected, zero_update_nodes=zero_nodes,
            total_nodes=total, limited_fraction=fraction,
            h_floor=float(floor), projection_guard=float(guard)), allow_nan=False), flush=True)
    return LocalMemberEnsemble(analysis.layout, output)


def _diagnostic_point(layout, rows, position, member, prior, proposed, options):
    """Report owned and reference numbering without assuming they are identical."""
    local = int(rows.start + position)
    point = dict(member=int(member), global_row=int(layout.local_to_global_rows(np.array([local]))[0]),
                 forecast=float(prior), proposed=float(proposed))
    reference_rows = options.get("pig_diagnostic_owned_reference_rows")
    coordinates = options.get("pig_diagnostic_reference_coordinates")
    try:
        if reference_rows is not None:
            reference_rows = np.asarray(reference_rows)
            if reference_rows.ndim == 1 and local < len(reference_rows):
                reference = int(reference_rows[local])
                point["reference_row"] = reference
                if coordinates is not None:
                    coordinates = np.asarray(coordinates, dtype=float)
                    if coordinates.ndim == 2 and 0 <= reference < len(coordinates):
                        xy = coordinates[reference]
                        if np.isfinite(xy).all():
                            point["coordinates"] = xy.tolist()
    except (TypeError, ValueError, OverflowError):
        # An unavailable reference map must not change the analysis decision.
        pass
    return point
