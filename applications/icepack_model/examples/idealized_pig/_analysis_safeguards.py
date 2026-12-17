"""Bound a global EnKF increment before physical model finalization."""
from __future__ import annotations

import json
import numpy as np

from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble


def analysis_increment_settings(options):
    policy = str(options.get("pig_analysis_increment_policy", "unchanged")).lower()
    if policy not in {"unchanged", "bounded_uniform"}:
        raise ValueError("pig_analysis_increment_policy must be unchanged or bounded_uniform")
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
    return floor, guard, minimum


def constrain_analysis_increment(analysis, forecast, *, topology, icesee_kwargs):
    """Use one factor for every field, member and rank; never change the guard.

    Interpolate along the proposed member-wise increment from the accepted
    forecast. The largest feasible factor keeps thickness projection within
    its existing limit. Tiny feasible factors are refused instead of silently
    switching assimilation off. This is an explicit scientific policy.
    """
    error = None
    factor, proposed_min = 1., np.inf
    collect_detail = bool(icesee_kwargs.get("pig_analysis_rejection_diagnostics", False))
    detail = {"total": 0, "affected": 0, "minimum": None, "limiting": None}
    try:
        settings = analysis_increment_settings(icesee_kwargs)
        if settings is None:
            return analysis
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
