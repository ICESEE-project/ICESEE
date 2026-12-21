"""Optional PIG sensitivity to excess thickness spread near flotation."""

import json

import numpy as np

from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble


def flotation_strength(options):
    strength = float(options.get("pig_flotation_contraction", 0.))
    if strength == 0.:
        return 0.
    if not 0. < strength < 1.:
        raise ValueError("pig_flotation_contraction must be in [0, 1)")
    if (int(options.get("execution_mode", 3)) != 3
            or int(options.get("model_nprocs") or 1) != 1
            or options.get("use_store_streaming_analysis")
            or options.get("pig_analysis_increment_policy") != "bounded_adaptive"
            or options.get("pig_analysis_state_policy") != "diagnostic_balance"
            or options.get("basal_melt_spatial_policy") != "fixed_initial_depth"
            or options.get("basal_melt_forecast") != "estimated_depth_law"
            or not options.get("observation_data_file")
            or list(options.get("observed_params", ())) != ["s"]
            or not {"s", "h"}.issubset(options.get("vec_inputs", ()))):
        raise ValueError("flotation contraction requires the external surface PIG study "
                         "with one spatial rank per member and adaptive bounds")
    return strength


def _forecast_masks(forecast, topology, options):
    from firedrake import Function
    from ._icepack_native import _recompute_floating, _shared_context

    ctx = _shared_context(topology, options)
    surface = Function(ctx.Q)
    rows = forecast.layout.local_slice("s")
    for member in forecast.member_ids:
        values = forecast.members[member][rows]
        if not np.isfinite(values).all():
            raise ValueError("nonfinite forecast surface")
        surface.dat.data[:] = values
        yield member, _recompute_floating(ctx, surface).dat.data_ro.copy()


def contract_thickness(analysis, forecast, topology, options, strength, surface_rows):
    """Scale controlled h anomalies at surveyed nodes before increment limits.

    The model's own forecast flotation diagnostic defines p. On one spatial
    rank per model each rank owns the same mesh and a subset of members.
    """
    error, descriptor = None, None
    try:
        if topology.spatial_comm.Get_size() != 1:
            raise ValueError("expected one spatial rank per member")
        if analysis.layout != forecast.layout or analysis.member_ids != forecast.member_ids:
            raise ValueError("analysis and forecast ownership differ")
        h, s = (analysis.layout.local_slice(name) for name in ("h", "s"))
        n = h.stop - h.start
        observed = np.zeros(n, dtype=bool)
        indices = np.asarray(surface_rows, dtype=np.int64) - s.start
        if n != s.stop - s.start or np.any((indices < 0) | (indices >= n)):
            raise ValueError("expected collocated surface observations")
        observed[indices] = True
        local = np.zeros((2, n))
        for member, floating in _forecast_masks(forecast, topology, options):
            if floating.shape != (n,) or not np.all((floating == 0) | (floating == 1)):
                raise ValueError("invalid model flotation mask")
            local[0] += floating
            local[1] += analysis.members[member][h]
        if not np.isfinite(local).all():
            raise ValueError("nonfinite analysis thickness")
        count = int(options["Nens"])
        descriptor = (n, count, np.packbits(observed).tobytes())
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    peers = topology.world.allgather((error, descriptor, analysis.member_ids))
    failures = [message for message, _, _ in peers if message]
    if failures:
        raise RuntimeError("flotation diagnostics failed: " + "; ".join(failures))
    if (any(desc != descriptor for _, desc, _ in peers)
            or sorted(m for _, _, ids in peers for m in ids) != list(range(count))):
        raise ValueError("inconsistent flotation coverage or member ownership")
    total = np.empty_like(local)
    topology.ensemble_comm.Allreduce(local, total)
    p, mean = total / count
    mixed = observed & (p > 0) & (p < 1)
    scale = 1. - 4. * strength * p[mixed] * (1. - p[mixed])
    if topology.world.Get_rank() == 0:
        print("[ICESEE] flotation contraction " + json.dumps(dict(
            k=options["k"], surveyed=int(observed.sum()), mixed=int(mixed.sum()),
            min_factor=float(scale.min(initial=1.)))), flush=True)
    if not mixed.any():
        return analysis
    result = {}
    for member, values in analysis.members.items():
        target = values.copy()
        target[h][mixed] = mean[mixed] + scale * (values[h][mixed] - mean[mixed])
        result[member] = target
    return LocalMemberEnsemble(analysis.layout, result)
