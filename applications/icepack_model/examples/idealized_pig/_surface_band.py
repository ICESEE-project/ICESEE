"""One experimental projection of final PIG analysis geometry before replay."""
import json
import numpy as np

from ICESEE.src.parallelization.letkf_runtime import collective_check
from ICESEE.src.utils.localization import active_observation_std


def thickness_shift(mean, bed, survey, sigma, freeboard, floor):
    """Shift the mean to the nearest admissible h from a 3-SD elevation band."""
    mean, bed, survey, sigma = (np.asarray(v, dtype=float) for v in (mean, bed, survey, sigma))
    if (mean.ndim != 1 or not mean.size or not 0 < freeboard < 1 or not np.isfinite(floor)
            or floor <= 0 or (mean < floor-1.e-8).any() or (sigma <= 0).any()
            or not all(a.shape == mean.shape and np.isfinite(a).all() for a in (mean, bed, survey, sigma))):
        raise ValueError("Invalid aligned PIG geometry, surface or uncertainty")

    def inverse(s):
        return np.maximum(floor, np.minimum(s-bed, s/freeboard))

    return np.clip(mean, inverse(survey-3*sigma), inverse(survey+3*sigma)) - mean


def bounded_shift(shift, minimum, floor):
    """Closest common translation preserving all member anomalies and the floor."""
    if (minimum.shape != shift.shape or not np.isfinite(shift).all()
            or not np.isfinite(minimum).all() or not np.isfinite(floor) or (minimum < floor).any()):
        raise ValueError("Invalid projected shift or ensemble minimum")
    return np.maximum(shift, floor-minimum)


def apply_band(pool, adapter, topology, options, step, plan, observations, reference_to_layout):
    """Use only the last active survey, before the first free forecast step."""
    from icepack.constants import ice_density, water_density
    from ._icepack_native import _shared_context
    from ICESEE.src.parallelization.distributed_analysis import iter_local_ensemble_row_blocks
    from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble

    def aligned():
        layout = pool.layout
        col = int(plan.active_columns[-1])
        rows = np.asarray(plan.columns[col])
        n = len(reference_to_layout)
        if (topology.spatial_ranks != 1 or int(options["obs_index"][col]) != step+1
                or not np.array_equal(np.sort(rows), np.arange(n)+layout.block("s").global_offset)
                or not np.array_equal(np.sort(reference_to_layout), np.arange(n))):
            raise ValueError("Expected a complete collocated final surface survey")
        nodes = reference_to_layout[rows-layout.block("s").global_offset]
        order = np.argsort(nodes)
        sigma = active_observation_std(options, col, rows)
        bed = _shared_context(topology, options).bed.dat.data_ro.copy()
        return pool.snapshot_owned(), layout.local_slice("h"), bed, observations[rows, col][order], sigma[order]

    initial, h, bed, survey, sigma = collective_check(topology, aligned)
    mean = np.empty_like(survey, dtype=float)
    minimum = np.empty_like(mean)
    local = {i: values[h] for i, values in initial.members.items()}
    for rows, block in iter_local_ensemble_row_blocks(
            local, options["Nens"], topology.ensemble_comm, row_chunk_size=4096):
        mean[rows] = block.mean(axis=1)
        minimum[rows] = block.min(axis=1)
    floor = float(options["hThresh"])
    proposal = collective_check(topology, lambda: thickness_shift(
        mean, bed, survey, sigma, float(1-ice_density/water_density), floor))

    shift = collective_check(topology, lambda: bounded_shift(proposal, minimum, floor))

    def balance():
        updated = {}
        for i, prior in initial.members.items():
            values = prior.copy()
            values[h] = prior[h]+shift
            updated[i] = values
        # Reuse the existing physical finalizer and the incoming amplitude
        # on the new floating area. Do not append another analysis event.
        opts = dict(options, _analysis_event_active=True, _defer_melt=True)
        opts.pop("_analyzed_melt_amplitudes", None)
        pool.restore_and_finalize(LocalMemberEnsemble(initial.layout, updated), initial, step,
                                  adapter, topology=topology, icesee_kwargs=opts)
        if any(not np.isfinite(a).all() for a in pool.snapshot_owned().members.values()):
            raise ValueError("Nonfinite balanced geometry")

    collective_check(topology, balance)
    if topology.world_rank == 0:
        print("[ICESEE] bounded_surface " + json.dumps(dict(
            nodes=int(np.count_nonzero(shift)), limited=int(np.count_nonzero(shift != proposal)),
            max_m=float(np.abs(shift).max()),
            rms_m=float(np.sqrt(np.mean(shift**2))), step=int(step))), flush=True)
