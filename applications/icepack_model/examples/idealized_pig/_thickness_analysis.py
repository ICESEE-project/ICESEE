"""Assimilate collocated surface elevations into native PIG thickness rows."""

import numpy as np


def thickness_analysis_policy(options):
    from ICESEE.src.parallelization.distributed_analysis import resolve_gain_formulation

    from ICESEE.src.utils.observation_coverage import observed_fields

    fields = observed_fields(options)
    surface_survey = "s" in fields and "h" not in fields
    supported = (
        int(options.get("execution_mode", 3)) == 3
        and str(options.get("filter_type", "EnKF")).lower() == "enkf"
        and resolve_gain_formulation(options) == "prescribed_r"
    )
    policy = str(options.get("pig_thickness_analysis", "auto")).lower()
    if policy == "auto":
        return "collocated_surface" if supported and surface_survey else "global"
    if policy not in {"collocated_surface", "global"}:
        raise ValueError("pig_thickness_analysis must be auto, global or collocated_surface")
    if policy == "collocated_surface" and not supported:
        raise ValueError("collocated_surface requires native Mode 3 stochastic EnKF with prescribed_r")
    if policy == "collocated_surface" and not surface_survey:
        raise ValueError("collocated_surface requires observed surface elevation (s) and excludes direct thickness (h)")
    return policy


class CollocatedThicknessAnalysis:
    """Use the surface measurement at the same PIG node for each thickness row."""

    def __init__(self, layout):
        h, s = layout.block("h"), layout.block("s")
        if (h.global_size, h.owned_start, h.owned_stop) != (s.global_size, s.owned_start, s.owned_stop):
            raise ValueError("collocated_surface requires h and s to share nodal ownership")
        self.h_owned = layout.local_slice("h")
        self.h_global = h.global_owned_interval
        self.s_global = s.global_owned_interval

        self.batches = []

    def add_batch(self, batch, predicted, errors):
        """Map routed surface IDs into packed thickness rows on this spatial rank."""
        if errors is None or batch.observation_variances is None:
            raise ValueError("collocated_surface requires member perturbations and diagonal variances")
        direct_h = (batch.observation_ids >= self.h_global[0]) & (batch.observation_ids < self.h_global[1])
        if np.any(direct_h):
            raise ValueError("collocated_surface cannot discard direct thickness observations")
        surface = (batch.observation_ids >= self.s_global[0]) & (batch.observation_ids < self.s_global[1])
        offsets = batch.observation_ids[surface] - self.s_global[0]
        if offsets.size:
            surface_ensemble = predicted[surface]
            deviations = surface_ensemble - surface_ensemble.mean(axis=1, keepdims=True)
            denominator = np.einsum("ij,ij->i", deviations, deviations)
            denominator += (predicted.shape[1] - 1) * batch.observation_variances[surface]
            weights = deviations / denominator[:, None]
            innovations = batch.values[surface, None] + errors[surface] - surface_ensemble
            self.batches.append((offsets, weights, innovations))

    def finish(self):
        self.observed = np.zeros(self.h_owned.stop - self.h_owned.start, dtype=bool)
        self.observed_rows = np.empty(0, dtype=np.int64)
        if self.batches:
            offsets, weights, innovations = (np.concatenate(parts) for parts in zip(*self.batches))
            self.batches.clear()
            order = np.argsort(offsets)
            offsets = offsets[order]
            if np.any(np.diff(offsets) == 0):
                raise ValueError("collocated_surface requires one surface observation per active node")
            self.observed_rows = self.h_owned.start + offsets
            self.observed[offsets] = True
            self.gain_weights = weights[order]
            self.innovations = innovations[order]
        return self.update

    def update(self, rows, forecast, global_analysis):
        start = max(rows.start, self.h_owned.start)
        stop = min(rows.stop, self.h_owned.stop)
        if start >= stop:
            return global_analysis
        thickness = slice(start - rows.start, stop - rows.start)
        global_analysis[thickness] = forecast[thickness]
        first, last = np.searchsorted(self.observed_rows, [start, stop])
        if first == last:
            return global_analysis
        indices = self.observed_rows[first:last] - rows.start
        h = forecast[indices]
        h_prime = h - h.mean(axis=1, keepdims=True)
        gain = np.einsum("ij,ij->i", h_prime, self.gain_weights[first:last])
        global_analysis[indices] += gain[:, None] * self.innovations[first:last]
        return global_analysis

    def apply_controls(self, *, analysis_vec, forecast_vec, global_rows, icesee_kwargs):
        from ICESEE.src.parallelization._mpi_analysis_functions import apply_analysis_controls_local

        controlled = apply_analysis_controls_local(
            analysis_vec, forecast_vec, global_rows, icesee_kwargs)
        h = np.flatnonzero((global_rows >= self.h_global[0]) & (global_rows < self.h_global[1]))
        # A node with no surface observation retains its prior, including its spread.
        unobserved = h[~self.observed[global_rows[h] - self.h_global[0]]]
        controlled[unobserved] = forecast_vec[unobserved]
        return controlled
