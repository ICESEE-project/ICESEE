"""Opt-in spatial uncertainty in initial thickness for native PIG experiments."""
import numpy as np


def geometry_prior(options):
    keys = ("pig_initial_thickness_sd_m", "pig_initial_correlation_length_m")
    if not any(k in options for k in keys):
        return None
    values = [options.get(k) for k in keys]
    if any(isinstance(v, bool) or not isinstance(v, (float, int)) or
           not np.isfinite(v) or v <= 0 for v in values):
        raise ValueError("Specify positive, finite thickness SD and correlation length in metres")
    if (not options.get("observation_data_file") or options.get("pig_allow_shared_geometry_prior")
            or options.get("execution_mode") != 3 or options.get("initial_perturbation_vars")
            or options.get("pig_analysis_state_policy") != "diagnostic_balance"
            or options.get("basal_melt_forecast") != "estimated_depth_law"
            or options.get("use_member_streaming") or options.get("use_store_streaming_analysis")):
        raise ValueError("Uncertain geometry requires external observations, resident mode 3, "
                         "diagnostic balance, depth-law melt and shared geometry disabled")
    return dict(method="random-fourier-v1", sd_m=values[0], length_m=values[1])


def sample_thickness(h, coords, member_id, options):
    """Draw a smooth field using common wave vectors on every spatial partition.

    Random phases and Gaussian frequencies approximate a squared exponential
    covariance. Taper the amplitude within three nominal SDs of the ice floor.
    """
    prior = geometry_prior(options)
    rng = np.random.default_rng(np.random.SeedSequence(
        [int(options["base_seed"]), int(member_id), 0x50494748]))
    waves = rng.normal(size=(32, 2)) / prior["length_m"]
    phases = rng.uniform(0., 2 * np.pi, len(waves))
    x, y = np.asarray(coords).T
    perturbation = np.zeros(len(h))
    for (kx, ky), phase in zip(waves, phases):
        perturbation += np.cos(x * kx + y * ky + phase)
    perturbation *= np.sqrt(2. / len(waves))
    floor = float(options["hThresh"])
    scale = np.clip((h - floor) / 3, 0., prior["sd_m"])
    return np.maximum(floor, h + scale * perturbation)
