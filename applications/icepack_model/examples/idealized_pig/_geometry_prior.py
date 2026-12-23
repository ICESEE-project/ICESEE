"""Opt-in spatial uncertainty in initial thickness for native PIG experiments."""
import numpy as np


def geometry_prior(options):
    keys = ("pig_initial_thickness_sd_m", "pig_initial_correlation_length_m")
    background = options.get("pig_sample_background", False)
    if not isinstance(background, bool):
        raise ValueError("pig_sample_background must be a boolean")
    amplitude = options.get("pig_background_thickness_sd_m")
    if "pig_background_thickness_sd_m" in options and (
            not background or isinstance(amplitude, bool) or not isinstance(amplitude, (float, int))
            or not np.isfinite(amplitude) or amplitude <= 0):
        raise ValueError("Positive background thickness SD requires pig_sample_background")
    if not background and not any(k in options for k in keys):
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
    prior = dict(method="random-fourier-v1", sd_m=values[0], length_m=values[1])
    if background:
        prior["background"] = "independent-shared-draw-v1"
        if amplitude is not None and amplitude != prior["sd_m"]:
            prior["background_sd_m"] = amplitude
    return prior


def _smooth_draw(coords, length, seed):
    """Approximate a squared exponential covariance with partition-independent waves."""
    rng = np.random.default_rng(np.random.SeedSequence(seed))
    waves = rng.normal(size=(32, 2)) / length
    phases = rng.uniform(0., 2 * np.pi, len(waves))
    x, y = np.asarray(coords).T
    perturbation = np.zeros(len(x))
    for (kx, ky), phase in zip(waves, phases):
        perturbation += np.cos(x * kx + y * ky + phase)
    return perturbation * np.sqrt(2. / len(waves))


def sample_thickness(h, coords, member_id, options):
    """Optionally shift the prior center by one independent field per experiment.

    Each draw tapers over three of its own nominal standard deviations
    above the floor. An independent center scale preserves member spread
    away from clipping. Equal scales retain the original evaluation order.
    """
    prior = geometry_prior(options)
    seed = int(options["base_seed"])
    perturbation = _smooth_draw(coords, prior["length_m"], [seed, int(member_id), 0x50494748])
    floor = float(options["hThresh"])
    scale = np.clip((h - floor) / 3, 0., prior["sd_m"])
    if "background" in prior:
        center = _smooth_draw(coords, prior["length_m"], [seed, 0, 0x50494742])
        if "background_sd_m" in prior:
            center_scale = np.clip((h - floor) / 3, 0., prior["background_sd_m"])
            return np.maximum(floor, h + center_scale * center + scale * perturbation)
        perturbation += center
    return np.maximum(floor, h + scale * perturbation)
