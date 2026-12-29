"""Continue the final PIG analysis in an independent, forecast-only run."""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np

from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint
from ICESEE.src.parallelization.mode3_checkpointing import ResumePlan, schedule_digest
from ICESEE.src.parallelization.native_process_noise import NativeProcessNoiseAdapter
from ICESEE.src.utils.random_streams import process_noise_seed


def reforecast_policy(options):
    path = options.get("pig_reforecast_checkpoint")
    policy = options.get("pig_forecast_noise")
    if path is None and policy is None:
        return None
    if not path or policy not in ("replay", "reduced", "stationary", "fitted", "trend", "bounded_surface"):
        raise ValueError("Specify a reforecast checkpoint and replay, reduced, stationary, fitted, trend or bounded_surface")
    melt = "basal_melt_field"
    if (options.get("execution_mode") != 3 or options.get("mode3_export_ensemble_history")
            or not options.get("observation_data_file") or options.get("diagnostic_fork_checkpoint")
            or not options.get("analysis_enabled", True) or not options.get("basal_melt_trend_window")
            or options.get("process_noise_start_step", 0) != 0 or options.get("pig_center_melt_noise")
            or options.get("process_noise_schedule") != "every_step"
            or options.get("process_noise_normalization") != "physical_ar1"
            or options.get("process_noise_start") != "stationary"
            or options.get("process_noise_vars") != [melt]
            or options.get("process_noise_spatial_policy", {}).get(melt) != "global_scalar"
            or options.get("basal_melt_noise_basis") != "depth_amplitude"
            or options.get("basal_melt_forecast") != "estimated_depth_law"
            or not float(options["process_noise_correlation_time"]) > 0):
        raise ValueError("Reforecast requires resident external-observation PIG with scalar AR melt noise")
    if policy == "bounded_surface" and (
            int(options.get("model_nprocs") or 1) != 1
            or options.get("pig_analysis_state_policy") != "diagnostic_balance"
            or options.get("basal_melt_spatial_policy") != "fixed_initial_depth"
            or list(options.get("observed_params", ())) != ["s"]
            or options.get("use_store_streaming_analysis") or options.get("use_member_streaming")
            or options.get("pig_preanalysis_checkpoint")):
        raise ValueError("bounded_surface needs resident, single-spatial-rank, balanced surface-only PIG")
    return policy, str(path)


def parent_state(options, run_id, steps):
    """Check the parent schedule and run identity before reading any fields."""
    policy, path = reforecast_policy(options)
    path = Path(path).resolve()
    output = Path(options["data_path"]).resolve()
    if output in path.parents or path in output.parents or output == path:
        raise ValueError("Parent and reforecast output must be separate")
    manifest = validate_distributed_checkpoint(path, number_of_members=int(options["Nens"]),
                                               expected_run_id=run_id, deep=True)
    nt = int(options["nt"])
    meta = manifest["metadata"]
    if (len(steps) < 3 or steps[-1] >= nt - 1 or meta["completed_step"] != steps[-1]
            or meta["next_step"] != steps[-1] + 1 or meta["nt"] != nt
            or meta["model_time"] != options["t"][steps[-1] + 1]
            or not meta["did_analysis"] or meta["analysis_events_completed"] != len(steps)
            or meta["schedule_digest"] != schedule_digest(nt, steps)):
        raise ValueError("Reforecast needs the last accepted analysis on the same time grid")
    sha = hashlib.sha256((path / "manifest.json").read_bytes()).hexdigest()
    return dict(path=str(path), run_id=run_id, policy=policy, sha=sha,
                start=steps[-1]+1, events=len(steps))


def reforecast_plan(parent):
    return ResumePlan(True, Path(parent["path"]), parent["start"]-1, parent["start"],
                      parent["events"], notes=("Independent free forecast from final survey",))


def integrated_sd(sigma, alpha, steps):
    """SD of a sum of stationary AR(1) increments before amplitude clipping."""
    k = np.arange(1, steps)
    return sigma * np.sqrt(steps + 2 * np.sum((steps-k) * alpha**k))


def estimate_residual(history, slope, tau):
    """Fit an OU level SD from consecutive detrended analysis differences.

    At stationarity the variance of a difference at lag t is
    2 * level_variance * (1-exp(-t/tau)). Estimated analysis changes
    include measurement and analysis errors. This is a sensitivity only.
    """
    if len(history) < 3 or not np.isfinite([tau, slope]).all() or tau <= 0:
        raise ValueError("Fitted reforecast requires a valid trend history and time scale")
    t, values = np.asarray(history, dtype=float).T
    lag = np.diff(t)
    if not np.isfinite([t, values]).all() or np.any(lag <= 0):
        raise ValueError("Invalid reforecast analysis times or amplitudes")
    changes = np.diff(values) - slope * lag
    sd = np.sqrt(np.mean(changes**2 / (-2 * np.expm1(-lag / tau))))
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Residual variance unidentifiable from the analysis history")
    return float(t[-1]), float(values[-1]), float(sd)


def member_trends(history, slope, residual_sd, options):
    """Approximate slope uncertainty with an exponential covariance on analysis errors.

    Use the GLS design variance as a sensitivity scale around the existing
    robust slope. All members keep their assigned trend through a restart.
    """
    from statistics import NormalDist

    times = np.asarray(history, dtype=float)[:, 0]
    tau = float(options["process_noise_correlation_time"])
    limit = float(options["basal_melt_trend_limit"])
    count = int(options["Nens"])
    if (count < 2 or len(times) < 3 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0)
            or not np.isfinite([tau, limit, slope, residual_sd]).all()
            or tau <= 0 or residual_sd <= 0 or abs(slope) >= limit):
        raise ValueError("Cannot identify a bounded ensemble of melt trends")
    corr = np.exp(-np.abs(times[:, None] - times[None, :]) / tau)
    design = np.column_stack((np.ones_like(times), times-times.mean()))
    info = design.T @ np.linalg.solve(corr, design)
    scale = residual_sd * np.sqrt(np.linalg.inv(info)[1, 1])
    normal = NormalDist()
    offsets = np.array([normal.inv_cdf((i+.5)/count) for i in range(count)])
    offsets *= scale / offsets.std(ddof=1)
    room = limit - abs(slope)
    rng = np.random.default_rng([int(options["base_seed"]), 0x54524E44])
    return slope + rng.permutation(np.clip(offsets, -room, room))


def relax_amplitude(value, time, dt, options):
    """Propagate the offset from the moving trend over a physical substep."""
    start, mean, _ = options["_fitted_melt_residual"]
    if not np.isfinite([value, time, dt]).all() or time < start-1e-9 or dt <= 0:
        raise ValueError("Invalid melt reforecast time or amplitude")
    slope = float(options["_learned_melt_trend"])
    center = mean + slope * (time - start)
    decay = np.exp(-dt / float(options["process_noise_correlation_time"]))
    return center + (value - center) * decay


class ReforecastNoise(NativeProcessNoiseAdapter):
    """Replay scalar streams without reconstructing full spatial scratch files.

    The stationary experiment adds differences of a zero-start AR residual.
    Its two-year SD matches the old sum of increments over one survey interval.
    The latent residual is separate from the bounded physical melt amplitude.
    """

    def __init__(self, *args, start, **kwargs):
        super().__init__(*args, **kwargs)
        o = self.options
        self.policy, _ = reforecast_policy(o)
        self.start = start
        self.index = list(o["vec_inputs"]).index("basal_melt_field")
        self.sigma = float(o["sig_Q"][self.index])
        self.alpha = float(o["alpha"])
        self.white_scale = np.sqrt(1. - self.alpha**2)
        dt = float(o["dt"])
        # Reproduce the canonical multiplication order for the original draw.
        self.step_sd = np.sqrt(dt) * self.sigma * o["rho"]
        if self.policy in ("fitted", "trend"):
            self.level_sd = o["_fitted_melt_residual"][2]
        if self.policy == "stationary":
            steps = int(round(2. / dt))
            if steps < 1 or not np.isclose(steps*dt, 2.) or not 0 <= self.alpha < 1:
                raise ValueError("A two-year noise calibration requires a compatible time grid")
            self.level_sd = integrated_sd(self.sigma, self.alpha, steps) / np.sqrt(1.-self.alpha**(2*steps))

    def _increment(self, member_id, timestep, kwargs):
        if timestep < self.start or not 0 <= member_id < int(self.options["Nens"]):
            raise ValueError("Invalid reforecast cycle or member")
        stationary = self.policy == "stationary"
        last = self._last.get(member_id, self.start-1 if self.policy in ("stationary", "fitted", "trend") else -1)
        if timestep <= last:
            raise ValueError("Reforecast noise cannot be applied twice")
        z = self._melt_ar.get(member_id, 0.)
        for k in range(last+1, timestep+1):
            previous = z
            seed = process_noise_seed(self.options["base_seed"], k, member_id, self.index)
            white = np.random.default_rng(seed).standard_normal()
            z = white if k == 0 else self.alpha * previous + self.white_scale * white
        self._last[member_id], self._melt_ar[member_id] = timestep, z
        if self.policy in ("fitted", "trend"):
            # The physical amplitude already carries the previous residual.
            value = self.level_sd * self.white_scale * white
        elif stationary:
            value = self.level_sd * (z - previous)
        else:
            value = self.step_sd * z * (0.25 if self.policy == "reduced" else 1.)
        increment = np.zeros(self.nd)
        increment.reshape(int(self.options["total_state_param_vars"]), -1)[self.index] = value
        return increment
