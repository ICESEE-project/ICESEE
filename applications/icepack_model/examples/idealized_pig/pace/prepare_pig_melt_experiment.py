"""Prepare a paired PIG sensitivity, or check its immutable inputs before launch.

Use --frozen pig82-enkf-spread125-truthfree-20261218 for production, or
--smoke --frozen pig48-truthfree-pilot-20261218 for the three-step fixture.
Both filters share the same copied observations and physical inputs. No
synthetic truth or baseline results are needed by the simulations.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import yaml

if __package__:
    from .comparison_pin import require_clean_source
else:
    from comparison_pin import require_clean_source


# SHA-256 of the original closed case's provenance.json, including the input
# hashes, the observation file hash and the EnKF base configuration hash.
FROZEN = {
    "full": "90b5812e3cffbec81f692ef253aac194fae2dc88e1558453dd462a560570a2a6",
    "smoke": "288ea89880886e799c959f9b101a7c77c5d5c751cc3b26724eeb967b312f0441",
}
LETKF = dict(filter_type="LETKF", pig_thickness_analysis="global", localization_flag=True,
             localization_radius=20000., observation_error_model="diagonal",
             letkf_taper="gaspari_cohn", observation_row_chunk_size=512,
             letkf_target_chunk_size=64, analysis_memory_budget_mb=256)
THICKNESS_VARIANTS = ("thickness-rtpp", "flotation-rtpp")
DIAGNOSTIC_VARIANTS = (*THICKNESS_VARIANTS, "moderate-rtpp", "centered-noise", "local-limits",
                       "background", "background-moderate-rtpp")
VARIANTS = ("control", "no-trend", "no-noise", "no-rtpp", "lower-inflation",
            "geometry", "shifted-melt", "geometry-shifted-melt", *DIAGNOSTIC_VARIANTS)


def study_settings(seed, variant):
    if seed is None and variant == "control":
        return None
    if type(seed) is not int or not 0 <= seed < 2**31:
        raise ValueError("a study requires --study-seed in [0, 2**31)")
    if variant not in VARIANTS:
        raise ValueError("unknown study variant")
    return dict(seed=seed, variant=variant)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def checked(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Input hash mismatch for {path}")
    return path


def revision(source):
    require_clean_source(source)
    return subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()


def configure(base, case, algorithm, smoke, study_seed=None, variant="control"):
    cfg = copy.deepcopy(base)
    opts = cfg["enkf-parameters"]
    if algorithm == "letkf":
        del opts["enkf_gain_formulation"], opts["enkf_observation_error_mode"]
        opts.update(LETKF)
    elif algorithm != "enkf":
        raise ValueError("expected enkf or letkf")
    opts.update(
        data_path=str(case / algorithm / "full/output"),
        observation_data_file=str(case / "observation-values-only.h5"),
        Nens=4 if smoke else 48, checkpoint_every=1 if smoke else 20,
        checkpoint_keep_last=0, mode3_export_ensemble_history=False,
        inflation_factor=1.15, pig_analysis_increment_policy="bounded_adaptive",
        pig_local_collocation_verified=True, pig_local_fallback_threshold=.5,
        pig_local_min_analysis_step=.001, pig_max_local_limited_fraction=.01,
        pig_analysis_rejection_diagnostics=True, basal_melt_spatial_policy="fixed_initial_depth",
        basal_melt_forecast="estimated_depth_law", basal_melt_amplitude_trend=0.,
        basal_melt_trend_window=6, basal_melt_trend_limit=3.,
        basal_melt_noise_basis="depth_amplitude", process_noise_vars=["basal_melt_field"],
        process_noise_spatial_policy={"basal_melt_field": "global_scalar"},
        process_noise_schedule="every_step", process_noise_normalization="physical_ar1",
        process_noise_correlation_time=2., process_noise_start="stationary",
        sig_Q=[0., 0., 0., 0., .05],
    )
    if study_settings(study_seed, variant):
        opts.update(base_seed=study_seed, seed=study_seed)
        if variant == "no-trend":
            del opts["basal_melt_trend_window"], opts["basal_melt_trend_limit"]
        elif variant == "no-noise":
            opts["sig_Q"][-1] = 0.
        elif variant == "no-rtpp":
            opts.update(analysis_spread_relaxation=0., analysis_spread_relaxation_factors={})
        elif variant == "lower-inflation":
            opts["inflation_factor"] = 1.05
        if variant in DIAGNOSTIC_VARIANTS:
            opts.update(analysis_stage_diagnostics=True, pig_save_forecast_means=True)
        if variant in ("moderate-rtpp", "background-moderate-rtpp", *THICKNESS_VARIANTS):
            weight = .35 if variant in THICKNESS_VARIANTS else .6
            opts.update(analysis_spread_relaxation_method="rtpp",
                        analysis_spread_relaxation_factors={"h": weight, "basal_melt_field": .6})
        if variant == "flotation-rtpp":
            opts["pig_flotation_contraction"] = .5
        if variant == "centered-noise":
            opts["pig_center_melt_noise"] = True
        if variant == "local-limits":
            opts["pig_local_fallback_threshold"] = 1.
        if variant in ("geometry", "geometry-shifted-melt", "background", "background-moderate-rtpp"):
            opts.update(pig_initial_thickness_sd_m=5., pig_initial_correlation_length_m=20000.,
                        pig_allow_shared_geometry_prior=False)
        if variant in ("background", "background-moderate-rtpp"):
            opts["pig_sample_background"] = True
        if variant in ("shifted-melt", "geometry-shifted-melt"):
            opts["basal_melt_fixed_profile"] = "warm"
    return cfg


def prepare(source, case, frozen, smoke, letkf_config=None, study_seed=None, variant="control"):
    study = study_settings(study_seed, variant)
    commit = revision(source)
    kind = "smoke" if smoke else "full"
    provenance = checked(frozen / "provenance.json", FROZEN[kind])
    original = json.loads(provenance.read_text())
    if any(case == p or p in case.parents or case in p.parents for p in (source, frozen)):
        raise ValueError("case must be isolated from source and frozen inputs")
    if letkf_config:
        opts = yaml.safe_load(letkf_config.read_text())["enkf-parameters"]
        if any(opts.get(k) != v for k, v in LETKF.items()):
            raise ValueError("LETKF settings differ from the 20 km adaptive replay")
    params = checked(frozen / "enkf/full/params.yaml", original["configuration_sha256"]["enkf"])
    base = yaml.safe_load(params.read_text())
    files = {f"inputs/{name}": sha for name, sha in original["physical_inputs"].items()}
    files["observation-values-only.h5"] = original["observation_sha256"]
    case.mkdir(mode=0o700)
    (case / "inputs").mkdir()
    for path, sha in files.items():
        shutil.copyfile(checked(frozen / path, sha), case / path)
        checked(case / path, sha)
    for alg in ("enkf", "letkf"):
        full = case / alg / "full"
        work = full / "idealized_pig"
        work.mkdir(parents=True)
        (work / "data").symlink_to(case / "inputs", target_is_directory=True)
        params = full / "params.yaml"
        config = configure(base, case, alg, smoke, study_seed, variant)
        params.write_text(yaml.safe_dump(config, sort_keys=False))
        files[str(params.relative_to(case))] = digest(params)
    record = dict(kind=kind, source_commit=commit, frozen=str(frozen), frozen_sha256=FROZEN[kind],
                  ranks=4 if smoke else 16, files=files)
    if study:
        record["study"] = study
    (case / "provenance.json").write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    print(f"Prepared paired {kind} case {case} at {commit}")


def preflight(source, case, algorithm, ranks, resume, log):
    from ICESEE.src.parallelization.checkpoint_continuation import latest_progress
    from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint

    provenance = case / "provenance.json"
    record = json.loads(provenance.read_text())
    if revision(source) != record["source_commit"] or ranks != record["ranks"]:
        raise ValueError("source or ranks differ from prepared experiment")
    for path, sha in record["files"].items():
        checked(case / path, sha)
    root = case / algorithm / "full"
    output = root / "output"
    cfg = yaml.safe_load((root / "params.yaml").read_text())
    opts, model = cfg["enkf-parameters"], cfg["modeling-parameters"]
    if (output.is_symlink() or Path(opts["data_path"]) != output
            or (root / "idealized_pig/data").resolve() != case / "inputs"
            or Path(opts["observation_data_file"]) != case / "observation-values-only.h5"):
        raise ValueError("case paths changed since preparation")
    pin = root / "run-pin.json"
    identity = dict(source_commit=record["source_commit"], ranks=ranks,
                    inputs_sha256=digest(provenance), params_sha256=digest(root / "params.yaml"))
    if resume:
        if json.loads(pin.read_text()) != identity:
            raise ValueError("resume identity differs")
        progress = latest_progress(output, nt=model["nt"], members=opts["Nens"],
                                   dt=model["timesteps_per_year"])
        if not 0 < progress["next_step"] < model["nt"]:
            raise ValueError("resume requires an incomplete run with a committed checkpoint")
        validate_distributed_checkpoint(Path(progress["manifest"]).parent,
                                        number_of_members=opts["Nens"], deep=True)
        (log / "resume-checkpoint.json").write_text(json.dumps(progress, indent=2))
        opts.update(resume_from_checkpoint=True, initialize_ensemble=0)
    else:
        if output.exists():
            raise FileExistsError(f"preserving existing {output}")
        with pin.open("x") as stream:
            json.dump(identity, stream, indent=2)
    (log / "params.run.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    shutil.copyfile(provenance, log / "provenance.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "case", "frozen", "letkf-config", "log"):
        parser.add_argument("--" + name, type=Path, required=name in ("source", "case"))
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--study-seed", type=int)
    parser.add_argument("--variant", choices=VARIANTS, default="control")
    parser.add_argument("--preflight", choices=("enkf", "letkf", "open"))
    parser.add_argument("--ranks", type=int)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    source, case = args.source.resolve(), args.case.resolve()
    if args.preflight:
        if args.study_seed is not None or args.variant != "control":
            parser.error("preflight reads study settings from the prepared case")
        if not args.log or not args.ranks:
            parser.error("--preflight requires --log and --ranks")
        preflight(source, case, args.preflight, args.ranks, args.resume, args.log)
    elif args.frozen:
        prepare(source, case, args.frozen.resolve(), args.smoke, args.letkf_config,
                args.study_seed, args.variant)
    else:
        parser.error("preparation requires --frozen")


if __name__ == "__main__":
    main()
