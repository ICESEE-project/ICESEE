"""Generate a new observation artifact from an existing, unchanged truth."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import yaml

from ICESEE.config.config_loader import load_yaml_to_dict
from ICESEE.src.utils.observation_coverage import CONFIG_KEYS, write_artifact_metadata
from ICESEE.src.utils.utils import UtilsFunctions

TRUTH_KEYS = (
    "num_years",
    "timesteps_per_year",
    "nt",
    "vec_inputs",
    "var_nd",
    "num_state_vars",
    "num_param_vars",
    "model_name",
    "model_solver",
    "initFile",
    "paramsFile",
    "meshFile",
    "SMBFile",
    "water_to_ice",
    "water_density",
    "GLThresh",
    "uThresh",
    "hThresh",
    "bmr_increase_time",
    "basal_melt_spatial_policy",
    "seed",
    "base_seed",
)


def flatten(config):
    result = {}
    for section in config.values():
        if isinstance(section, dict):
            result.update(section)
    return result


def regenerate(params, truth_params, truth, output, coordinates=None, *, design=None):
    """Write a separate reference directory; never overwrite source artifacts."""
    original_config = load_yaml_to_dict(str(truth_params))
    if design is None:
        config = load_yaml_to_dict(str(params))
    else:
        if params is not None:
            raise ValueError("Choose one of params or design")
        with Path(design).open() as handle:
            overrides = yaml.safe_load(handle)
        allowed = set(CONFIG_KEYS) | {
            "observed_vars", "observed_params", "sig_obs", "synthetic_observation_seed"
        }
        if not isinstance(overrides, dict) or not overrides:
            raise ValueError("Observation design must be a nonempty YAML mapping")
        unexpected = set(overrides) - allowed
        if unexpected:
            raise ValueError(f"Unknown observation design keys: {sorted(unexpected)}")
        settings = dict(original_config["enkf-parameters"])
        if "observation_times" in overrides or "observation_time_windows" in overrides:
            settings.pop("observation_times", None)
            settings.pop("observation_time_windows", None)
        settings.update(overrides)
        config = {**original_config, "enkf-parameters": settings}
    options = flatten(config)
    original = flatten(original_config)
    options.setdefault("base_seed", 42)
    original.setdefault("base_seed", 42)
    physical = config.get("modeling-parameters", {})
    old_physical = original_config.get("modeling-parameters", {})
    for key in set(physical) | set(old_physical):
        if key not in {"save_steps", "tag"} and physical.get(key) != old_physical.get(
            key
        ):
            raise ValueError(
                f"Truth modeling configuration differs in {key}; generate a new truth"
            )
    for key in TRUTH_KEYS:
        if options.get(key) != original.get(key):
            raise ValueError(
                f"Truth configuration differs in {key}; generate a new truth for that experiment"
            )
    config["enkf-parameters"].setdefault("base_seed", options["base_seed"])
    truth = Path(truth).resolve(strict=True)
    output = Path(output).absolute()
    if output.exists():
        raise FileExistsError(f"Refusing an existing output directory: {output}")
    names = options["vec_inputs"]
    if coordinates is not None:
        options["observation_node_coordinates"] = np.load(
            coordinates, allow_pickle=False
        )
    with h5py.File(truth, "r") as source:
        state = source["true_state"]
        nd, columns = state.shape
        dt = float(options["timesteps_per_year"])
        t = np.arange(columns, dtype=float) * dt
        sizes = options.get("var_nd")
        if isinstance(sizes, dict):
            sizes = [sizes[name] for name in names]
        layout_matches = bool(names) and (
            nd % len(names) == 0 if sizes is None
            else len(sizes) == len(names) and sum(sizes) == nd
        )
        if (
            not layout_matches
            or not columns or not np.isfinite(dt) or dt <= 0
            or not np.isclose(t[-1], float(options["num_years"]), rtol=0, atol=1e-9)
        ):
            raise ValueError("Truth shape and time grid do not match the configuration")
        manifest_path = truth.parent / "reference_manifest.json"
        if manifest_path.exists():
            manifest = json.loads(manifest_path.read_text())
            expected = {
                "generation_complete": True, "dataset": "true_state",
                "shape": [nd, columns], "dt": dt,
                "basal_melt_spatial_policy": original.get("basal_melt_spatial_policy", "evolving_depth"),
            }
            for key, value in expected.items():
                if manifest.get(key) != value:
                    raise ValueError(f"Truth reference manifest disagrees with {key}")
            if not np.isclose(manifest["final_time"], t[-1], rtol=0, atol=1e-9):
                raise ValueError("Truth reference manifest disagrees with final_time")
        options.update(
            nd=nd,
            nt=columns - 1,
            t=t,
            statevec_true=state,
            total_state_param_vars=len(names),
            default_run=True,
            even_distribution=True,
            subcomm=None,
        )
        data, errors, bed_masks, options = UtilsFunctions(
            options
        )._create_synthetic_observations()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent, prefix=".observations-") as temp:
        staging = Path(temp) / "reference"
        staging.mkdir()
        write_reference(staging, truth, config, data, errors, bed_masks, options)
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Refusing an existing output directory: {output}")
        staging.rename(output)
    return output


def write_reference(directory, truth, config, data, errors, bed_masks, options):
    with h5py.File(directory / "synthetic_obs.h5", "x") as handle:
        storage = dict(compression="gzip", compression_opts=1, shuffle=True) if data.size else {}
        rows = min(8192, data.shape[0])
        handle.create_dataset("hu_obs", data=data, chunks=(rows, 1) if data.size else None, **storage)
        handle.create_dataset("R", data=errors, chunks=(1, rows) if data.size else None, **storage)
        write_artifact_metadata(handle, options)
        for kind, masks in bed_masks.items():
            group = handle.require_group("bed_masks/" + kind)
            for field, mask in masks.items():
                group[field] = np.asarray(mask, dtype=np.uint8)
        handle["bed_snap_cols"] = np.asarray(options["bed_snap_cols"], dtype=np.int64)
        handle["obs_model_to_col_keys"] = np.asarray(options["ind_m"], dtype=np.int64)
        handle["obs_model_to_col_vals"] = np.arange(
            len(options["ind_m"]), dtype=np.int64
        )
        handle.attrs["truth_source"] = str(truth)
    (directory / "true_nurged_states.h5").symlink_to(truth)
    with (directory / "params.yaml").open("x") as handle:
        yaml.safe_dump(config, handle, sort_keys=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    experiment = parser.add_mutually_exclusive_group(required=True)
    experiment.add_argument(
        "--params",
        help="Configuration with the new observation coverage",
    )
    experiment.add_argument(
        "--design", help="Observation-only YAML overrides for the truth configuration"
    )
    parser.add_argument(
        "--truth-params",
        required=True,
        help="Frozen configuration used to generate the truth",
    )
    parser.add_argument(
        "--truth", required=True, help="Closed true_nurged_states.h5 file"
    )
    parser.add_argument(
        "--output", required=True, help="New reference directory; must not exist"
    )
    parser.add_argument(
        "--coordinates",
        help="Canonical node coordinates in a NumPy .npy file, in mesh units",
    )
    args = parser.parse_args()
    print(
        regenerate(args.params, args.truth_params, args.truth, args.output,
                   args.coordinates, design=args.design)
    )


if __name__ == "__main__":
    main()
