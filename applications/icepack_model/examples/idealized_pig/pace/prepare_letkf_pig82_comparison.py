#!/usr/bin/env python3
"""Prepare matched 48-member EnKF and LETKF experiments on the same 82-year reference.

The inputs must be copied from the baseline account and independently verified
before calling this script. No truth or observations are regenerated.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

import yaml


INPUTS = (
    "extended_beta1000yrs_compact_idx20000.h5",
    "PigFull2017GeomFull.exp",
    "OLS_Trend_plus_Resid_9b9.tif",
)
OPTIONAL = ("PigFull2017GeomFull.yaml", "extended_beta1000yrs.yaml")
RELATIVE = {
    "initFile": "data/extended_beta1000yrs_compact_idx20000.h5",
    "paramsFile": "data/extended_beta1000yrs.yaml",
    "meshFile": "data/PigFull2017GeomFull.exp",
    "SMBFile": "data/OLS_Trend_plus_Resid_9b9.tif",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def prepare(baseline, reference, inputs, case):
    baseline, reference, inputs, case = (Path(p).resolve() for p in (baseline, reference, inputs, case))
    if case.exists():
        raise ValueError(f"Refusing to overwrite existing case: {case}")
    cfg = yaml.safe_load(baseline.read_text())
    model, opts = cfg["modeling-parameters"], cfg["enkf-parameters"]
    if any(model.get(key) != value for key, value in RELATIVE.items()):
        raise ValueError("Baseline input paths are not the expected relative paths")
    if (float(model["num_years"]) != 82 or float(model["timesteps_per_year"]) != .05
            or int(opts["Nens"]) != 32 or int(opts["model_nprocs"]) != 1
            or int(opts["execution_mode"]) != 3):
        raise ValueError("Baseline does not match the reviewed 82-year, 32-member mode-3 experiment")
    if any(not (inputs / name).is_file() for name in INPUTS):
        raise ValueError("One or more required physical inputs are missing")
    ref_paths = [reference / "params.yaml", reference / "data/true_nurged_states.h5",
                 reference / "data/synthetic_obs.h5"]
    if any(not p.is_file() for p in ref_paths):
        raise ValueError("Reference configuration, truth, or observations are missing")
    case.mkdir(parents=True)
    staged = case / "inputs"
    staged.mkdir()
    hashes = {"baseline": {"path": str(baseline), "sha256": digest(baseline)},
              "physical_inputs": {}, "reference": {}}
    for name in (*INPUTS, *OPTIONAL):
        source = inputs / name
        if source.is_file():
            dest = staged / name
            shutil.copyfile(source, dest)
            source_hash, dest_hash = digest(source), digest(dest)
            if source_hash != dest_hash:
                raise IOError(f"Staged input differs: {name}")
            hashes["physical_inputs"][name] = {"source": str(source), "sha256": dest_hash}
    for source in ref_paths:
        hashes["reference"][str(source)] = digest(source)
    # Both filters start from Jules's physics and control settings. The original
    # 32-member run is a historical reference, not the paired EnKF comparator.
    opts.update(Nens=48, reference_data_path=str(reference / "data"),
                reference_params_file=str(reference / "params.yaml"),
                generate_true_state=False, generate_synthetic_obs=False,
                generate_nurged_state=False, reference_generation_only=False,
                resume_from_checkpoint=False)
    opts.pop("run_stop_time", None)
    hashes["configurations"] = {}
    for algorithm in ("enkf", "letkf"):
        root = case / algorithm / "full"
        work = root / "idealized_pig"
        work.mkdir(parents=True)
        (work / "data").symlink_to(staged, target_is_directory=True)
        variant_cfg = yaml.safe_load(yaml.safe_dump(cfg))
        vopts = variant_cfg["enkf-parameters"]
        vopts["data_path"] = str(root / "output")
        if algorithm == "letkf":
            vopts.update(filter_type="LETKF", localization_flag=True,
                         localization_radius=50000.0, observation_error_model="diagonal",
                         letkf_taper="gaspari_cohn", observation_row_chunk_size=512,
                         letkf_target_chunk_size=64, analysis_memory_budget_mb=256,
                         pig_thickness_analysis="global")
            for key in ("enkf_observation_error_mode", "enkf_gain_formulation"):
                vopts.pop(key, None)
        else:
            # Retain Jules's unlocalized stochastic EnKF and its collocated
            # thickness analysis exactly; only the ensemble size differs.
            vopts["filter_type"] = "EnKF"
        params = root / "params.yaml"
        params.write_text(yaml.safe_dump(variant_cfg, sort_keys=False))
        hashes["configurations"][algorithm] = {"path": str(params), "sha256": digest(params)}
    (case / "input-provenance.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")
    print(f"Prepared {case}; verify source hashes against the baseline account before launch.")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", required=True, help="Jules's frozen run parameters")
    parser.add_argument("--reference-dir", required=True, help="Copied reference root with params.yaml and data/")
    parser.add_argument("--input-dir", required=True, help="Verified physical inputs copied from Jules")
    parser.add_argument("--case-dir", required=True, help="New directory; must not already exist")
    args = parser.parse_args()
    prepare(args.baseline, args.reference_dir, args.input_dir, args.case_dir)


if __name__ == "__main__":
    main()
