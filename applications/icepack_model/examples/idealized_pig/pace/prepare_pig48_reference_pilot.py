#!/usr/bin/env python3
"""Prepare a separate paired control pilot from an existing short reference.

The resulting directory has the same layout as the 82-year pair and works with
letkf_pig82_comparison.sbatch. It does not generate or alter reference data.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

import yaml


PHYSICAL = ("extended_beta1000yrs_compact_idx20000.h5",
            "PigFull2017GeomFull.exp", "OLS_Trend_plus_Resid_9b9.tif")
REFERENCE_FILES = ("params.yaml", "data/true_nurged_states.h5", "data/synthetic_obs.h5")
MODEL_KEYS = ("timesteps_per_year", "initFile", "paramsFile", "meshFile", "SMBFile",
              "water_to_ice", "water_density", "GLThresh", "uThresh", "hThresh",
              "bmr_increase_time")
OBS_KEYS = ("freq_obs", "obs_start_time", "obs_max_time", "sig_obs", "seed")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def prepare(paired_case, reference_run, physical_dir, pilot_case):
    paired, reference, physical, pilot = (Path(p).resolve() for p in
                                           (paired_case, reference_run, physical_dir, pilot_case))
    if pilot.exists():
        raise ValueError(f"Refusing to overwrite pilot case: {pilot}")
    if pilot == paired or paired in pilot.parents or pilot in paired.parents:
        raise ValueError("Pilot and full paired cases must be separate directories")
    paired_record = json.loads((paired / "input-provenance.json").read_text())
    reference_config = yaml.safe_load((reference / "params.yaml").read_text())
    ref_model, ref_opts = reference_config["modeling-parameters"], reference_config["enkf-parameters"]
    if float(ref_model["num_years"]) != .15 or float(ref_model["timesteps_per_year"]) != .05:
        raise ValueError("Expected the existing 0.15-year, 0.05-step reference")
    if ref_opts.get("basal_melt_spatial_policy", "evolving_depth") != "evolving_depth":
        raise ValueError("Expected an evolving-depth short reference")
    recorded = {}
    for line in (reference / "input-hashes.txt").read_text().splitlines():
        sha, filename = line.split(maxsplit=1)
        recorded[Path(filename).name] = sha
    # The original successful run recorded these exact input hashes, including
    # its generating parameter file. Do not silently substitute a new input.
    for name in ("params.yaml", *PHYSICAL):
        source = reference / name if name == "params.yaml" else physical / name
        if name not in recorded or not source.is_file() or digest(source) != recorded[name]:
            raise ValueError(f"Reference input hash mismatch or missing file: {source}")
    for name in REFERENCE_FILES:
        if not (reference / name).is_file():
            raise ValueError(f"Missing reference artifact: {reference / name}")
    configurations = {}
    for algorithm in ("enkf", "letkf"):
        source = paired / algorithm / "full" / "params.yaml"
        expected = paired_record["configurations"][algorithm]["sha256"]
        if digest(source) != expected:
            raise ValueError(f"Full-case configuration hash mismatch: {source}")
        cfg = yaml.safe_load(source.read_text())
        model, opts = cfg["modeling-parameters"], cfg["enkf-parameters"]
        if int(opts["Nens"]) != 48 or int(opts["model_nprocs"]) != 1 or str(opts["filter_type"]).lower() != algorithm:
            raise ValueError(f"Unexpected paired {algorithm} configuration")
        for key in MODEL_KEYS:
            if key in ref_model and model.get(key) != ref_model[key]:
                raise ValueError(f"Pilot reference model setting differs: {key}")
        for key in ("sig_obs", "seed"):
            if key in ref_opts and opts.get(key) != ref_opts[key]:
                raise ValueError(f"Pilot reference observation setting differs: {key}")
        model.update(num_years=ref_model["num_years"], nt=ref_model["nt"],
                     save_steps=list(ref_model.get("save_steps", [])))
        for key in OBS_KEYS:
            if key in ref_opts:
                opts[key] = ref_opts[key]
        opts.update(basal_melt_spatial_policy="evolving_depth", generate_true_state=False,
                    generate_synthetic_obs=False, generate_nurged_state=False,
                    reference_generation_only=False, resume_from_checkpoint=False,
                    reference_data_path=str(reference / "data"),
                    reference_params_file=str(reference / "params.yaml"),
                    data_path=str(pilot / algorithm / "full" / "output"))
        opts.pop("run_stop_time", None)
        configurations[algorithm] = cfg
    pilot.mkdir(parents=True)
    staged = pilot / "inputs"
    staged.mkdir()
    provenance = {"kind": "short software pilot; not paired 82-year accuracy data",
                  "paired_case": str(paired), "paired_provenance_sha256": digest(paired / "input-provenance.json"),
                  "source_run": str(reference), "physical_inputs": {}, "reference": {},
                  "configurations": {}}
    for name in PHYSICAL:
        source, target = physical / name, staged / name
        shutil.copyfile(source, target)
        if digest(target) != recorded[name]:
            raise IOError(f"Copied physical input differs: {target}")
        provenance["physical_inputs"][name] = {"source": str(source), "sha256": recorded[name]}
    for name in REFERENCE_FILES:
        path = reference / name
        provenance["reference"][str(path)] = digest(path)
    for algorithm, cfg in configurations.items():
        root = pilot / algorithm / "full"
        work = root / "idealized_pig"
        work.mkdir(parents=True)
        (work / "data").symlink_to(staged, target_is_directory=True)
        params = root / "params.yaml"
        params.write_text(yaml.safe_dump(cfg, sort_keys=False))
        provenance["configurations"][algorithm] = {"path": str(params), "sha256": digest(params)}
    (pilot / "input-provenance.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    print(f"Prepared separate existing-reference software pilot: {pilot}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired-case", required=True, help="Prepared 48-member full paired case")
    parser.add_argument("--reference-run", required=True, help="Existing short run containing params.yaml, input-hashes.txt and data/")
    parser.add_argument("--physical-dir", required=True, help="Original physical inputs used by the short run")
    parser.add_argument("--pilot-case", required=True, help="New separate output directory")
    args = parser.parse_args()
    prepare(args.paired_case, args.reference_run, args.physical_dir, args.pilot_case)


if __name__ == "__main__":
    main()
