"""Prepare three otherwise matched mode-3 runs from the frozen PIG inputs."""
import argparse
import json
from pathlib import Path

import yaml

if __package__:
    from . import prepare_pig_melt_experiment as paired
else:
    import prepare_pig_melt_experiment as paired


ARMS = ("open", "enkf", "letkf")
SEEDS = (137, 211)
VARIANTS = {10: "displaced-background-v1", 100: "displaced-background-100m-v1"}


def configuration(base, case, arm, seed, smoke=False, background_sd=10):
    """Shift the mean initial melt by 10 m/yr without changing its prior width."""
    if arm not in ARMS or background_sd not in VARIANTS or type(seed) is not int or not 0 <= seed < 2**31:
        raise ValueError("Unknown forecast arm or sampling seed")
    alg = "enkf" if arm == "open" else arm
    cfg = paired.configure(base, case, alg, smoke, seed, "background-moderate-rtpp")
    opts = cfg["enkf-parameters"]
    opts.update(data_path=str(case / arm / "full/output"),
                pig_initial_thickness_sd_m=10., basal_melt_prior_scale_bounds=[.5, 2.5])
    if background_sd != 10:
        opts["pig_background_thickness_sd_m"] = float(background_sd)
    if arm == "open":
        # The learned slope needs analyses. With no updates retain the common
        # zero prior drift, the same scalar process noise and physical bounds.
        del opts["basal_melt_trend_window"], opts["basal_melt_trend_limit"]
        opts.update(analysis_enabled=False, pig_save_forecast_means=False,
                    analysis_stage_diagnostics=False, pig_analysis_rejection_diagnostics=False)
    return cfg


def prepare(source, case, frozen, seed, smoke=False, ranks=16, background_sd=10):
    if seed not in SEEDS:
        raise ValueError("Unknown sampling seed for archived triplet")
    if background_sd not in VARIANTS:
        raise ValueError("Expected a nominal background scale of 10 or 100 m")
    if ranks not in (16, 24):
        raise ValueError("Full runs use 16 or 24 ranks for 48 members")
    paired.prepare(source, case, frozen, smoke, study_seed=seed, variant="background-moderate-rtpp")
    path = case / "provenance.json"
    record = json.loads(path.read_text())
    base = yaml.safe_load((frozen / "enkf/full/params.yaml").read_text())
    for arm in ARMS:
        full = case / arm / "full"
        if arm == "open":
            work = full / "idealized_pig"
            work.mkdir(parents=True)
            (work / "data").symlink_to(case / "inputs", target_is_directory=True)
        params = full / "params.yaml"
        cfg = configuration(base, case, arm, seed, smoke, background_sd)
        params.write_text(yaml.safe_dump(cfg, sort_keys=False))
        record["files"][str(params.relative_to(case))] = paired.digest(params)
    record.update(study=dict(seed=seed, variant=VARIANTS[background_sd]), ranks=4 if smoke else ranks)
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "case", "frozen"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--seed", type=int, choices=SEEDS, required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--ranks", type=int, choices=(16, 24), default=16)
    parser.add_argument("--background-sd", type=int, choices=VARIANTS, default=10)
    args = parser.parse_args()
    prepare(args.source.resolve(), args.case.resolve(), args.frozen.resolve(), args.seed, args.smoke,
            args.ranks, args.background_sd)
