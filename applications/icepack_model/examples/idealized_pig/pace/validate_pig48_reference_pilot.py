"""Deep-validate a completed 48-member existing-reference PIG pilot."""
import argparse
import json
import math
from pathlib import Path

import yaml

from validate_letkf_short import require, summarize_checkpoint


def validate(case, algorithm, log):
    case, log = Path(case).resolve(), Path(log).resolve()
    root = case / algorithm / "full"
    output = root / "output"
    provenance = json.loads((case / "input-provenance.json").read_text())
    require(provenance.get("kind") == "short software pilot; not paired 82-year accuracy data",
            "not a marked existing-reference software pilot")
    cfg = yaml.safe_load((log / "params.run.yaml").read_text())
    model, opts = cfg["modeling-parameters"], cfg["enkf-parameters"]
    require(float(model["num_years"]) == .15 and int(model["nt"]) == 3
            and float(model["timesteps_per_year"]) == .05 and int(opts["Nens"]) == 48,
            "not the reviewed 48-member pilot")
    require(str(opts["filter_type"]).lower() == algorithm, "filter mismatch")
    require(not any(opts.get(k) for k in ("generate_true_state", "generate_synthetic_obs", "generate_nurged_state"))
            and bool(opts.get("reference_data_path")), "pilot must reuse reference data")
    require(not any((output / name).exists() for name in ("true_nurged_states.h5", "synthetic_obs.h5")),
            "pilot output unexpectedly contains generated reference artifacts")
    steps = output / "_mode3_state_history" / "steps"
    results = []
    for step in range(3):
        checked = summarize_checkpoint(steps / f"checkpoint_{step:08d}", 48)
        manifest, fields = checked["manifest"], checked["fields"]
        metadata = manifest["metadata"]
        require(bool(metadata["did_analysis"]) == (step < 2), f"unexpected analysis status at step {step}")
        require(int(metadata["analysis_events_completed"]) == min(step + 1, 2), "analysis count mismatch")
        require(math.isclose(float(metadata["model_time"]), (step + 1) * .05, abs_tol=1e-12),
                "checkpoint time mismatch")
        require(set(fields) == {"h", "u", "v", "s", "basal_melt_field"}, "unexpected physical fields")
        require(fields["h"]["min"] >= 30. - 1e-8, "thickness below 30 m floor")
        results.append({"step": step, "fields": fields, "analysis": bool(metadata["did_analysis"])})
    diagnostics = []
    for step in range(2):
        path = output / "_analysis_diagnostics" / f"analysis_{step:08d}.json"
        report = json.loads(path.read_text())
        require(int(report["timestep"]) == step and int(report["number_of_members"]) == 48,
                "diagnostics metadata mismatch")
        require(bool(report["truth_available"]), "truth diagnostics were not recorded")
        for stage in ("forecast", "raw_analysis", "controlled_analysis", "balanced_analysis"):
            require(set(report["stages"][stage]) == {"h", "u", "v", "s", "basal_melt_field"},
                    "diagnostics are missing fields")
            require(all(item["nonfinite_rows"] == 0 and item["rows"] > 0
                        for item in report["stages"][stage].values()), "nonfinite or empty diagnostic stage")
        diagnostics.append(str(path))
    log_text = (log / "stdout.log").read_text(errors="replace")
    require(log_text.count("[ICESEE_ANALYSIS] ") == 2, "expected exactly two analysis events")
    require(log_text.count("[ICESEE] analysis_increment_control ") == 2,
            "expected the bounded increment safeguard on both analyses")
    return {"status": "passed", "algorithm": algorithm, "members": 48,
            "analysis_events": 2, "steps": results, "diagnostics": diagnostics,
            "reference": opts["reference_data_path"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("algorithm", choices=("enkf", "letkf"))
    parser.add_argument("log")
    args = parser.parse_args()
    print(json.dumps(validate(args.case, args.algorithm, args.log), indent=2, sort_keys=True))
