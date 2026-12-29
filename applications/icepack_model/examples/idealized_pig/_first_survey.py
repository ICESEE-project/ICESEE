"""Controlled reruns from a PIG checkpoint before the first active survey."""
import hashlib
from pathlib import Path

from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint
from ICESEE.src.parallelization.mode3_checkpointing import schedule_digest


def survey_policy(options):
    path = options.get("pig_preanalysis_checkpoint")
    policy = options.get("pig_first_melt_update")
    if path is None and policy is None:
        return None
    if (not path or policy not in ("replay", "defer")
            or options.get("execution_mode") != 3 or not options.get("observation_data_file")
            or not options.get("analysis_enabled", True) or options.get("mode3_export_ensemble_history")
            or options.get("pig_analysis_state_policy") != "diagnostic_balance"
            or options.get("basal_melt_forecast") != "estimated_depth_law"
            or options.get("pig_reforecast_checkpoint") or options.get("diagnostic_fork_checkpoint")
            or options.get("use_store_streaming_analysis") or options.get("use_member_streaming")):
        raise ValueError("First-survey replay or defer needs a resident external PIG depth-law run "
                         "and a separate pre-analysis checkpoint")
    return policy, str(path)


def preanalysis_parent(options, run_id, steps):
    policy, path = survey_policy(options)
    path = Path(path).resolve()
    output = Path(options["data_path"]).resolve()
    if output in path.parents or path in output.parents or output == path:
        raise ValueError("First-survey output must be separate from its parent")
    manifest = validate_distributed_checkpoint(path, number_of_members=int(options["Nens"]),
                                               expected_run_id=run_id, deep=True)
    m = manifest["metadata"]
    nt = int(options["nt"])
    start = m["next_step"]
    if (not steps or not 0 < start <= steps[0] or m["completed_step"] != start-1
            or m["model_time"] != options["t"][start] or m["nt"] != nt
            or m["did_analysis"] or m["analysis_events_completed"] != 0
            or m.get("melt_amplitude_history") or m["schedule_digest"] != schedule_digest(nt, steps)):
        raise ValueError("Expected a committed forecast before the first active survey")
    sha = hashlib.sha256((path / "manifest.json").read_bytes()).hexdigest()
    return dict(path=str(path), run_id=run_id, policy=policy, sha=sha, start=start, events=0)
