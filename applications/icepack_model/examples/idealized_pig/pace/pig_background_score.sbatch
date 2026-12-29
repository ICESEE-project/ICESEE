#!/bin/bash
#SBATCH --job-name=PIG-physics
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
set -euo pipefail
d=$1; root=$2; summary=$3; shift 3
export ICESEE_SOURCE_ROOT="$root" ICESEE_SPACK_ROOT="$(dirname "$d")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
work="$summary/check-$SLURM_JOB_ID"
mkdir -m 700 "$work"
ln -s "$root" "$work/ICESEE"
source "$root/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
export PYTHONPATH="$work:$root:$PIG_DIR:${PYTHONPATH:-}"
cd "$work"
export SLURM_PROCID=0 SLURM_LOCALID=0
program=score_pig_background
if [[ ${1:-} == --annual-obs ]]; then
    shift
    bash "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/pace/build_pig_annual.py" \
        --observations "$d/pig82-enkf-spread125-truthfree-20261218/observation-values-only.h5" \
        --truth "$d/pig82-fixed-reference-20261217/data/true_nurged_states.h5" \
        --output "$summary/annual.h5" "$@" | tail -n 1 > "$work/annual.json"
    ln "$work/annual.json" "$summary/annual.json"
    cat "$summary/annual.json"
    exit
elif [[ ${1:-} == --annual-audit ]]; then
    program=audit_pig_cadence
    shift
elif [[ ${1:-} == --annual-score ]]; then
    program=score_pig_annual
    shift
elif [[ ${1:-} == --transitions ]]; then
    program=pig_transition_timing
    shift
elif [[ ${1:-} == --ring ]]; then
    program=pig_isolated_grounding
    shift
elif [[ ${1:-} == --next-survey ]]; then
    program=verify_pig_next_survey
    shift
elif [[ ${1:-} == --replicate ]]; then
    program=score_pig_replication
    shift
elif [[ ${1:-} == --pool ]]; then
    program=score_pig_linear_pool
    shift
elif [[ ${1:-} == --volume ]]; then
    program=audit_pig_volume
    shift
elif [[ ${1:-} == --local-error ]]; then
    program=audit_pig_local_error
    shift
elif [[ ${1:-} == --long-audit ]]; then
    program=audit_pig_long
    shift
elif [[ ${1:-} == --surface-audit ]]; then
    program=audit_pig_surface_band
    shift
elif [[ ${1:-} == --departures ]]; then
    program=pig_survey_watch
    shift
elif [[ ${1:-} == --first-survey ]]; then
    program=score_pig_first_survey
    shift
elif [[ ${1:-} == --paired ]]; then
    program=score_pig_paired_forecast
    shift
elif [[ ${1:-} == --spinup ]]; then
    program=pig_initial_speed
    shift
elif [[ ${1:-} == --node ]]; then
    program=pig_transition_node
    shift
fi
exec bash "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/pace/$program.py" "$d" "$summary/scores-$SLURM_JOB_ID.csv" "$@"
