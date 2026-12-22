#!/bin/bash
#SBATCH --job-name=RF-audit
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --time=00:30:00
set -euo pipefail
d=$1; hash=$2; summary="$d/pig82-rf-$hash-summary"
export ICESEE_SOURCE_ROOT="$d/letkf-r3-reforecast-$hash" ICESEE_SPACK_ROOT="$(dirname "$d")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
work="$summary/check-$SLURM_JOB_ID"
mkdir -m 700 "$work"
ln -s "$ICESEE_SOURCE_ROOT" "$work/ICESEE"
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
export PYTHONPATH="$work:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
cd "$summary"
shift 2
if [[ ${1:-} == --regions ]]; then
    shift
    python "$summary/audit_pig_melt_coverage.py" "$d" "$summary/melt-regions-$SLURM_JOB_ID.csv" "$@"
elif [[ ${1:-} == --annual ]]; then
    shift
    python "$summary/pig_reforecast_series.py" "$d" "$summary/annual-$SLURM_JOB_ID.csv" "$@"
else
    python "$summary/audit_pig_reforecast.py" "$d" "$hash" "$summary/pig-reforecast-$SLURM_JOB_ID.csv" "$@"
fi
