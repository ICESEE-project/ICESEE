#!/bin/bash
#SBATCH --job-name=LETKF-MPI-check
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=letkf-mpi-check-%j.out

set -euo pipefail
source_root="${ICESEE_SOURCE_ROOT:-}"
if [[ -z "$source_root" ]]; then
  source_root="${SLURM_SUBMIT_DIR:?}"
  while [[ "$source_root" != / && ! -f "$source_root/scripts/benchmarks/run_letkf_mpi_parity.py" ]]; do
    source_root="$(dirname "$source_root")"
  done
fi
[[ -f "$source_root/scripts/benchmarks/run_letkf_mpi_parity.py" ]] || exit 2
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh"
alias_dir="$PIG_DIR/pace_runs/letkf-mpi-${SLURM_JOB_ID:?}/imports"
[[ ! -e "$alias_dir" ]] || { echo "Existing MPI run directory" >&2; exit 2; }
mkdir -p "$alias_dir"
ln -s "$ICESEE_SOURCE_ROOT" "$alias_dir/ICESEE"
export PYTHONPATH="$alias_dir:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
cd "$ICESEE_SOURCE_ROOT"
srun --mpi=pmix --exact --exclusive -n 4 python scripts/benchmarks/run_letkf_mpi_parity.py 5 2 1
