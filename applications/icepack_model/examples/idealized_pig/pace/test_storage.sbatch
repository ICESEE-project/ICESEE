#!/bin/bash
#SBATCH --job-name=ICESEE-store-checkpoint
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=icesee-storage-%j.out

set -euo pipefail

source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/src/tests/parallel_mpi/_store_checkpoint_worker.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/src/tests/parallel_mpi/_store_checkpoint_worker.py" ]] || exit 2
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
source "$ICESEE_SPACK_ROOT/scripts/activate.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
outdir="$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace_runs/storage-${SLURM_JOB_ID:?}"
mkdir -p "$outdir/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$outdir/imports/ICESEE"
export PYTHONPATH="$outdir/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$outdir/source-commit.txt"

srun --mpi=pmix --exact --exclusive --ntasks=1 --cpu-bind=cores \
  python -m pytest -q \
  "$ICESEE_SOURCE_ROOT/src/tests/test_distributed_checkpoint.py" \
  "$ICESEE_SOURCE_ROOT/src/tests/test_distributed_streaming_runtime.py" \
  "$ICESEE_SOURCE_ROOT/src/tests/test_distributed_native_runtime.py" \
  "$ICESEE_SOURCE_ROOT/src/tests/test_icepack_mode3_runner.py" \
  > "$outdir/pytest.log" 2>&1
srun --mpi=pmix --exact --exclusive --ntasks=4 --cpu-bind=cores \
  python "$ICESEE_SOURCE_ROOT/src/tests/parallel_mpi/_store_checkpoint_worker.py" \
  "$outdir/mpi-checkpoint" > "$outdir/mpi.log" 2>&1
echo "Storage checks passed: $outdir"
