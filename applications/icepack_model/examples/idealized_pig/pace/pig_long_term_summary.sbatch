#!/bin/bash
#SBATCH --job-name=PIG82-long-summary
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
# Supply a clean analysis checkout, frozen baseline, then control / sensitivity pairs.
set -euo pipefail
[[ $# -ge 6 && $(( $# % 2 )) -eq 0 && "$1" == /* && "$2" == /* ]]
export ICESEE_SOURCE_ROOT="$1"
export ICESEE_SPACK_ROOT="$(dirname "$(dirname "$1")")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
baseline="$2"
shift 2
work="$PWD/report-${SLURM_JOB_ID:?}"
mkdir -m 700 "$work"
ln -s "$ICESEE_SOURCE_ROOT" "$work/ICESEE"
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
cd "$work"
export PYTHONPATH="$work:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > analysis-commit.txt
files=()
while (( $# )); do
    control="$1"
    candidate="$2"
    shift 2
    python - "$control" "$candidate" <<'PY'
import json
from pathlib import Path
import sys

a, b = map(Path, sys.argv[1:])
def load(root, file):
    return json.loads((root / file).read_text())

x, y = [load(root, "provenance.json")["study"] for root in (a, b)]
if x["variant"] != "control" or y != dict(x, variant="moderate-rtpp"):
    raise ValueError("Expected matching seeds for control and moderate-rtpp")
for name in ("enkf", "letkf"):
    file = f"{name}/full/output/_analysis_diagnostics/analysis_00000299.json"
    stages = [load(root, file)["stages"]["forecast"] for root in (a, b)]
    hashes = [{k: v["owned_digests"] for k, v in item.items()} for item in stages]
    if hashes[0] != hashes[1] or len(hashes[0]) != 5:
        raise ValueError(f"First forecast differs between treatments for {name}")
PY
    # Re-score the earlier controls to add the time-aligned melt diagnostic.
    aligned="$work/$(basename "$control").json"
    python "$PIG_DIR/pace/score_pig_melt_experiment.py" --baseline "$baseline" \
        --candidate "$control/letkf/full" --paired-enkf "$control/enkf/full" --output "$aligned"
    python - "$control/scores-letkf.json" "$aligned" <<'PY'
import json
from pathlib import Path
import sys

original, rescored = [json.loads(Path(f).read_text()) for f in sys.argv[1:]]
for row in rescored["results"]:
    for key in ("candidate", "paired_enkf"):
        if row["year"] < 82:
            del row[key]["current_melt_partition"]
if original != rescored:
    raise ValueError("Re-scored control disagrees with its original report")
PY
    files+=("$aligned" "$candidate/scores-letkf.json")
    for alg in enkf letkf; do
        python "$PIG_DIR/pace/pig_innovation_calibration.py" "$candidate/$alg/full" --filter "$alg" \
            --sigma 0.1 > "$(basename "$candidate")-$alg-calibration.json"
    done
done
python "$PIG_DIR/pace/summarize_pig_melt_study.py" "${files[@]}" --output "$work/long-term.json"
