#!/bin/bash
set -euo pipefail

: "${ISSM_DIR:?Activate the pinned ISSM environment first}"
expected_source=b2f25df787b9165c0f95d9d4452f674750c2d579
actual_source="$(git -C "$ISSM_DIR" rev-parse HEAD)"
[[ "$actual_source" == "$expected_source" ]] || {
  echo "ISSM source differs from the pinned worker build: $actual_source" >&2
  exit 2
}
output="${1:?Pass a job-private output binary path}"
mkdir -p "$(dirname "$output")"
here="$(cd "$(dirname "$0")" && pwd -P)"
mpicxx -std=c++11 -O2 -DHAVE_CONFIG_H \
  -I"$ISSM_DIR" -I"$ISSM_DIR/src/c/main" \
  -I"$ISSM_DIR/externalpackages/petsc/install/include" \
  -I"$ISSM_DIR/externalpackages/triangle/install/include" \
  "$here/issm_worker.cpp" -L"$ISSM_DIR/lib" \
  -L"$ISSM_DIR/externalpackages/petsc/install/lib" \
  -Wl,-rpath,"$ISSM_DIR/lib" \
  -Wl,-rpath,"$ISSM_DIR/externalpackages/petsc/install/lib" \
  -lISSMCore -lISSMOverload -lISSMModules -lpetsc -o "$output"
sha256sum "$output" "$ISSM_DIR/bin/issm.exe"
