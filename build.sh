#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
CXX=${CXX:-g++}
command -v "$CXX" >/dev/null 2>&1 || { echo "C++ compiler not found: $CXX" >&2; exit 1; }
mkdir -p "$ROOT/bin"
FLAGS=(-std=c++17 -O3 -DNDEBUG -fopenmp -pthread -Wall -Wextra
       -Wno-unused-parameter -Wno-sign-compare -Wno-unused-function -Wno-misleading-indentation)
if [[ ${NATIVE:-1} == 1 ]]; then FLAGS+=(-march=native); fi
"$CXX" "${FLAGS[@]}" -I"$ROOT/src" -I"$ROOT/third_party/shared_hnsw" \
  "$ROOT/src/main.cpp" -o "$ROOT/bin/surf"
"$CXX" "${FLAGS[@]}" -I"$ROOT/src" -I"$ROOT/third_party/shared_hnsw" \
  "$ROOT/src/benchmark.cpp" -o "$ROOT/bin/surf_benchmark"
echo "Built: bin/surf and bin/surf_benchmark"
