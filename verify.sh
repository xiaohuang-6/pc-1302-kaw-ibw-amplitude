#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

TMPD="$(mktemp -d)"
trap 'rm -rf "$TMPD"' EXIT

g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -o "$TMPD/vm_ibw_solver" cpp/vm_ibw_solver.cpp -lm
"$TMPD/vm_ibw_solver" "$TMPD/cpp_output.json"
if [[ "${PC1302_BOOTSTRAP_CPP:-0}" == "1" ]]; then
    cp "$TMPD/cpp_output.json" data/cpp_output.json
fi
cmp -s "$TMPD/cpp_output.json" data/cpp_output.json || {
    echo "FAIL: regenerated cpp_output.json differs from data/cpp_output.json" >&2
    exit 1
}

python3 -B verify.py --cpp-json "$TMPD/cpp_output.json"
