#!/usr/bin/env bash
set -euo pipefail

# Refuse python3 -O / PYTHONOPTIMIZE=1 with literal exit 2!
if [ "${PYTHONOPTIMIZE:-0}" != "0" ] && [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "REFUSED: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} disables assertions" >&2
  exit 2
fi
for arg in "$@"; do
  if [ "$arg" = "-O" ] || [ "$arg" = "-OO" ]; then
    echo "REFUSED: optimization flag $arg disables assertions" >&2
    exit 2
  fi
done
PY=python3
if ! "$PY" -B -c "import sys; sys.exit(0 if __debug__ else 2)"; then
  echo "REFUSED: python3 running without __debug__ (e.g., -O)" >&2
  exit 2
fi

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

echo "=== [1/7] Theorem 1: 3-orthogonal axes exact thresholds & 13-vertex polytope ==="
"$PY" -B scripts/prove_theorem_1.py

echo "=== [2/7] Theorem 2: 3-equatorial (I_3322, MPRG Eq. 30), hexagon, 1-pt D6, S^1 ==="
"$PY" -B scripts/prove_theorem_2.py

echo "=== [3/7] Theorem 3: 2D (eta_A, eta_B) phase diagram, separation & Werner curves ==="
"$PY" -B scripts/prove_theorem_3.py

echo "=== [4/7] Zero-warning ISO C++17 independent cross-check ==="
TMPBIN="$(mktemp /tmp/pc852_cc_XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o "$TMPBIN"
"$TMPBIN"

echo "=== [5/7] Dynamic primary-source literature audit ==="
"$PY" -B scripts/audit_literature.py

echo "=== [6/7] Adversarial tamper suite ==="
"$PY" -B scripts/tamper_tests.py

echo "=== [7/7] Manifest SHA-256, hygiene, bytecode & leak checks ==="
"$PY" -B scripts/check_hygiene.py

echo "VERIFY_ALL=PASS"
