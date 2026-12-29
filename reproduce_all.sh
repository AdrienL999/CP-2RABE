#!/usr/bin/env bash
# Standalone one-command reproduction script for CP-2RABE artifact
# Usage:
#   ./reproduce_all.sh figures-only        # Regenerate Figures 1-6 from included JSON logs (~5s)
#   ./reproduce_all.sh full [PBC_PREFIX]   # Compile & run all 3 C benchmarks + regenerate Figures 1-6
set -euo pipefail

MODE="${1:-figures-only}"
PBC_PREFIX="${2:-/usr/local}"
ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT_DIR"

if [[ "$MODE" == "full" ]]; then
  echo "[1/4] Compiling C harnesses against PBC at ${PBC_PREFIX}..."
  mkdir -p bin data figures
  PBC_INC="-I${PBC_PREFIX}/include"
  if [[ -f "${PBC_PREFIX}/lib/libpbc.a" ]]; then
    PBC_LIB="${PBC_PREFIX}/lib/libpbc.a"
  else
    PBC_LIB="-L${PBC_PREFIX}/lib -Wl,-rpath,${PBC_PREFIX}/lib -lpbc"
  fi
  gcc -O3 $PBC_INC src/bench_four_prime.c $PBC_LIB -lgmp -lm -o bin/bench_four_prime
  gcc -O3 $PBC_INC src/bench_planb_supp.c $PBC_LIB -lgmp -lm -o bin/bench_planb_supp
  gcc -O3 $PBC_INC src/bench_rev3_trials.c $PBC_LIB -lgmp -lm -o bin/bench_rev3_trials

  echo "[2/4] Running primary scaling benchmark (1024-bit & 2047-bit)..."
  taskset -c 0 ./bin/bench_four_prime 256 data/bench_omega1024.json
  taskset -c 0 ./bin/bench_four_prime 512 data/bench_omega2048.json

  echo "[3/4] Running three-suite endpoint & interleaved repeated-trial benchmarks..."
  taskset -c 0 ./bin/bench_planb_supp data/bench_planb_supp.json
  taskset -c 0 ./bin/bench_rev3_trials data/bench_rev3_trials.json
fi

echo "[4/4] Regenerating all 6 manuscript figures from data/*.json..."
python3 src/generate_schematic_figures.py
echo "[DONE] Figures written to ${ROOT_DIR}/figures/"
