#!/usr/bin/env bash
# Regenerate every physics-engine result: gates, experiments, animations and the summary.
# Usage: bash physics/reproduce.sh            (PY=python3 and MATLAB=matlab can be overridden)
# Gate G1 calls MATLAB. Without MATLAB, set SKIP_G1=1; gates G3 and G5 still compare against the
# committed MATLAB outputs in matlab/figures.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
if [ ! -f ../matlab/figures/direct_benchmarks.csv ]; then
  (cd ../matlab && "${MATLAB:-matlab}" -batch reproduce_paper)
fi
[ "${SKIP_G1:-0}" = 1 ] || $PY tests/check_port_vs_matlab.py     # G1: Python port = MATLAB functions
$PY tests/gates_drake.py                                          # G2-G4: Drake physics and the benchmark
$PY experiments/run_experiments.py                                # E1-E4 (E2 takes about an hour)
$PY tests/gate_so4_vs_matlab.py                                   # G5: two-Astrobee SO(4) = MATLAB
$PY render/make_gifs.py                                           # GIF + MP4 for every experiment
$PY results/make_summary.py                                       # results/SUMMARY.md
