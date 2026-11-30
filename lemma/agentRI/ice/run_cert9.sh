#!/bin/bash
# Exact-data three-replica relaxation + rational dual certificate for RI_9 (and optionally RI_11).
# Needs: python3 with numpy, scipy, sympy, cvxpy (Clarabel), python-flint.  Run from agentRI/ice/.
set -e
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
python3 cert_rep3.py 9 2>&1 | tee ice/cert9.log
# optional: N = 11 (about 4.4k moment variables)
if [ "${RUN11:-0}" = "1" ]; then python3 cert_rep3.py 11 2>&1 | tee ice/cert11.log; fi
