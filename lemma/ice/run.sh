#!/bin/bash
# usage: ./run.sh <k> <variant> [t]     variant: tomar1 | tomar2 | complete | full
set -euo pipefail
cd "$(dirname "$0")"
source .venv/bin/activate
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
python jobA.py --k "$1" --variant "$2" --t "${3:-0.5}" --threads "${SLURM_CPUS_PER_TASK:-2}" 2>&1 | tee "logs/A_k$1_$2.log"
