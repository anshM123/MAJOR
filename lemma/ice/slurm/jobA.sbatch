#!/bin/bash
#SBATCH -J ep4-jobA
#SBATCH -p <PARTITION>            # fill in
#SBATCH -A <ACCOUNT>              # fill in
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=192G
#SBATCH -t 08:00:00
#SBATCH -o logs/%x-%j.out
# usage: sbatch slurm/jobA.sbatch <variant>   (default tomar1).  Re-submitting reuses the cached built problem
# (results/k4_<variant>_t0.5_prob.npz), so a build that finished before a timeout is not repeated.
cd "$SLURM_SUBMIT_DIR"
mkdir -p logs results
./run.sh 4 "${1:-tomar1}" 0.5
