#!/bin/bash
#SBATCH --account=gogpt
#SBATCH --job-name=rts_acopf
#SBATCH --output=logs/%A_%a-%x.out
#SBATCH --time=23:59:00
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
# 365 days / 4 days per case = 92 cases, all submitted at once (no concurrency cap).
#SBATCH --array=1-92

module load "julia/1.12.6"

julia --project=. --threads=${SLURM_CPUS_PER_TASK} rts_acopf_case.jl ${SLURM_ARRAY_TASK_ID}
