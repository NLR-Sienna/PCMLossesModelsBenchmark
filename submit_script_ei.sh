#!/bin/bash
#SBATCH --account=txhvdcmiso
#SBATCH --output=logs/%j-%x.out
#SBATCH --time=8:59:00
#SBATCH --qos=high
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50


# Load required modules
module load "julia/1.12.6"
module load xpressmp


# Run simulation
julia --project=. --threads=50 jz_test_pwl_losses_ei.jl