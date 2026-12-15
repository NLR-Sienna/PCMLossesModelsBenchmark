#!/bin/bash
#SBATCH --account=txhvdcmiso
#SBATCH --output=logs/%j-%x.out
#SBATCH --time=71:59:00
#SBATCH --qos=high
#SBATCH --partition=long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50


# Load required modules
module load "julia/1.12.6"
#module load gurobi
module load xpressmp


# Run simulation
julia --project=. --threads=50 jz_test_flowcancelling_pwl_losses_cats_1000.jl