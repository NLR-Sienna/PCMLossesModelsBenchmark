#!/bin/bash
#SBATCH --account=wetoowiroc
#SBATCH --output=logs/%j-%x.out
#SBATCH --time=95:59:00
#SBATCH --qos=high
#SBATCH --partition=long
#SBATCH --licenses=gurobi@slurmdb:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50


# Load required modules
module load "julia/1.12.6"
module load gurobi


# Run simulation
julia --project=. --threads=50 jz_test_flowcancelling_lossless_cats_1000.jl