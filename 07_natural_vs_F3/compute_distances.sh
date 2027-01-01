#!/bin/bash -l
#SBATCH --job-name=compute_dist
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=3:00:00
#SBATCH --account=<account>
#SBATCH --error=logs/compute_dist_%j.err
#SBATCH --output=logs/compute_dist_%j.out

module purge

/usr/bin/Rscript data/hybrid_analysis/compute_distances.R
