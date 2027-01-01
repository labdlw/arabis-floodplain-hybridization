#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=30:00:00   
#SBATCH --partition=smp-rh7
#SBATCH --cpus-per-task=4 
#SBATCH --mem=42gb
# everything below this line is optional, but are nice to have quality of life things
#SBATCH --account=<account> 
#SBATCH --output=trimmed_0707_job%j.out
#SBATCH --error=trimmed_0707_job%j.err
#SBATCH -D data/raw_reads   # working directory





module load gnu/5.1.0
module load stacks/2.59
module load miniconda/py38_4.12.0

conda activate  ~/.conda/envs/cutadapt


python data/raw_reads/stacks_raw_process_02_trimmed.py   data/raw_reads




