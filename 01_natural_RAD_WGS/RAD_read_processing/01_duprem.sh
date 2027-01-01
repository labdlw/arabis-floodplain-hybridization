#!/bin/bash -l
#SBATCH --nodes=1 # request one node
#SBATCH --time=24:00:00
#SBATCH --partition=smp-rh7
#SBATCH --ntasks-per-node=8
#SBATCH --mem=42gb
#SBATCH --account=<account>
#SBATCH --output=duprem_0707_job%j.out
#SBATCH --error=duprem_0707_job%j.err
#SBATCH -D data/raw_reads   # working directory


# under this line, we can load any modules if necessary

module load gnu/5.1.0
module load stacks/2.59


python data/raw_reads/stacks_raw_process_01_duprem.py   data/raw_reads


