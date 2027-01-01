#!/bin/bash -l
#SBATCH --job-name=genotypegvcfs
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=80gb
#SBATCH --account=<account>
#SBATCH --array=1-8
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/gatk/logs/genotypegvcfs_211%A_%a.err
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/gatk/logs/genotypegvcfs_211%A_%a.out


# Ensure GATK is in PATH
module purge
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0


INTERVALS_LIST="data/WGS_data/processed_data_masked_genome/scripts/chr_intervals.txt"
# Read the chromosome name from the intervals list based on the array index
IFS=$'\n' CHROMOSOMES=($(cat $INTERVALS_LIST))
CHROMOSOME="${CHROMOSOMES[$SLURM_ARRAY_TASK_ID]}"



gatk    GenotypeGVCFs \
       -R data/ref_genomes/new_version_feb_2025/repeats_analysis_new_genome/repeat_masked_genome/An_pseudochrom_invert_Ch1-8.masked.fasta \
       -V gendb://data/WGS_data/processed_data_masked_genome/gatk/genomicsdbimport_with_new_samples_2024/chr_$SLURM_ARRAY_TASK_ID \
       -O data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/chr_${SLURM_ARRAY_TASK_ID}.vcf.gz





