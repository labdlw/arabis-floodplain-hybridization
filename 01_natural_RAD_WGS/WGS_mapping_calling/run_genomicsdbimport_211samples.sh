#!/bin/bash -l
#SBATCH --job-name=Genomicsdb
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --account=<account>
#SBATCH --array=0-7
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/gatk/logs/genomicsdbimport2024%A_%a.err
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/gatk/logs/genomicsdbimport2024%A_%a.out


# Ensure GATK is in PATH
module purge
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0

# Paths
WORKSPACE_DIR="data/WGS_data/processed_data_masked_genome/gatk/genomicsdbimport_with_new_samples_2024"
SAMPLE_MAP="data/WGS_data/processed_data_masked_genome/scripts/sample_map_gatk_211.txt"
INTERVALS_LIST="data/WGS_data/processed_data_masked_genome/scripts/chr_intervals.txt"

# Read the chromosome name from the intervals list based on the array index
IFS=$'\n' CHROMOSOMES=($(cat $INTERVALS_LIST))
CHROMOSOME="${CHROMOSOMES[$SLURM_ARRAY_TASK_ID]}"

# Define the output directory for each chromosome
WORKSPACE_DIR_CHR="${WORKSPACE_DIR}/chr_${CHROMOSOME}"

# Run GenomicsDBImport for the current chromosome
gatk GenomicsDBImport \
    --genomicsdb-workspace-path "$WORKSPACE_DIR_CHR" \
    --sample-name-map "$SAMPLE_MAP" \
    --reader-threads 8 \
    -L "$CHROMOSOME"

