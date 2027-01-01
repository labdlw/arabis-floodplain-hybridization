#!/bin/bash -l
#SBATCH --job-name=mark_duplicates
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=96gb
#SBATCH --account=<account>
#SBATCH --error=data/WGS_data/processed_data_masked_genome/logs/%j_%a.err
#SBATCH --output=data/WGS_data/processed_data_masked_genome/logs/%j_%a.out
#SBATCH --array=1-127   # Set this to match the number of samples

module purge
export PATH=software/gatk-4.6.1.0:$PATH
module load lang/Java/17.0.6
module load bio/picard/3.0.0-Java-17
module load bio/SAMtools/1.16.1-GCC-11.3.0

# Define paths
INPUT_DIR="data/WGS_data/processed_data_masked_genome/raw_bams"
OUTPUT_DIR="data/WGS_data/processed_data_masked_genome/sorted_marked_rg_bams"

# List all BAM files in INPUT_DIR. We'll store them in an array.
FILES=($(ls -1 ${INPUT_DIR}/*.bam))

# Pick the BAM file corresponding to this SLURM array task.
# Array indices in SLURM start at 1, but Bash arrays start at 0.
BAM_FILE="${FILES[$((SLURM_ARRAY_TASK_ID - 1))]}"

# Extract just the filename (without path)
BAM_BASENAME=$(basename "${BAM_FILE}")
# Remove .bam to build output name
PREFIX="${BAM_BASENAME%.bam}"

echo "SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID}"
echo "Processing BAM file: ${BAM_FILE}"

java -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
    I="${BAM_FILE}" \
    O="${OUTPUT_DIR}/${PREFIX}_sorted_marked.bam" \
    M="${OUTPUT_DIR}/${PREFIX}_metrics.txt"

