#!/bin/bash -l
#SBATCH --job-name=masked_markedmap2024
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=64gb
#SBATCH --account=<account>
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/logs/maskedmarked2024%j_%a.err
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/logs/maskedmarked2024%j_%a.out
#SBATCH --array=1-60

module purge
export PATH=software/gatk-4.6.1.0:$PATH
module load lang/Java/17.0.6
module load bio/picard/3.0.0-Java-17
module load bio/SAMtools/1.16.1-GCC-11.3.0

INPUT_DIR="data/WGS_data/processed_data_masked_genome/raw_bams"
OUTPUT_DIR="data/WGS_data/processed_data_masked_genome/sorted_marked_rg_bams"
SAMPLE_LIST="data/WGS_data/processed_data_masked_genome/sample_list_2024.txt"

# Read only the 60 samples from the list
mapfile -t SAMPLES < "${SAMPLE_LIST}"
SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

BAM_FILE="${INPUT_DIR}/${SAMPLE}.bam"
PREFIX="${SAMPLE}"

echo "SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID}"
echo "Processing BAM file: ${BAM_FILE}"

java -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
    I="${BAM_FILE}" \
    O="${OUTPUT_DIR}/${PREFIX}_sorted_marked.bam" \
    M="${OUTPUT_DIR}/${PREFIX}_metrics.txt" \
    CREATE_INDEX=true \
    VALIDATION_STRINGENCY=SILENT \
    REMOVE_DUPLICATES=false \
    ASSUME_SORT_ORDER=coordinate \
    TMP_DIR="/scratch/${USER}/tmp"

echo "✅ Finished MarkDuplicates for ${SAMPLE}"
