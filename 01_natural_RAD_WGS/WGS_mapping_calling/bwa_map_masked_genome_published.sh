#!/bin/bash -l
#SBATCH --job-name=masked_mapping
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=64gb
#SBATCH --account=<account>
#SBATCH --error=data/WGS_data/processed_data_masked_genome/logs/%j_%a.err
#SBATCH --output=data/WGS_data/processed_data_masked_genome/logs/%j_%a.out
#SBATCH --array=1-37   # Set this to match the number of samples

# Load required modules
module purge
module load compiler/GCCcore/12.3.0
module load compiler/intel-compilers/2023.1.0
module load bio/bwa-mem2/2.2.1-intel-compilers-2023.1.0
module load bio/SAMtools/1.18-GCC-12.3.0

# Define paths
READS_DIR="data/WGS_data/raw_data/published_wgs"
REFERENCE="data/ref_genomes/new_version_feb_2025/repeats_analysis_new_genome/repeat_masked_genome/An_pseudochrom_invert_Ch1-8.masked.fasta"
SAMPLE_LIST="data/WGS_data/processed_data_masked_genome/sample_names_published_2015_2016.txt"
OUTPUT_DIR="data/WGS_data/processed_data_masked_genome/raw_bams"

# Create necessary directories
mkdir -p "${OUTPUT_DIR}/logs"

# Load sample names into an array
SAMPLES=()
while IFS= read -r line; do
  SAMPLES+=("$line")
done < "${SAMPLE_LIST}"

# Get current sample name based on SLURM_ARRAY_TASK_ID
SAMPLE_INDEX=$((SLURM_ARRAY_TASK_ID - 1))

# Check for valid index
if [[ $SAMPLE_INDEX -lt 0 || $SAMPLE_INDEX -ge ${#SAMPLES[@]} ]]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID ($SLURM_ARRAY_TASK_ID) is out of range! Exiting..."
  exit 1
fi

# Assign sample
SAMPLE="${SAMPLES[$SAMPLE_INDEX]}"

# Define FASTQ file paths
R1="${READS_DIR}/${SAMPLE}.1.fq.gz"
R2="${READS_DIR}/${SAMPLE}.2.fq.gz"

# Verify FASTQ files exist
if [[ ! -f "${R1}" || ! -f "${R2}" ]]; then
  echo "ERROR: FASTQ files not found for sample ${SAMPLE}! Exiting..."
  exit 1
fi

echo "======================================================"
echo "Processing sample: ${SAMPLE}"
echo "FASTQ R1: ${R1}"
echo "FASTQ R2: ${R2}"
echo "Reference: ${REFERENCE}"
echo "Output directory: ${OUTPUT_DIR}"
echo "CPUs per task: ${SLURM_CPUS_PER_TASK}"
echo "======================================================"

# Run BWA-MEM2 and SAMtools
bwa-mem2 mem \
  -t "${SLURM_CPUS_PER_TASK}" \
  -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
  "${REFERENCE}" \
  "${R1}" "${R2}" \
| samtools view -bS - \
| samtools sort -o "${OUTPUT_DIR}/${SAMPLE}.bam"

# Index BAM file
samtools index "${OUTPUT_DIR}/${SAMPLE}.bam"

echo "==> Finished processing sample: ${SAMPLE}"
