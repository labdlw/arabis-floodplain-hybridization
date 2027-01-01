#!/bin/bash -l
#SBATCH --job-name=haplotypecaller
#SBATCH --nodes=1
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --account=<account>
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/logs/haplotypecaller%j_%a.err
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/logs/haplotypecaller%j_%a.out
#SBATCH --array=1-84



# Ensure GATK is in PATH
module purge
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0

# Define paths
OUTPUT_DIR="data/WGS_data/processed_data_masked_genome/gatk/haplotypecaller"

# Read the BAM list into an array
mapfile -t FILES < data/WGS_data/processed_data_masked_genome/scripts/bamlist_masked_2024andF3.txt

# Get the line corresponding to the current array task
line="${FILES[$SLURM_ARRAY_TASK_ID]}"

# Extract sample name and BAM file path
sample_name=$(echo "$line" | cut -f1)
bam_file=$(echo "$line" | cut -f2)

# Check if variables are set
if [ -z "$sample_name" ] || [ -z "$bam_file" ]; then
    echo "Error: Missing sample name or BAM file for SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID"
    exit 1
fi

# Check if BAM file exists
if [ ! -f "$bam_file" ]; then
    echo "Error: BAM file does not exist: $bam_file"
    exit 1
fi

output_file="${OUTPUT_DIR}/${sample_name}.g.vcf.gz"

echo "Processing sample: $sample_name"
echo "Input BAM: $bam_file"
echo "Output GVCF: $output_file"

# Run GATK HaplotypeCaller
gatk --java-options "-Xmx22G" HaplotypeCaller \
    -R data/ref_genomes/new_version_feb_2025/repeats_analysis_new_genome/repeat_masked_genome/An_pseudochrom_invert_Ch1-8.masked.fasta \
    -I "$bam_file" \
    -O "$output_file" \
    -ERC GVCF \
    --native-pair-hmm-threads 8

echo "Processing completed for sample: $sample_name"
