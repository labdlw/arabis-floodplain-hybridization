#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=4-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=20gb
#SBATCH --account=<account>
#SBATCH --error=data/radseq_data/processed_data_ref_genome_feb2025/logs/remove_dup%j.err
#SBATCH --output=data/radseq_data/processed_data_ref_genome_feb2025/logs/remove_dup%j.out
#SBATCH --array=1-281  # Adjust to match number of BAM files

module purge
module load bio/SAMtools/1.18-GCC-12.3.0

# Define directories
bam_dir="data/radseq_data/processed_data_ref_genome_feb2025"
output_dir="${bam_dir}/deduplicated"

# Load sample name for this array job
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" data/radseq_data/rawdata/sample_list.txt)

# Define file paths
input_bam="${bam_dir}/${sample}.bam"
queryname_sorted_bam="${output_dir}/${sample}_queryname_sorted.bam"
fixmate_bam="${output_dir}/${sample}_fixmate.bam"
fixmate_sorted_bam="${output_dir}/${sample}_fixmate_sorted.bam"
dedup_bam="${output_dir}/${sample}_sorted_dedup.bam"
duplicates_report="${output_dir}/${sample}_duplicates_report.txt"

# Ensure output directory exists
mkdir -p ${output_dir}

# Step 1: Sort BAM by read name
echo "Sorting BAM file by read name..."
samtools sort -n -O bam -o $queryname_sorted_bam $input_bam

# Step 2: Fixmate
echo "Running fixmate on ${queryname_sorted_bam}..."
samtools fixmate -m -O bam $queryname_sorted_bam $fixmate_bam

# Remove queryname-sorted BAM file after fixmate
if [[ -f "$fixmate_bam" ]]; then
    rm -f "$queryname_sorted_bam"
    echo "Deleted intermediate file: $queryname_sorted_bam"
fi

# Step 3: Sort fixmate output by coordinates
echo "Sorting fixmate output..."
samtools sort -O bam -o $fixmate_sorted_bam $fixmate_bam

# Remove fixmate BAM file after sorting
if [[ -f "$fixmate_sorted_bam" ]]; then
    rm -f "$fixmate_bam"
    echo "Deleted intermediate file: $fixmate_bam"
fi

# Step 4: Mark duplicates and create final BAM
echo "Marking duplicates..."
samtools markdup -r -s $fixmate_sorted_bam $dedup_bam

# Remove sorted fixmate BAM file after deduplication
if [[ -f "$dedup_bam" ]]; then
    rm -f "$fixmate_sorted_bam"
    echo "Deleted intermediate file: $fixmate_sorted_bam"
fi

# Step 5: Generate duplicate statistics
echo "Generating duplicate statistics..."
samtools markdup -s $dedup_bam /dev/null | awk '{print $NF}' | sort | uniq -c > $duplicates_report

echo "Finished processing $sample"
