#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=22gb
#SBATCH --account=<account>


# Define input and output directories
bam_dir="data/radseq_data/processed_data_ref_genome_feb2025/bam_files/deduplicated"
output_dir="data/radseq_data/processed_data_ref_genome_feb2025/bam_files/deduplicated/deduplicated_with_RG"

# Create output directory if it doesn’t exist
mkdir -p ${output_dir}

# Loop through all BAM files in the directory
for bam in ${bam_dir}/*.bam; do
    sample=$(basename "$bam" _sorted_dedup.bam)  # Extract sample name (Y67_R)
    output_bam="${output_dir}/${sample}_sorted_dedup_RG.bam"  # New BAM file with RG

    # Add Read Group (RG) to BAM file
    samtools addreplacerg -r "@RG\tID:${sample}\tSM:${sample}\tLB:lib1\tPL:ILLUMINA" -o "${output_bam}" "${bam}"

    echo "Added RG to ${bam} → ${output_bam}"
done

echo "All BAM files now have RG headers!"
