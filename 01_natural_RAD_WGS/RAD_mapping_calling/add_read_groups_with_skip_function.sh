#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --account=<account>

module purge
module load  bio/SAMtools/1.18-GCC-12.3.0 

bam_dir="data/radseq_data/processed_data_ref_genome_feb2025/bam_files/deduplicated"
output_dir="data/radseq_data/processed_data_ref_genome_feb2025/bam_files/deduplicated/deduplicated_with_RG"

mkdir -p "${output_dir}"

for bam in "${bam_dir}"/*.bam; do
  sample=$(basename "$bam" _sorted_dedup.bam)
  output_bam="${output_dir}/${sample}_sorted_dedup_RG.bam"

  # Skip if already exists
  if [ -e "${output_bam}" ]; then
    echo "Skipping ${sample}, output already exists."
    continue
  fi

  samtools addreplacerg \
    -r "@RG\tID:${sample}\tSM:${sample}\tLB:lib1\tPL:ILLUMINA" \
    -o "${output_bam}" \
    "${bam}"

  echo "Processed ${sample} → ${output_bam}"
done

echo "All remaining samples with RG tags added!"
