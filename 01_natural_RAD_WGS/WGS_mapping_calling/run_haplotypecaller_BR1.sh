#!/bin/bash -l
#SBATCH --job-name=haplotypecaller
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24gb
#SBATCH --account=<account>
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/gatk/logs/haplotypecallerBR1%A_%a.err
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/gatk/logs/haplotypecallerBR1%A_%a.out


# Ensure GATK is in PATH
module purge
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0




# Run GATK HaplotypeCaller
gatk --java-options "-Xmx22G" HaplotypeCaller \
  -R data/ref_genomes/new_version_feb_2025/repeats_analysis_new_genome/repeat_masked_genome/An_pseudochrom_invert_Ch1-8.masked.fasta \
  -I data/WGS_data/processed_data_masked_genome/sorted_marked_rg_bams/BR1_sorted_marked.bam \
  -O data/WGS_data/processed_data_masked_genome/gatk/haplotypecaller/BR1.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads 8


echo "Processing completed for sample: $sample_name"
