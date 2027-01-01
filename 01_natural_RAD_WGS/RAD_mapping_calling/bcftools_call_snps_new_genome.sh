#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --account=<account>
#SBATCH --error=data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/logs/bcftools_%j.err
#SBATCH --output=data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/logs/bcftools_%J.out

module unload compiler/GCC
module load bio/BCFtools/1.19-GCC-13.2.0

# Run bcftools mpileup on the entire genome (all chromosomes)
bcftools mpileup \
  -a AD,DP,SP \
  -q 20 \
  -Q 30 \
  -Ou \
  -f data/ref_genomes/new_version_feb_2025/An_pseudochrom_invert_Ch1-8.fasta \
  data/radseq_data/processed_data_ref_genome_feb2025/bam_files/deduplicated/deduplicated_with_RG/*.bam \
| bcftools call \
  -m -v \
  -a GQ,GP \
  -Oz \
  -o data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/all_chr_calls.vcf.gz
