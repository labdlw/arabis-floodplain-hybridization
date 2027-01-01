#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --account=<account>
#SBATCH --error=scratch/logs/mergebcftools_%j.err
#SBATCH --output=scratch/logs/mergebcftools_%J.out

module purge
module load bio/BCFtools/1.19-GCC-13.2.0

bcftools merge -m all --threads 8 \
  data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/step1.vcf.gz \
  data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/allele_freq/minQ30_miss50_10meanDP60_5DP200_alleles2_mac3_2024samples.recode.vcf.gz \
  -Oz -o merged_RAD_WGS.vcf.gz

tabix -p vcf merged_RAD_WGS.vcf.gz  
