#!/bin/bash -l
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=22gb
#SBATCH --account=<account>
#SBATCH --job-name=gatkfilter
#SBATCH --output=scratch/WGS_data/processed_data_masked_genome/logs/gatkfilter_%j.out
#SBATCH --error=scratch/WGS_data/processed_data_masked_genome/logs/gatkfilter_%j.err

module purge 
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0

gatk SelectVariants \
 -V data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/processed_combined_masked/combined_masked_211_flagged_variants.vcf.gz \
 --exclude-filtered \
 --remove-unused-alternates \
 --restrict-alleles-to BIALLELIC \
 -O data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/processed_combined_masked/combined_masked_211_flagged_variants_PASS.vcf.gz

