#!/bin/bash -l
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=22gb
#SBATCH --account=<account>
#SBATCH --job-name=gatkfilter
#SBATCH --output=scratch/gatk_filter_PASS%A_%a.out
#SBATCH --error=scratch/gatk_filter_PASS%A_%a.err

module purge 
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0

gatk SelectVariants \
 -V data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/combinechrom_all_wgs_samples_flagged_variants.vcf.gz \
 --exclude-filtered \
 --restrict-alleles-to BIALLELIC \
 -O data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/combinechrom_all_wgs_samples_flagged_variants_PASS.vcf.gz

