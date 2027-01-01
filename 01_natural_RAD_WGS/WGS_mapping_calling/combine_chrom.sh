#!/bin/bash -l
#SBATCH --job-name=combinechrom
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --account=<account>
#SBATCH --error=scratch/combinechrom_all_wgs_samples%A_%a.err
#SBATCH --output=scratch/combinechrom_all_wgs_samples%A_%a.out


# Ensure GATK is in PATH
module purge
export PATH=software/gatk-4.6.1.0:$PATH

module load lang/Python/3.9.6-GCCcore-11.2.0
module load lang/Java/17.0.6
module load lang/Miniconda3/23.9.0-0


gatk GatherVcfs \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_1.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_2.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_3.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_4.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_5.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_6.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_7.vcf.gz \
    -I data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/chr_8.vcf.gz \
    -O data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/combinechrom_all_wgs_samples.vcf.gz

Index the combined VCF
gatk IndexFeatureFile -I combinechrom_all_wgs_samples.vcf.gz
