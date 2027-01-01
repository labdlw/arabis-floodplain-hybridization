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

gatk VariantFiltration \
  -R data/ref_genomes/new_version_feb_2025/repeats_analysis_new_genome/repeat_masked_genome/An_pseudochrom_invert_Ch1-8.masked.fasta \
  -V data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/combined_gatk_211samples.vcf.gz \
  --filter-expression "QD  < 5.0"    --filter-name "QDLow" \
  --filter-expression "QUAL < 1000.0" --filter-name "QualLow" \
  --filter-expression "MQ  < 50.0"   --filter-name "MQLow" \
  --filter-expression "ReadPosRankSum < -6.0" --filter-name "ReadPosLow" \
  --filter-expression "ReadPosRankSum >  6.0" --filter-name "ReadPosHigh" \
  --filter-expression "MQRankSum       < -10.5"  --filter-name "MQRankSumLow" \
  --filter-expression "MQRankSum       >  10.5"  --filter-name "MQRankSumHigh" \
  --filter-expression "BaseQRankSum    < -2.0"   --filter-name "BaseQLow" \
  --filter-expression "BaseQRankSum    >  2.0"   --filter-name "BaseQHigh" \
  --filter-expression "FS   > 60.0"  --filter-name "StrandBiasFS" \
  --filter-expression "SOR  > 4.0"   --filter-name "StrandBiasSOR" \
  --filter-expression "DP   < 20"    --filter-name "LowDepth" \
  -O data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/processed_combined_masked/combined_masked_211_flagged_variants.vcf.gz
