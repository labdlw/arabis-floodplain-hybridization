#!/bin/bash -l
#SBATCH --job-name=gwas_ancestry
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=2:00:00
#SBATCH --account=<account>
#SBATCH --error=logs/gwas_ancestry_%j.err
#SBATCH --output=logs/gwas_ancestry_%j.out

# BCFtools only — VCFtools conversion is in 02_vcftools_012.sh (GCC version conflict)
module purge
module load bio/BCFtools/1.19-GCC-13.2.0

# ── Paths ─────────────────────────────────────────────────────────────────────
WGS_VCF="data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_all_wgs_samples/combinechrom_all_wgs_samples_flagged_variants_PASS.vcf.gz"

ANALYSIS_DIR="data/hybrid_analysis"
KEEP="$ANALYSIS_DIR/keep_samples_ancestry.txt"
OUT="$ANALYSIS_DIR/ancestry_012"

mkdir -p "$OUT"

# ── GWAS candidate windows (±500 kb around each significant hit) ──────────────
# chr4:1.2Mb  — survival across all time points (Feb23, Jun23, Aug23, Feb24)
# chr4:40.1Mb — bolting order / survival
# chr3:4.8Mb  — bolting order
# chr8:28.8Mb — bolting order
# chr2:26.4Mb — plant diameter
# chr8:5.0Mb  — plant diameter

declare -A WINDOWS
WINDOWS["chr4_survival_1Mb"]="4:700000-1800000"
WINDOWS["chr4_bolting_40Mb"]="4:39600000-40600000"
WINDOWS["chr3_bolting_4Mb"]="3:4300000-5300000"
WINDOWS["chr8_bolting_28Mb"]="8:28300000-29300000"
WINDOWS["chr2_diameter_26Mb"]="2:25900000-26900000"
WINDOWS["chr8_diameter_5Mb"]="8:4500000-5500000"

# ── Extract each window and convert to 012 format ─────────────────────────────
for NAME in "${!WINDOWS[@]}"; do
    REGION="${WINDOWS[$NAME]}"
    echo "Processing $NAME ($REGION)..."

    # Filter: keep samples, biallelic SNPs, PASS filter, MAF > 0.01, max 20% missing
    bcftools view \
        --samples-file "$KEEP" \
        --regions "$REGION" \
        --type snps \
        --min-alleles 2 --max-alleles 2 \
        --apply-filters PASS \
        "$WGS_VCF" \
        -Oz -o "$OUT/${NAME}_raw.vcf.gz"

    tabix -p vcf "$OUT/${NAME}_raw.vcf.gz"
    echo "Done: $NAME"
done

# ── Also extract 20 random 500kb background windows for null distribution ─────
# These are used to compare local GWAS-window ancestry to genome-wide background.
RANDOM_REGIONS=(
    "1:5000000-5500000"   "1:15000000-15500000"
    "2:3000000-3500000"   "2:12000000-12500000"
    "3:8000000-8500000"   "3:18000000-18500000"
    "4:10000000-10500000" "4:20000000-20500000"
    "5:5000000-5500000"   "5:12000000-12500000"
    "6:3000000-3500000"   "6:10000000-10500000"
    "7:4000000-4500000"   "7:11000000-11500000"
    "8:8000000-8500000"   "8:15000000-15500000"
    "1:22000000-22500000" "3:25000000-25500000"
    "5:20000000-20500000" "7:18000000-18500000"
)

for i in "${!RANDOM_REGIONS[@]}"; do
    REGION="${RANDOM_REGIONS[$i]}"
    NAME="background_$(printf '%02d' $((i+1)))"

    bcftools view \
        --samples-file "$KEEP" \
        --regions "$REGION" \
        --type snps \
        --min-alleles 2 --max-alleles 2 \
        --apply-filters PASS \
        "$WGS_VCF" \
        -Oz -o "$OUT/${NAME}_raw.vcf.gz"

    tabix -p vcf "$OUT/${NAME}_raw.vcf.gz"
done

echo "BCFtools extraction done. Now run: sbatch 02_vcftools_012.sh"
