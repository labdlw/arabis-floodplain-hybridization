#!/bin/bash -l
#SBATCH --job-name=vcftools_012
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=1:00:00
#SBATCH --account=<account>
#SBATCH --error=logs/vcftools_012_%j.err
#SBATCH --output=logs/vcftools_012_%j.out

# VCFtools only — no BCFtools (GCC version conflict)
module purge
module load bio/VCFtools/0.1.16-GCC-12.2.0

OUT="data/hybrid_analysis/ancestry_012"

for VCF in "$OUT"/*_raw.vcf.gz; do
    PREFIX="${VCF/_raw.vcf.gz/}"
    NAME=$(basename "$PREFIX")

    # Skip if already done
    if [ -f "${PREFIX}.012" ]; then
        echo "Skipping $NAME (already exists)"
        continue
    fi

    echo "Converting $NAME ..."
    vcftools \
        --gzvcf "$VCF" \
        --012 \
        --max-missing 0.8 \
        --out "$PREFIX"

    echo "Done: $NAME — $(wc -l < "${PREFIX}.012.pos") positions"
done

echo "All conversions complete."
