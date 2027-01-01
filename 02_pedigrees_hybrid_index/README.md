# Hybrid pedigrees and allele frequencies

- `merge_rad_wgs_vcfs.sh`: merges the RAD-seq and 2024 whole-genome VCFs and keeps the sites shared by both (logs: `logs/merged_qc.log`, `logs/isec4_README.txt`).
- `Hyde_allelefreq.R`: ancestry-informative markers (allele-frequency difference ≥ 0.9 between 23 *A. sagittata* and 21 *A. nemorensis* reference plants, ≤ 20% missing data in each group; line 179), hybrid index, interspecific heterozygosity, bootstrap confidence intervals and the triangle plots.
- `allele_freq.R`: frequency of the ALT allele per sampling year at the 37,916 sites shared by the four years, smoothed with a 201-SNP rolling mean. The per-year frequencies come from `vcftools --freq`.
