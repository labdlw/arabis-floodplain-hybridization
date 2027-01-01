# Local ancestry

- `qtl_overlay.R`: builds the ancestry-informative markers for local ancestry (allele-frequency difference ≥ 0.6 between the two Elbe *A. nemorensis* plants and ten reference plants; 534,978 AIMs) from the PASS biallelic SNPs of the whole-genome VCF.
- `01_extract_gwas_windows.sh`, `02_vcftools_012.sh`: extract sites and write allele dosages from the whole-genome VCF (cluster jobs).
- `overlay_by_chromosome.R`: local *A. sagittata* ancestry of the 26 natural hybrids in 50-kb windows, with greenhouse QTLs and field GWAS loci.
