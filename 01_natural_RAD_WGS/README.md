# Natural plants: RAD-seq and whole-genome data

## RAD-seq (281 plants from 2015, 2016 and 2023)

- `RAD_read_processing/`: clone filtering, adapter trimming and demultiplexing with Stacks `process_radtags` (cluster jobs and their Python drivers).
- `RAD_mapping_calling/`: BWA-MEM mapping of the 2023 and the published 2015–2016 reads, duplicate removal, read groups, and SNP calling with `bcftools mpileup | bcftools call -m`. Logs: `raw_vcf.log`, `bcftools_call.err`.
- `RAD_filtering_sNMF/`:
  - `admixture_rad_only.R`: VCFtools filtering (270 plants, 56,749 SNPs), PLINK LD pruning (3,512 SNPs), sNMF (K = 2, α = 10, 200 repetitions) and the admixture histogram per year.
  - `admixture_barplot.R`: admixture bar plot of all sampling years.
  - `rad_pca_plot.R`: PCA plot (PLINK `--pca` on the pruned 3,512 SNPs).
  - `admixture_hybrid_prop_95vs98.R`: composition by year at sites B and D with Fisher's exact test, Monte-Carlo p-values, B = 100,000.
  - `logs/`: VCFtools and PLINK logs of every filtering step.

## Whole-genome data

- `WGS_mapping_calling/`: BWA-MEM mapping to the hard-masked reference, Picard MarkDuplicates, GATK HaplotypeCaller, GenomicsDBImport, GenotypeGVCFs, chromosome merging and hard filtering. The `gatk_filtering*` scripts are given for the three call sets: `_214` (all whole genomes; used for local ancestry), `_2024` (152 plants; used for the 2024 sNMF) and `_2024_noBR7` (151 plants; used for F<sub>ST</sub>). Logs in `logs/`.
- `WGS_sNMF_2024/run_pca_and_snmf_admixture.R`: sNMF of 152 whole-genome plants (14,817 LD-pruned SNPs, K = 2); gives the ancestry of the 60 plants sampled in 2024.
- `FST/`: per-SNP F<sub>ST</sub> between *A. nemorensis* (28) and *A. sagittata* (55) with Stacks `populations` v1.44 `--fstats` (command in `logs/`). The histogram of the corrected F<sub>ST</sub> column per chromosome is plotted from this output.
