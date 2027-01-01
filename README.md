# Hybridization and field selection in Rhine floodplain *Arabis*

Code for the manuscript on natural hybridization between *Arabis nemorensis* and *A. sagittata* in the Rhine floodplain and an F3 field experiment in a floodplain meadow: the sequencing-data pipelines and the analysis scripts.

## Layout

| Folder | Analysis |
| --- | --- |
| `01_natural_RAD_WGS/` | Read processing, mapping and SNP calling for RAD-seq and whole-genome data of natural plants; sNMF admixture, PCA and F<sub>ST</sub> |
| `02_pedigrees_hybrid_index/` | Ancestry-informative markers, hybrid index, interspecific heterozygosity, allele frequencies |
| `03_field_phenotypes/` | Field experiment: site map, survival, seedling size, bolting |
| `04_F3_genotyping/` | Low-coverage sequencing of F3 plants, diagnostic SNPs, imputation |
| `05_selection_scan/` | Chi-square scan of genotype distributions between survivors and non-survivors |
| `06_field_GWAS/` | Genome-wide association of field traits with GEMMA |
| `07_natural_vs_F3/` | Comparison of natural hybrids with F3 field survivors |
| `08_local_ancestry/` | Local ancestry of natural hybrids along each chromosome |
| `figures/` | Plots written by the scripts |
| `data/` | Placeholder for input data (all fastq files are in the ARC) |

Each folder has a README that describes its scripts.

## Sequencing pipelines

- **RAD-seq** (`01_natural_RAD_WGS/RAD_read_processing/`, `RAD_mapping_calling/`, `RAD_filtering_sNMF/`): clone filtering, adapter trimming and demultiplexing (Stacks, Cutadapt), BWA-MEM mapping, SNP calling with bcftools, filtering with VCFtools and LD pruning with PLINK.
- **Whole-genome sequencing** (`01_natural_RAD_WGS/WGS_mapping_calling/`): BWA-MEM mapping, duplicate marking, GATK HaplotypeCaller, joint genotyping and hard filtering.
- **F3 low-coverage sequencing** (`04_F3_genotyping/`): genotyping at diagnostic SNPs and imputation with NOISYmputer.

Cluster jobs (`*.sh`) use SLURM. Logs of the filtering steps are in the `logs/` folders.

## Software

R (data.table, dplyr, ggplot2, vcfR, adegenet, LEA, lme4, emmeans, qqman), Quarto, BWA-MEM, SAMtools, bcftools, VCFtools, PLINK, GATK, Stacks, NOISYmputer and GEMMA. Versions are given in the Methods of the manuscript.

Scripts are run from the repository root and read their inputs from `data/` (see `data/README.md`).

## Data

All fastq files, metadata, VCF files and phenotype tables are in an Annotated Research Context (ARC) on the NFDI-Plant DataHUB; the raw reads will also be deposited at the European Nucleotide Archive. Accession numbers and the DOI will be added here on publication.
