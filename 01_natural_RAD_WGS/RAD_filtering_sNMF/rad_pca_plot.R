# PCA of 270 RAD-seq plants (PLINK, 3,512 SNPs)
#
# PLINK command (from RAD_filtering_sNMF/logs/rad_pca.log):
#   plink --vcf RAD_admix_base_goodindv_pruned.fixed.vcf --allow-extra-chr --double-id \
#         --set-missing-var-ids @:# --make-bed --pca --out rad_pca
# The input VCF was already LD-pruned (RAD_filtering_sNMF/logs/RAD_admix_base_goodindv_pruned.log).

library(tidyverse)
library(patchwork)
library(scales)
# ── Paths ──
# All paths relative to this project root.
PROJECT   <- "data/Arabis_B4_analysis"
RAD_BASE  <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling"
RAD_FILT  <- file.path(RAD_BASE, "filtered_vcfs")
WGS_BASE  <- "data/WGS_data/processed_data_masked_genome/gatk"
REF       <- "data/ref_genomes/new_version_feb_2025/An_pseudochrom_invert_Ch1-8.fasta"
# ── Colour palettes (used throughout) ──
sp_cols   <- c("A. sagittata" = "skyblue", "A. nemorensis" = "tomato",
Sag = "skyblue", Nem = "tomato", Hybrid = "grey50")
year_cols <- c("2015" = "#E4A0F7", "2016" = "darkviolet",
"2023" = "#311432", "2024" = "darkblue")
site_cols <- c(B = "darkorange", D = "darkgreen")
# ── Publication theme ──
theme_pub <- function(base_size = 11) {
theme_classic(base_size = base_size) %+replace%
theme(
strip.background = element_blank(),
strip.text  = element_text(face = "bold"),
legend.position = "top",
plot.title  = element_text(face = "bold", hjust = 0),
axis.title  = element_text(size = base_size),
axis.text   = element_text(size = base_size - 1)
)
}

# ── Data ──
rad_pca_dir <- file.path(RAD_FILT, "filter_admixture_rad_only")

pca_rad <- read_table(file.path(rad_pca_dir, "rad_pca.eigenvec"),
                      col_names = FALSE, show_col_types = FALSE)
colnames(pca_rad) <- c("FID", "IID", paste0("PC", 1:(ncol(pca_rad) - 2)))

eig_rad <- scan(file.path(rad_pca_dir, "rad_pca.eigenval"))
pct_rad <- eig_rad / sum(eig_rad) * 100

# Attach year info from popmap
popmap <- read.table(file.path(rad_pca_dir, "popmap270.txt"),
                     header = FALSE, stringsAsFactors = FALSE,
                     col.names = c("Sample_ID", "year"))
pca_rad <- pca_rad %>%
  left_join(popmap, by = c("IID" = "Sample_ID")) %>%
  mutate(year = factor(year))

# ── Plot ──
p_rad_pca <- ggplot(pca_rad, aes(PC1, PC2, color = year)) +
# faint dashed axes at 0
geom_hline(yintercept = 0, linetype = "dashed",
color = "grey60", linewidth = 0.4) +
geom_vline(xintercept = 0, linetype = "dashed",
color = "grey60", linewidth = 0.4) +
# transparent points
geom_point(size = 2.5, alpha = 0.5) +
scale_color_manual(values = year_cols) +
# flip x-axis
scale_x_reverse() +
labs(x = sprintf("PC1 (%.1f%%)", pct_rad[1]),
y = sprintf("PC2 (%.1f%%)", pct_rad[2]),
color = "Year") +
theme_pub()
ggsave("figures/radseq_pca_270indv.png",
p_rad_pca, width = 12, height = 6, dpi = 300)
ggsave("figures/radseq_pca_270indv.svg",
p_rad_pca, width = 12, height = 6, dpi = 300)
