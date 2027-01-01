# sNMF admixture bar plot (330 plants, K = 2)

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
# Read the combined Q-matrix (RAD 2015-2023 + WGS 2024)
df <- read_tsv(file.path(RAD_FILT, "qmat_330_species_years_threshold95.txt"),
show_col_types = FALSE) %>%
mutate(year = factor(year, levels = c("2015","2016","2023","2024")))
# Order individuals within each year by sagittata ancestry (q1)
Q_byyr <- df %>%
group_by(year) %>%
arrange(desc(q1), .by_group = TRUE) %>%
mutate(Index = row_number()) %>%
ungroup()
# Dashed-line positions marking pure/hybrid boundaries
cuts <- Q_byyr %>%
group_by(year) %>%
summarise(
left  = ifelse(any(q1 >= 0.95), max(Index[q1 >= 0.95]), NA_real_),
right = ifelse(any(q1 <= 0.05), min(Index[q1 <= 0.05]), NA_real_),
.groups = "drop"
)
# Long format for stacked bars
Q_long <- Q_byyr %>%
pivot_longer(c(q1, q2), names_to = "Cluster", values_to = "Ancestry") %>%
mutate(Cluster = recode(Cluster,
q1 = "A. sagittata", q2 = "A. nemorensis"))

# ── Plot ──
p_admix <- ggplot(Q_long, aes(Index, Ancestry, fill = Cluster)) +
geom_col(width = 1) +
facet_wrap(~ year, ncol = 1, scales = "free_x") +
geom_vline(data = cuts, aes(xintercept = left + 0.5),
linetype = "dashed", colour = "black", inherit.aes = FALSE) +
geom_vline(data = cuts, aes(xintercept = right - 0.5),
linetype = "dashed", colour = "black", inherit.aes = FALSE) +
scale_fill_manual(values = c("A. nemorensis" = "tomato",
"A. sagittata"  = "skyblue")) +
labs(x = NULL, y = "Ancestry proportion", fill = "Species") +
theme_pub() +
theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
panel.grid = element_blank())
ggsave("figures/admixture_barplot_330indv_4years.png", p_admix,
width = 9, height = 7, dpi = 300)
ggsave("figures/admixture_barplot_330indv_4years.svg", p_admix,
width = 9, height = 7, dpi = 300)
