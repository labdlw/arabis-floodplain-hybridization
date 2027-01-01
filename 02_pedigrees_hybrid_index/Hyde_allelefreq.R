# install.packages(c("readr","dplyr","ggplot2","scales"))
library(readr); library(dplyr); library(ggplot2); library(scales)
getwd()
setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hyde_data")  


# 1) Read individual HyDe results
ind <- read_tsv("hyde_sag-ind.txt", show_col_types = FALSE)

# 2) Benjamini–Hochberg FDR
ind <- ind %>%
  mutate(q_BH = p.adjust(Pvalue, method = "BH"))

# 3) Decide orientation: does Gamma track Sag or Nem?
#    If you have your ADMIXTURE matrix handy, set admix_path and we’ll auto-verify;
#    otherwise we’ll assume Sag_fraction = 1 - Gamma (what we observed for you).
admix_path <- "qmat_330_species_years_threshold98.txt"
sag_fraction <- if (file.exists(admix_path)) {
  Q <- read_tsv(admix_path, show_col_types = FALSE) %>% select(Sample_ID, q1, q2)
  M <- ind %>% rename(Sample_ID = Hybrid) %>% left_join(Q, by="Sample_ID")
  r1 <- suppressWarnings(cor(M$Gamma, M$q1, use="complete.obs"))
  r2 <- suppressWarnings(cor(1 - M$Gamma, M$q1, use="complete.obs"))
  message(sprintf("corr(Gamma, q1[Sag])=%.3f; corr(1-Gamma, q1)=%.3f", r1, r2))
  if (!is.na(r2) && (is.na(r1) || r2 > r1)) 1 - ind$Gamma else ind$Gamma
} else {
  1 - ind$Gamma
}

ind <- ind %>%
  mutate(Sag_fraction = sag_fraction,
         Nem_fraction = 1 - Sag_fraction)

# 4) Minimal, objective hybrid call:
#    Hybrid if (q_BH <= 0.05) AND (0 < Gamma < 1)
ind <- ind %>%
  mutate(hybrid_minimal = (q_BH <= 0.05) & (Gamma > 0) & (Gamma < 1))

# 5) Optional descriptive classes (only for significant rows)
classify <- function(g, q) {
  if (q > 0.05 || is.na(g) || g<=0 || g>=1) return("no-hybrid-signal/uncertain")
  if (g >= 0.75) return("Sag-backcross-like")
  if (g <= 0.25) return("Nem-backcross-like")
  if (g >= 0.40 && g <= 0.60) return("F1-ish")
  "admixed"
}
ind <- ind %>% mutate(class = mapply(classify, Sag_fraction, q_BH))

# 6) Save tidy table for your supplement
ind_tidy <- ind %>%
  transmute(Sample_ID = Hybrid, P1, P2,
            Gamma, Sag_fraction, Nem_fraction,
            Zscore, Pvalue, q_BH,
            D = (ABBA - ABAB) / (ABBA + ABAB),
            call_minimal = hybrid_minimal, class)

write_tsv(ind_tidy, "hyde_individual_calls.tsv")
table(ind_tidy$class)

####### plotting
# Histogram of Sag_fraction for significant hybrids
sig <- ind_tidy %>% filter(q_BH <= 0.05, Sag_fraction > 0, Sag_fraction < 1)
ggplot(sig, aes(Sag_fraction)) +
  geom_histogram(bins = 30) +
  labs(title="HyDe Sag_fraction (significant individuals)", x="Sag_fraction (1 - Gamma)", y="Count") +
  theme_classic()
ggsave("hyde_sig_sag_fraction_hist.png", width=6, height=4, dpi=150)

# “ADMIXTURE-style” stacked bars (Sag vs Nem), sorted by Sag_fraction
bars <- sig %>%
  arrange(desc(Sag_fraction)) %>%
  mutate(idx = row_number()) %>%
  select(idx, Sag_fraction, Nem_fraction)

bars_long <- tidyr::pivot_longer(bars, -idx, names_to="ancestry", values_to="prop")
ggplot(bars_long, aes(idx, prop, fill=ancestry)) +
  geom_col(width=1) +
  scale_y_continuous(labels=percent) +
  scale_fill_manual(values=c("tomato", "skyblue")) +
  labs(title="HyDe-based ancestry per individual (significant only)",
       x="Individuals (sorted by Sag_fraction)", y="Proportion") +
  theme_classic() + theme(legend.position="top")
ggsave("hyde_sig_admixture_style_bars.png", width=10, height=4, dpi=150)

boot <- read_tsv("hyde_sag-boot.txt", show_col_types = FALSE)

ci <- quantile(boot$Gamma, c(0.025, 0.975), na.rm=TRUE)
mean_g <- mean(boot$Gamma, na.rm=TRUE); med_g <- median(boot$Gamma, na.rm=TRUE)

writeLines(sprintf(
  "Bootstrap reps: %d\nGamma mean=%.4f median=%.4f 95%% CI=[%.4f, %.4f]\nZscore mean=%.2f",
  nrow(boot), mean_g, med_g, ci[1], ci[2], mean(boot$Zscore, na.rm=TRUE)
), "hyde_bootstrap_summary.txt")

ggplot(boot, aes(Gamma)) +
  geom_histogram(bins=30) +
  labs(title="Bootstrap distribution of Gamma", x="Gamma (as defined by triple)", y="Count") +
  theme_classic()
ggsave("hyde_boot_gamma_hist.png", width=6, height=4, dpi=150)

head(qmat_330_species_years)

Q <- read_tsv("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/allele_freq_330_per_year/qmat_330_species_years_threshold98.txt", show_col_types = FALSE) %>%
  select(Sample_ID, q1, q2, species_assignment, year)

M <- ind_tidy %>% left_join(Q, by="Sample_ID")

# Correlations (expect Sag_fraction ~ q1 if labels match)
r1 <- cor(M$Sag_fraction, M$q1, use="complete.obs")
r2 <- cor(M$Sag_fraction, M$q2, use="complete.obs")
writeLines(sprintf("corr(Sag_fraction, q1[Sag])=%.3f; corr(Sag_fraction, q2[Nem])=%.3f", r1, r2))

ggplot(M, aes(q1, Sag_fraction)) +
  geom_point(alpha=0.6, size=1.5) +
  geom_abline(lty=2) +
  labs(title="HyDe vs ADMIXTURE", x="ADMIXTURE q1 (Sag)", y="HyDe Sag_fraction (1 - Gamma)") +
  theme_classic()
ggsave("hyde_vs_admix_scatter.png", width=5, height=4, dpi=150)

######################################################################################################
################################ hybrid index ########################################################
######################################################################################################


# ---- packages ----
# install.packages(c("vcfR","dplyr","tidyr","ggplot2","readr","purrr"))
library(vcfR); library(dplyr); library(tidyr); library(ggplot2); library(readr); library(purrr)
getwd()
# ---- paths (edit) ----
vcf_path <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/rad_plus_outgroup.vcf.gz"         # the RAD+outgroup VCF you merged earlier
map_path <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hyde_data/map.txt"                          # your current map with Sag/Nem/Hyb/Out
out_prefix <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_rad"

# ---- read metadata ----
map <- read_tsv(map_path, col_names = c("Sample_ID","Group"), show_col_types = FALSE) %>%
  filter(Group %in% c("Sag","Nem","Hyb"))

sag_ids <- map %>% filter(Group=="Sag") %>% pull(Sample_ID)
nem_ids <- map %>% filter(Group=="Nem") %>% pull(Sample_ID)
hyb_ids <- map %>% filter(Group=="Hyb") %>% pull(Sample_ID)
stopifnot(length(sag_ids)>0, length(nem_ids)>0, length(hyb_ids)>0)

# ---- read VCF ----
vcf <- read.vcfR(vcf_path, verbose = FALSE)
gt  <- extract.gt(vcf, element = "GT")  # matrix of genotype strings "0/0","0/1","1/1", etc.
samples <- colnames(gt)

# keep only samples present in map
keep <- samples %in% c(sag_ids, nem_ids, hyb_ids)
gt <- gt[, keep, drop=FALSE]
samples <- colnames(gt)

# helper: convert GT -> ALT dosage (0/1/2, NA for missing/./.)
gt_dosage <- function(x){
  x <- gsub("\\|","/", x)
  y <- rep(NA_integer_, length(x))
  y[ x %in% c("0/0","0/0:","0/0:.:.") ] <- 0L
  y[ grepl("^0/1|^1/0", x) ] <- 1L
  y[ grepl("^1/1", x) ] <- 2L
  y
}
dos <- apply(gt, 2, gt_dosage)    # rows = loci, cols = samples
rm(gt)

# ---- split sets ----
idx_sag <- match(sag_ids, samples); idx_sag <- idx_sag[!is.na(idx_sag)]
idx_nem <- match(nem_ids, samples); idx_nem <- idx_nem[!is.na(idx_nem)]
idx_hyb <- match(hyb_ids, samples); idx_hyb <- idx_hyb[!is.na(idx_hyb)]

# ---- parental allele freqs (ALT) ----
alt_p_sag <- rowMeans(dos[, idx_sag, drop=FALSE]/2, na.rm=TRUE)
alt_p_nem <- rowMeans(dos[, idx_nem, drop=FALSE]/2, na.rm=TRUE)
delta_p   <- abs(alt_p_sag - alt_p_nem)

# ---- choose AIMs ----
# keep SNPs with strong divergence and low missingness in parents
miss_sag <- rowMeans(is.na(dos[, idx_sag, drop=FALSE]))
miss_nem <- rowMeans(is.na(dos[, idx_nem, drop=FALSE]))

aims <- which(delta_p >= 0.9 & miss_sag <= 0.2 & miss_nem <= 0.2)  # tweak thresholds if needed
length(aims)

dos_aim <- dos[aims, , drop=FALSE]
pS <- alt_p_sag[aims]; pN <- alt_p_nem[aims]; dlt <- delta_p[aims]

# ---- orient to “Sag allele” ----
# if Sag has lower ALT freq than Nem at a locus, flip dosage so “Sag allele dosage” is consistent
flip <- (pS - pN) < 0
dos_sag <- dos_aim
dos_sag[flip, ] <- 2L - dos_aim[flip, ]

# ---- per-individual HI (weighted by δ) ----
w <- dlt
w_sum <- sum(w, na.rm=TRUE)

# function to compute HI and H_I for one individual
calc_hi <- function(vec){
  v <- as.numeric(vec)
  w_eff <- w[!is.na(v)]
  v     <- v[!is.na(v)]
  hi    <- sum(w_eff * v) / (2 * sum(w_eff))
  H_I   <- sum(w_eff * (v == 1)) / sum(w_eff)
  c(HI=hi, H_I=H_I, n_loci=length(v), w_total=sum(w_eff))
}

mat <- apply(dos_sag[, idx_hyb, drop=FALSE], 2, calc_hi)
hi_tbl <- tibble(
  Sample_ID = samples[idx_hyb],
  HI = mat["HI",], H_I = mat["H_I",],
  n_loci = mat["n_loci",], w_total = mat["w_total",]
)

# ---- bootstrap CI per individual (resample AIMs) ----
set.seed(1)
B <- 200
boot_idx <- replicate(B, sample.int(nrow(dos_sag), replace=TRUE), simplify=FALSE)

boot_one <- function(j){
  v <- as.numeric(dos_sag[, j])
  f <- function(ix){
    vv <- v[ix]; ww <- w[ix]
    ok <- !is.na(vv)
    if(sum(ok)<50) return(NA_real_)
    sum(ww[ok]*vv[ok])/(2*sum(ww[ok]))
  }
  sapply(boot_idx, f)
}

boot_mat <- map_dfc(idx_hyb, boot_one)
colnames(boot_mat) <- samples[idx_hyb]

# ensure a plain numeric matrix (apply likes matrices)
bm <- as.matrix(boot_mat)

safe_q <- function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  unname(quantile(x, p, na.rm = TRUE))
}

hi_ci <- tibble::tibble(
  Sample_ID = samples[idx_hyb],
  HI_lo = apply(bm, 2, function(x) safe_q(x, 0.025)),
  HI_hi = apply(bm, 2, function(x) safe_q(x, 0.975))
)


hi_out <- hi_tbl %>% left_join(hi_ci, by="Sample_ID")

# ---- classification WITHOUT arbitrary thresholds ----
# call “hybrid” if 95% CI excludes {0,1}
hi_out <- hi_out %>%
  mutate(
    hybrid_by_CI = (HI_hi < 0.99 & HI_lo > 0.01),
    class = case_when(
      !hybrid_by_CI ~ "pure/uncertain",
      HI >= 0.75    ~ "Sag-backcross-like",
      HI <= 0.25    ~ "Nem-backcross-like",
      abs(HI - 0.5) <= 0.1 & H_I >= 0.6 ~ "F1-ish",
      TRUE          ~ "admixed"
    )
  )

write_tsv(hi_out, paste0(out_prefix, "_hybrid_index.tsv"))

# ---- plot: classic HI vs H_I triangle ----
ggplot(hi_out, aes(HI, H_I, color=class)) +
  geom_point(size=1.8, alpha=0.8) +
  scale_x_continuous(limits=c(0,1)) + scale_y_continuous(limits=c(0,1)) +
  labs(x="Hybrid Index (0 = pure Nem, 1 = pure Sag)",
       y="Interspecific heterozygosity (weighted)",
       title="Hybrid index vs interspecific heterozygosity") +
  theme_classic() + theme(legend.position="right")
ggsave(paste0(out_prefix, "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/HI_vs_HIhet.png"), width=6.5, height=4.5, dpi=150)

################################################################################
######################## HYBRID INDEX PER YEAR ################################
################################################################################

# --- If hi_out already exists from your code, great.
# --- Otherwise read the TSV you wrote earlier:
if (!exists("hi_out")) {
  hi_out <- readr::read_tsv(
    "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_rad_hybrid_index.tsv",
    show_col_types = FALSE
  )
}

# Bring in site/year metadata and keep only sites B & D
meta <- readr::read_tsv(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt",
  show_col_types = FALSE
) # columns: Sample_ID, site, year

hi_meta <- hi_out %>%
  dplyr::left_join(meta, by = "Sample_ID") %>%
  dplyr::filter(site %in% c("B","D"), !is.na(year)) %>%
  dplyr::mutate(year = as.factor(year))

# Colors for sites (avoid species colors to reduce confusion)
site_cols <- c(B = "darkgreen", D = "darkblue")  # steelblue vs dark orange

# ---------- Variant A: 4 triangles (one per year), colored by site ----------
p_year_color <- ggplot2::ggplot(hi_meta, aes(HI, H_I, color = site)) +
  ggplot2::geom_point(size = 1.8, alpha = 0.9) +
  ggplot2::scale_x_continuous(limits = c(0,1)) +
  ggplot2::scale_y_continuous(limits = c(0,1)) +
  ggplot2::facet_wrap(~ year, ncol = 2) +
  ggplot2::scale_color_manual(values = site_cols, name = "Site") +
  ggplot2::labs(
    title = "Hybrid index vs interspecific heterozygosity",
    subtitle = "Panels = years; points colored by site (B, D)",
    x = "Hybrid Index (0 = pure Nem, 1 = pure Sag)",
    y = "Interspecific heterozygosity (weighted)"
  ) +
  ggplot2::theme_classic() +
  ggplot2::theme(legend.position = "top")

ggplot2::ggsave(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_triangle_byYear_colorSite.png",
  p_year_color, width = 7.5, height = 6, dpi = 150
)

# ---------- Variant B: grid (rows=site, cols=year), no color mapping ----------
p_grid <- ggplot2::ggplot(hi_meta, aes(HI, H_I)) +
  ggplot2::geom_point(size = 1.8, alpha = 0.9) +
  ggplot2::scale_x_continuous(limits = c(0,1)) +
  ggplot2::scale_y_continuous(limits = c(0,1)) +
  ggplot2::facet_grid(rows = vars(site), cols = vars(year)) +
  ggplot2::labs(
    title = "Hybrid index vs interspecific heterozygosity",
    subtitle = "Rows = sites (B, D); columns = years",
    x = "Hybrid Index (0 = pure Nem, 1 = pure Sag)",
    y = "Interspecific heterozygosity (weighted)"
  ) +
  ggplot2::theme_classic() +
  ggplot2::theme(legend.position = "none")

ggplot2::ggsave(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_triangle_grid_siteXyear.png",
  p_grid, width = 9, height = 5.5, dpi = 150
)


#################### PANELS SIDE BY SIDE ##########################
# --- Load hi_out if needed (comment out if it's already in memory)
# hi_out <- readr::read_tsv(
#   "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_rad_hybrid_index.tsv",
#   show_col_types = FALSE
# )

# Site/year metadata
meta <- readr::read_tsv(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt",
  show_col_types = FALSE
) # columns: Sample_ID, site, year

library(dplyr); library(ggplot2); library(tidyr)

# Keep only sites B and D; order years left→right
df <- hi_out %>%
  left_join(meta, by = "Sample_ID") %>%
  filter(site %in% c("B","D"), !is.na(year)) %>%
  mutate(year = factor(year, levels = c(2015, 2016, 2023, 2024)))

# Build per-year labels: n total, and n per site (B, D)
lab <- df %>%
  count(year, site) %>%
  pivot_wider(names_from = site, values_from = n, values_fill = 0) %>%
  mutate(
    n_total = B + D,
    label = paste0("n=", n_total, " (B=", B, ", D=", D, ")"),
    x = 0.02,  # where to print the text inside each facet (left-top)
    y = 0.98
  )

# Colors for the two sites
site_cols <- c(B = "darkgreen", D = "darkblue")

# Plot: years side-by-side, colored by site, with sample-size text
p <- ggplot(df, aes(HI, H_I, color = site)) +
  geom_point(size = 1.8, alpha = 0.9) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  facet_wrap(~ year, nrow = 1) +
  geom_text(data = lab, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3.3) +
  scale_color_manual(values = site_cols, name = "Site") +
  labs(
    title = "Hybrid index vs interspecific heterozygosity",
    subtitle = "Years side-by-side; points colored by site (B, D)",
    x = "Hybrid Index (0 = pure Nem, 1 = pure Sag)",
    y = "Interspecific heterozygosity (weighted)"
  ) +
  theme_classic() +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_triangle_years_side_by_side.png",
  p, width = 10.5, height = 3.7, dpi = 150
)
################################################################################
####### triangle plots with the pure ones as well ##############################
################################################################################

# --- HI for ALL samples (Sag + Nem + Hyb) 
idx_all <- seq_len(ncol(dos_sag))

calc_hi <- function(vec){
  v <- as.numeric(vec)
  ok <- !is.na(v)
  ww <- w[ok]; vv <- v[ok]
  if (sum(ok) < 50) return(c(HI=NA_real_, H_I=NA_real_, n_loci=sum(ok), w_total=sum(ww)))
  hi  <- sum(ww * vv) / (2 * sum(ww))                # Hybrid Index (0=Nem, 1=Sag)
  HIh <- sum(ww * (vv == 1)) / sum(ww)               # weighted interspecific heterozygosity
  c(HI=hi, H_I=HIh, n_loci=sum(ok), w_total=sum(ww))
}

mat_all <- apply(dos_sag[, idx_all, drop=FALSE], 2, calc_hi)
hi_all <- tibble::tibble(
  Sample_ID = samples[idx_all],
  HI        = as.numeric(mat_all["HI", ]),
  H_I       = as.numeric(mat_all["H_I", ]),
  n_loci    = as.numeric(mat_all["n_loci", ]),
  w_total   = as.numeric(mat_all["w_total", ])
)

# --- add site/year; keep only sites B and D ---
meta <- readr::read_tsv(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt",
  show_col_types = FALSE
)  # Sample_ID, site, year

hi_meta <- hi_all %>%
  dplyr::left_join(meta, by="Sample_ID") %>%
  dplyr::filter(site %in% c("B","D"), !is.na(year)) %>%
  dplyr::mutate(year = factor(year, levels = c(2015, 2016, 2023, 2024)))

# --- per-year labels (n total + B/D) ---
lab <- hi_meta %>%
  dplyr::count(year, site) %>%
  tidyr::pivot_wider(names_from = site, values_from = n, values_fill = 0) %>%
  dplyr::mutate(
    n_total = B + D,
    label = paste0("n=", n_total, " (B=", B, ", D=", D, ")"),
    x = 0.02, y = 0.98
  )

# --- colors (sites) ---
site_cols <- c(B = "darkorange", D = "darkgreen")  # steelblue / dark orange

# --- plot: years side-by-side, triangle outline + thin x=0.5 line ---
library(ggplot2)


summary(hi_meta)

p <- ggplot(hi_meta, aes(HI, H_I, color = site)) +
  geom_point(size = 6, alpha = 0.4) +
  # thin triangle outline: (0,0)->(0.5,1)->(1,0)
  annotate("segment", x = 0,   y = 0, xend = 0.5, yend = 1, size = 0.2, colour = "grey40") +
  annotate("segment", x = 0.5, y = 1, xend = 1,   yend = 0, size = 0.2, colour = "grey40") +
  # thin vertical guide at 0.5
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.2, colour = "grey40") +
  scale_x_continuous(limits = c(0,1)) +
  scale_y_continuous(limits = c(0,1)) +
  facet_wrap(~ year, nrow = 2) +
  # sample-size text per panel
  geom_text(data = lab, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3.3) +
  scale_color_manual(values = site_cols, name = "Site") +
  labs(
    title = "Hybrid index vs interspecific heterozygosity",
    subtitle = "Years side-by-side; points colored by site (B vs D)",
    x = "Hybrid Index (0 = pure Nem, 1 = pure Sag)",
    y = "Interspecific heterozygosity"
  ) +
  theme_classic() +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave(
  "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hybrid_index/HI_triangle_years_side_by_side_ALL.png",
  p, width = 11, height = 3.8, dpi = 150
)
################################################################################
######## sample check ##########################################################
################################################################################
meta <- readr::read_tsv("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt", show_col_types = FALSE)

# Overall site totals
table(meta$site)

# How many in B or D in the metadata
sum(meta$site %in% c("B","D"))

# Cross-tab by year and site
with(meta, table(year, site))

# See if any B/D samples are in the metadata but missing from the HI table (name mismatch etc.)
library(dplyr)
anti_join(meta %>% filter(site %in% c("B","D")), hi_all, by = "Sample_ID")  # in metadata, not in HI
anti_join(hi_all, meta %>% filter(site %in% c("B","D")), by = "Sample_ID")  # in HI, not in metadata

# Check for duplicated Sample_IDs in metadata
meta %>% count(Sample_ID) %>% filter(n > 1)
################################################################################









###############################################################################
################ ONE FILE MERGER FOR ALL 3 RUNS OF HYBRID DETECTION ###########
###############################################################################
# packages
library(readr); library(dplyr); library(tidyr); library(stringr)

# ---- paths ----
paths <- list(
  Q     = "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/allele_freq_330_per_year/qmat_330_species_years_threshold98.txt",
  HYDE  = "hyde_sag-ind.txt",  # in your working directory
  META  = "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt",
  MAP   = "map.txt",           # optional; if present we'll annotate HyDe status
  HI_TSV = "HI_rad_hybrid_index.tsv"  # fallback if hi_out isn't in memory
)

# ---- 1) ADMIXTURE ----
Q <- read_tsv(paths$Q, show_col_types = FALSE)
stopifnot(all(c("Sample_ID","q1","q2") %in% names(Q)))  # q1 = Sag, q2 = Nem
Q2 <- Q %>%
  mutate(ADMIX_label_strict = case_when(
    q1 >= 0.98 ~ "Sag",
    q2 >= 0.98 ~ "Nem",
    TRUE       ~ "hybrid"
  )) %>%
  select(Sample_ID, q1, q2, species_assignment = any_of("species_assignment"),
         year_qmat = any_of("year"), ADMIX_label_strict)

# ---- 2) HyDe (individual) ----
HY <- read_tsv(paths$HYDE, show_col_types = FALSE)
HY <- HY %>% mutate(q_BH = p.adjust(Pvalue, method = "BH"))

# orientation check: report Sag fraction as 1 - Gamma if that correlates better with q1
HYtmp <- HY %>% rename(Sample_ID = Hybrid)
Mtest <- HYtmp %>% select(Sample_ID, Gamma) %>% left_join(Q2, by="Sample_ID")
r1 <- suppressWarnings(cor(Mtest$Gamma, Mtest$q1, use="complete.obs"))
r2 <- suppressWarnings(cor(1 - Mtest$Gamma, Mtest$q1, use="complete.obs"))
Sag_from_Gamma <- if (!is.na(r2) && (is.na(r1) || r2 > r1)) (1 - HY$Gamma) else HY$Gamma

HY2 <- HY %>%
  transmute(
    Sample_ID = Hybrid,
    Gamma,
    Sag_fraction_fromHyDe = Sag_from_Gamma,
    Nem_fraction_fromHyDe = 1 - Sag_fraction_fromHyDe,
    Zscore, Pvalue, q_BH,
    HyDe_hybrid_minimal = (q_BH <= 0.05) & (Gamma > 0) & (Gamma < 1),
    HyDe_label = case_when(
      q_BH > 0.05 | !(Sag_fraction_fromHyDe > 0 & Sag_fraction_fromHyDe < 1) ~ "pure/uncertain",
      Sag_fraction_fromHyDe >= 0.75 ~ "Sag-backcross-like",
      Sag_fraction_fromHyDe <= 0.25 ~ "Nem-backcross-like",
      Sag_fraction_fromHyDe >= 0.40 & Sag_fraction_fromHyDe <= 0.60 ~ "F1-ish",
      TRUE ~ "admixed"
    )
  )

# ---- 3) Hybrid Index (prefer in-memory `hi_out`, else TSV) ----
HI <- if (exists("hi_out")) {
  hi_out
} else if (file.exists(paths$HI_TSV)) {
  read_tsv(paths$HI_TSV, show_col_types = FALSE)
} else {
  tibble(Sample_ID=character())
}

needed <- c("Sample_ID","HI","H_I","HI_lo","HI_hi","hybrid_by_CI","class","n_loci","w_total")
for (nm in needed) if (!nm %in% names(HI)) HI[[nm]] <- NA
HI2 <- HI %>%
  mutate(
    HI_label = case_when(
      !is.na(HI_lo) & HI_lo >= 0.99 ~ "pure Sag (boot CI)",
      !is.na(HI_hi) & HI_hi <= 0.01 ~ "pure Nem (boot CI)",
      hybrid_by_CI %in% TRUE        ~ "hybrid (boot CI)",
      TRUE                          ~ "uncertain (CI includes {0,1})"
    )
  ) %>%
  select(Sample_ID, HI, H_I, HI_lo, HI_hi, hybrid_by_CI, HI_label, n_loci, w_total)

# ---- 4) Site / year metadata ----
META <- read_tsv(paths$META, show_col_types = FALSE) %>%
  rename(year_meta = year)  # cols: Sample_ID, site, year

# ---- 5) Optional: annotate who was in HyDe’s "Hyb" vs anchors (Sag/Nem) ----
MAP_annot <- if (file.exists(paths$MAP)) {
  read_tsv(paths$MAP, col_names = c("Sample_ID","HyDe_group"), show_col_types = FALSE)
} else {
  tibble(Sample_ID = character(), HyDe_group = character())
}

# ---- 6) Merge all sources ----
merged <- Q2 %>%
  left_join(META, by="Sample_ID") %>%
  mutate(year = coalesce(year_meta, year_qmat)) %>%
  select(-year_meta, -year_qmat) %>%
  left_join(HY2, by="Sample_ID") %>%
  left_join(HI2, by="Sample_ID") %>%
  left_join(MAP_annot, by="Sample_ID") %>%
  mutate(
    HyDe_status = case_when(
      !is.na(HyDe_group) & HyDe_group == "Hyb" ~ "tested",
      !is.na(HyDe_group) & HyDe_group %in% c("Sag","Nem") ~ "not_tested (anchor)",
      TRUE ~ if_else(is.na(Gamma), "not_tested", "tested")
    )
  )

# simple agreement flags
lab_from_text <- function(x){
  if (is.na(x)) return(NA_character_)
  s <- as.character(x)
  if (grepl("Sag", s)) return("Sag")
  if (grepl("Nem", s)) return("Nem")
  if (grepl("hybrid", s)) return("hybrid")
  return(NA_character_)
}
library(stringr)

merged <- merged %>%
  mutate(
    ADMIX_label = ADMIX_label_strict,
    
    HyDe_label_simple = case_when(
      is.na(HyDe_label) ~ NA_character_,
      str_detect(HyDe_label, "Sag") ~ "Sag",
      str_detect(HyDe_label, "Nem") ~ "Nem",
      str_detect(HyDe_label, "hybrid") ~ "hybrid",
      TRUE ~ NA_character_
    ),
    
    HI_label_simple = case_when(
      is.na(HI_label) ~ NA_character_,
      str_detect(HI_label, "Sag") ~ "Sag",
      str_detect(HI_label, "Nem") ~ "Nem",
      str_detect(HI_label, "hybrid") ~ "hybrid",
      TRUE ~ NA_character_
    ),
    
    ADMIX_vs_HyDe_agree = ADMIX_label == HyDe_label_simple,
    ADMIX_vs_HI_agree   = ADMIX_label == HI_label_simple,
    HyDe_vs_HI_agree    = HyDe_label_simple == HI_label_simple
  )


# reorder columns for readability
merged <- merged %>%
  select(Sample_ID, site, year,
         q1, q2, species_assignment, ADMIX_label_strict,
         Sag_fraction_fromHyDe, Nem_fraction_fromHyDe, Zscore, Pvalue, q_BH, HyDe_hybrid_minimal, HyDe_label, HyDe_status,
         HI, H_I, HI_lo, HI_hi, hybrid_by_CI, HI_label, n_loci, w_total,
         ADMIX_vs_HyDe_agree, ADMIX_vs_HI_agree, HyDe_vs_HI_agree)

# write
write_csv(merged, "integrated_assignments_R.csv")
message("Wrote integrated_assignments_R.csv with ", nrow(merged), " rows.")

################################################################################
##################### admixture like plot for hyde #############################
################################################################################
# ==== HyDe-only Policy A (simple & documented) ====

# Hybrid = HyDe significant (BH-FDR q_BH ≤ 0.05) and 0<γ<1
# Pure   = everyone else.
# For non-hybrids, species = Sag if Sag ancestry ≥ 0.5 else Nem.
# Anchors keep their known species (ADMIX_label_strict).

# Packages
# install.packages(c("readr","dplyr","ggplot2","tidyr","scales","rlang"))
library(readr); library(dplyr); library(ggplot2)
library(tidyr); library(scales); library(rlang)

# 1) Load your integrated file
dat <- read_csv("integrated_with_consensus.csv", show_col_types = FALSE)

# 2) Build HyDe-oriented Sag ancestry
# Prefer HyDe's Sag_fraction_fromHyDe; else 1 - Gamma (column!), not the Gamma() function.
has_hyde  <- "Sag_fraction_fromHyDe" %in% names(dat)
has_gamma <- "Gamma" %in% names(dat)

Sag_from_hyde  <- if (has_hyde) dat$Sag_fraction_fromHyDe else rep(NA_real_, nrow(dat))
Sag_from_gamma <- if (has_gamma) 1 - suppressWarnings(as.numeric(dat[["Gamma"]])) else rep(NA_real_, nrow(dat))

dat <- dat %>%
  mutate(
    Sag_fraction = coalesce(Sag_from_hyde, Sag_from_gamma),
    # HyDe test presence & significance
    q_BH_num     = suppressWarnings(as.numeric(.data[["q_BH"]])),
    HyDe_tested  = !is.na(q_BH_num),
    HyDe_sig     = HyDe_hybrid_minimal %in% TRUE
  )

# 3) Assign species (HyDe-only Policy A)
dat <- dat %>%
  mutate(
    # For non-hybrids that were tested: decide Sag/Nem by Sag_fraction direction
    species_nonhyb = case_when(
      HyDe_sig ~ NA_character_,
      !is.na(Sag_fraction) & Sag_fraction >= 0.5 ~ "Sag",
      !is.na(Sag_fraction) & Sag_fraction <  0.5 ~ "Nem",
      TRUE ~ NA_character_
    ),
    # For anchors (not tested), keep ADMIX strict if present
    species_anchor = case_when(
      !HyDe_tested & ADMIX_label_strict %in% c("Sag","Nem") ~ ADMIX_label_strict,
      TRUE ~ NA_character_
    ),
    # Final label
    label_policyA = case_when(
      HyDe_sig ~ "hybrid",
      !is.na(species_nonhyb) ~ species_nonhyb,
      !is.na(species_anchor) ~ species_anchor,
      TRUE ~ "pure"   # fallback (should be rare)
    )
  )

# 4) Export a simple labels table
out_tab <- dat %>%
  transmute(
    Sample_ID, site, year,
    HyDe_tested,
    q_BH = q_BH_num,
    Gamma = if (has_gamma) suppressWarnings(as.numeric(.data[["Gamma"]])) else NA_real_,
    Sag_fraction,
    label_policyA
  )
write_csv(out_tab, "hyde_policyA_labels.csv")

# 5) Summarize overall γ among HyDe hybrids per site×year
gamma_summary <- dat %>%
  mutate(Gamma_num = if (has_gamma) suppressWarnings(as.numeric(.data[["Gamma"]])) else NA_real_) %>%
  filter(HyDe_sig, !is.na(Gamma_num), !is.na(site), !is.na(year)) %>%
  group_by(site, year) %>%
  summarise(
    n_hybrids          = dplyr::n(),
    mean_Gamma_Nem     = mean(Gamma_num),       # Nem fraction among hybrids
    mean_Sag_fraction  = mean(1 - Gamma_num),   # Sag fraction among hybrids
    .groups = "drop"
  )
write_csv(gamma_summary, "hyde_gamma_summary_by_site_year.csv")

# 6) Per-year composition plot (anchors + HyDe calls)
col_sag       <- "#56B4E9"  # skyblue
col_sag_dark  <- "#1f78b4"  # dark blue (anchors)
col_nem       <- "tomato"   # tomato
col_nem_dark  <- "#b22222"  # dark red (anchors)
col_hybrid    <- "grey40"   # hybrid

plot_df <- dat %>%
  mutate(
    bucket = case_when(
      !HyDe_tested & label_policyA=="Sag" ~ "anchor Sag",
      !HyDe_tested & label_policyA=="Nem" ~ "anchor Nem",
      HyDe_sig                             ~ "HyDe hybrid",
      HyDe_tested & label_policyA=="Sag"   ~ "non-hybrid Sag",
      HyDe_tested & label_policyA=="Nem"   ~ "non-hybrid Nem",
      TRUE                                 ~ NA_character_
    )
  ) %>%
  filter(!is.na(year), !is.na(bucket)) %>%
  count(year, bucket) %>%
  group_by(year) %>% mutate(prop = n/sum(n)) %>% ungroup()

plot_df$bucket <- factor(plot_df$bucket,
                         levels=c("anchor Sag","anchor Nem","non-hybrid Sag","non-hybrid Nem","HyDe hybrid"))
cols <- c("anchor Sag"=col_sag_dark, "anchor Nem"=col_nem_dark,
          "non-hybrid Sag"=col_sag,  "non-hybrid Nem"=col_nem,
          "HyDe hybrid"=col_hybrid)

p <- ggplot(plot_df, aes(x=factor(year), y=prop, fill=bucket)) +
  geom_col(width=.8) +
  scale_y_continuous(labels=scales::percent) +
  scale_fill_manual(values=cols) +
  labs(title="HyDe-only composition by year (anchors + HyDe calls)",
       x="Year", y="Proportion", fill=NULL) +
  theme_classic() + theme(legend.position="right")
ggsave("hyde_policyA_composition_by_year.png", p, width=7.5, height=4.8, dpi=150)

# 7) Quick counts per year (for slide/table)
counts_year <- dat %>%
  count(year, label_policyA) %>%
  tidyr::pivot_wider(names_from=label_policyA, values_from=n, values_fill=0)
write_csv(counts_year, "hyde_policyA_counts_by_year.csv")

message("Done. Wrote: hyde_policyA_labels.csv, hyde_gamma_summary_by_site_year.csv, hyde_policyA_composition_by_year.png, hyde_policyA_counts_by_year.csv")


################################################################################
################################################################################
################################################################################
#################################################################################
## ================== HyDe-only composition (sites B & D, anchors included) ==================

# packages
# install.packages(c("readr","dplyr","tidyr","ggplot2","scales"))
library(readr); library(dplyr); library(tidyr); library(ggplot2); library(scales)

# --- paths (edit only if needed) ---
hyde_ind_path <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hyde_data/hyde_sag-ind.txt"   # HyDe individual results (Hybrid, Pvalue, Gamma, ...)
map_path      <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/hyde_data/map.txt"            # two columns: Sample_ID <tab> Group (Sag/Nem/Hyb/Out)
meta_path     <- "data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/samples330_sites_year.txt"

# --- 1) read HyDe results and compute BH-FDR ---
ind <- read_tsv(hyde_ind_path, show_col_types = FALSE)
stopifnot(all(c("Hybrid","Pvalue","Gamma") %in% names(ind)))

ind <- ind %>%
  mutate(
    q_BH = p.adjust(Pvalue, method = "BH"),
    # Orientation: in your system γ tracked Nem; Sag ancestry = 1 - γ
    Sag_fraction = 1 - Gamma,
    HyDe_tested  = TRUE,
    HyDe_sig     = (q_BH <= 0.05) & (Gamma > 0) & (Gamma < 1)
  ) %>%
  rename(Sample_ID = Hybrid)

# --- 2) read anchors from map.txt (Sag/Nem/Hyb/Out) ---
map <- read_tsv(map_path, col_names = c("Sample_ID","Map_group"), show_col_types = FALSE)

# --- 3) merge HyDe results + anchors; assign final groups (HyDe-only policy) ---
#     - If HyDe_sig: Hybrid
#     - Else if tested: Sag if Sag_fraction ≥ 0.5, else Nem
#     - Else (not tested): use anchor Sag/Nem from map
all_ids <- union(ind$Sample_ID, map$Sample_ID)

dat <- tibble(Sample_ID = all_ids) %>%
  left_join(ind %>% select(Sample_ID, Pvalue, q_BH, Gamma, Sag_fraction, HyDe_tested, HyDe_sig),
            by = "Sample_ID") %>%
  mutate(HyDe_tested = coalesce(HyDe_tested, FALSE)) %>%
  left_join(map, by = "Sample_ID") %>%
  mutate(
    group = case_when(
      HyDe_sig ~ "Hybrid",
      HyDe_tested & !HyDe_sig & !is.na(Sag_fraction) & Sag_fraction >= 0.5 ~ "Sag",
      HyDe_tested & !HyDe_sig & !is.na(Sag_fraction) & Sag_fraction <  0.5 ~ "Nem",
      !HyDe_tested & Map_group %in% c("Sag","Nem") ~ Map_group,  # anchors
      TRUE ~ NA_character_
    )
  )

# --- 4) add site/year; keep only B and D ---
meta <- read_tsv(meta_path, show_col_types = FALSE)  # Sample_ID, site, year
stopifnot(all(c("Sample_ID","site","year") %in% names(meta)))

dat <- dat %>%
  left_join(meta, by = "Sample_ID") %>%
  filter(site %in% c("B","D"), !is.na(year), !is.na(group))

# --- 5) Year × Group counts and proportions per site ---
counts <- dat %>%
  count(site, year, group) %>%
  group_by(site, year) %>%
  mutate(N = sum(n), prop = n / N) %>%
  ungroup() %>%
  mutate(
    group = factor(group, levels = c("Sag","Nem","Hybrid")),
    year  = factor(year, levels = c(2015, 2016, 2023, 2024))
  )

# (console) show the contingency tables & Fisher p-values
cat("\n--- Year × Group tables and Fisher (MC) p-values ---\n")
for (s in c("B","D")) {
  tab <- xtabs(n ~ year + group, data = counts %>% filter(site == s))
  cat("\nSite", s, ":\n"); print(tab)
  pval <- fisher.test(tab, simulate.p.value = TRUE, B = 100000)$p.value
  cat("Fisher (MC) p =", signif(pval, 3), "\n")
}

# --- 6) compute Fisher (MC) p per site for plot annotation ---
Biter <- 100000L
site_tests <- counts %>%
  group_by(site) %>%
  do({
    tab <- xtabs(n ~ year + group, data = .)
    tibble(p = fisher.test(tab, simulate.p.value = TRUE, B = Biter)$p.value)
  }) %>%
  ungroup() %>%
  mutate(
    label = paste0("Fisher (MC)  p=", ifelse(p < 0.001, "<0.001", signif(p, 3))),
    x = factor(2024, levels = levels(counts$year)),  # right-most year for label
    y = 1.08
  )
print(site_tests)

# --- 7) stacked proportion barplot (totals on top; Fisher p on top-right) ---
totals_df <- counts %>% distinct(site, year, N)
cols <- c(Sag="#56B4E9", Nem="tomato", Hybrid="grey50")

p <- ggplot(counts, aes(x = year, y = prop, fill = group)) +
  geom_col(width = 0.8) +
  # totals at top of each bar
  geom_text(data = totals_df,
            aes(x = year, y = 1.02, label = as.character(N)),
            inherit.aes = FALSE, size = 3.2) +
  # Fisher p-value per site
  geom_text(data = site_tests,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = 0, size = 3.1) +
  scale_fill_manual(values = cols) +
  # keep axis at 0–100% but allow labels above
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.16))) +
  facet_wrap(~ site, nrow = 1) +
  labs(
    title = "HyDe-based composition by year (sites B & D; anchors included)",
    subtitle = "Fisher’s exact test (Monte-Carlo) on Year × Group counts, per site",
    x = "Year", y = "Proportion", fill = "Group"
  ) +
  theme_classic() +
  theme(legend.position = "right",
        plot.margin = margin(5.5, 18, 5.5, 5.5)) +
  coord_cartesian(ylim = c(0, 1), clip = "off")

ggsave("HyDe_sitesB_D_composition_Fisher.png", p, width = 9.8, height = 4.9, dpi = 150)
p
