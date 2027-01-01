getwd()

setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs")

# ---- packages ----
# install.packages(c("readr","dplyr","tidyr","ggplot2","stringr","purrr"))
library(readr); library(dplyr); library(tidyr); library(ggplot2); library(stringr); library(purrr)

# ---- choose the Q file and the threshold ----
# Use one of:
# q_path <- "qmat_330_species_years_threshold95.txt"
q_path <- "qmat_330_species_years_threshold98.txt"
thr <- 0.98   # set to 0.95 if you want that analysis

# ---- read data ----
Q <- read_tsv(q_path, show_col_types = FALSE)  # columns: Sample_ID, q1, q2, species_assignment, year
META <- read_tsv("samples330_sites_year.txt", show_col_types = FALSE)  # columns: Sample_ID, site, year

# ---- merge site & year (prefer META year if present) ----
dat <- Q %>%
  select(Sample_ID, q1, q2, year_q = year) %>%
  left_join(META, by = "Sample_ID") %>%
  mutate(year = coalesce(year, year_q)) %>%
  select(Sample_ID, site, year, q1, q2)

# keep only sites B and D
dat <- dat %>% filter(site %in% c("B","D"), !is.na(year))

# ---- classify by ADMIXTURE threshold ----
# Sag if q1 >= thr; Nem if q2 >= thr; else Hybrid
dat <- dat %>%
  mutate(group = case_when(
    q1 >= thr ~ "Sag",
    q2 >= thr ~ "Nem",
    TRUE      ~ "Hybrid"
  ))

# Quick sanity checks
cat("N total (B/D):", nrow(dat), "\n")
print(with(dat, table(site, year)))
print(with(dat, table(site, group)))

# ---- stacked proportion barplot (sites B & D) ----
# counts and proportions per site × year × group
counts <- dat %>%
  count(site, year, group) %>%
  group_by(site, year) %>%
  mutate(prop = n / sum(n), N = sum(n)) %>%
  ungroup()

# order years left→right if needed
counts <- counts %>%
  mutate(year = factor(year, levels = sort(unique(year))))

# optional: order legend consistently
counts$group <- factor(counts$group, levels = c("Sag","Nem","Hybrid"))
cols <- c(Sag = "#56B4E9", Nem = "tomato", Hybrid = "grey50")

# counts has: site, year, group, n (count), prop, N (total per site×year)

library(dplyr); library(ggplot2)

# 1) control stacking order (and legend order)
group_levels <- c("Sag","Nem","Hybrid")
counts <- counts %>% mutate(group = factor(group, levels = group_levels))

library(dplyr); library(ggplot2)

# counts has: site, year, group, n (count), prop, N (total per site×year)

# Optional: order legend consistently
counts$group <- factor(counts$group, levels = c("Sag","Nem","Hybrid"))

# One row per bar for the TOTAL at the top
totals_df <- counts %>%
  distinct(site, year, N) %>%
  mutate(year = factor(year, levels = levels(counts$year)))

cols <- c(Sag="#56B4E9", Nem="tomato", Hybrid="grey50")

p <- ggplot(counts, aes(x = year, y = prop, fill = group)) +
  geom_col(width = 0.8) +
  # totals once per bar (just above the stack)
  geom_text(data = totals_df,
            aes(x = year, y = 1.02, label = as.character(N)),
            inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.12))) +  # room for the top label
  facet_wrap(~ site, nrow = 1) +
  labs(
    title = paste0("Composition by year at sites B and D (threshold = ", thr, ")"),
    x = "Year", y = "Proportion", fill = "Group"
  ) +
  theme_classic() +
  theme(legend.position = "right",
        plot.margin = margin(5.5, 12, 5.5, 5.5))

ggsave(paste0("ADMIX_proportions_siteB_siteD_thr", gsub("\\.","",thr), "_totalsOnly.png"),
       p, width = 9.5, height = 4.8, dpi = 150)


# minimal inputs:
# EITHER you have per-sample rows `dat` with columns: year, group, (optional) site
#   where group ∈ { "Sag", "Nem", "Hybrid" }
# OR you already have counts `counts` with columns: site, year, group, n

# --- A) From per-sample rows (recommended) ---
# 1) All sites together
tab_all <- with(dat, table(year, group))           # Year × Group counts
print(tab_all)
chisq_all <- chisq.test(tab_all)                   # χ² test of independence
chisq_all                                         # shows X², df, p-value
prop.table(tab_all, 1)                             # row-wise proportions (relative by year)

# Effect size (Cramér’s V)
k_all <- min(nrow(tab_all)-1, ncol(tab_all)-1)
V_all <- sqrt(as.numeric(chisq_all$statistic) / (sum(tab_all) * k_all))
V_all

# 2) Per site (B and D)
for(s in c("B","D")){
  sub <- subset(dat, site == s)
  tab <- with(sub, table(year, group))
  cat("\n=== Site", s, "===\n"); print(tab)
  # If expected counts are small, switch to Monte-Carlo Fisher:
  chi <- suppressWarnings(chisq.test(tab))
  if(min(chi$expected) < 5){
    chi <- fisher.test(tab, simulate.p.value = TRUE, B = 100000)
    print(chi)  # p-value only (no X²)
  } else {
    print(chi)  # X², df, p-value
    k <- min(nrow(tab)-1, ncol(tab)-1)
    V <- sqrt(as.numeric(chi$statistic) / (sum(tab) * k))
    cat("Cramer's V:", round(V, 3), "\n")
  }
  cat("Row proportions (relative by year):\n")
  print(prop.table(tab, 1))
}

# --- B) If you already computed counts (site, year, group, n) ---
# All sites together:
tab_all2 <- xtabs(n ~ year + group, data = counts)
chisq_all2 <- chisq.test(tab_all2)
chisq_all2
prop.table(tab_all2, 1)

# Per site:
by(counts, counts$site, function(df){
  tab <- xtabs(n ~ year + group, data = df)
  chi <- suppressWarnings(chisq.test(tab))
  if(min(chi$expected) < 5){
    out <- fisher.test(tab, simulate.p.value = TRUE, B = 100000)
    print(tab); print(out)
  } else {
    print(tab); print(chi)
    k <- min(nrow(tab)-1, ncol(tab)-1)
    V <- sqrt(as.numeric(chi$statistic) / (sum(tab) * k))
    cat("Cramer's V:", round(V, 3), "\n")
  }
  cat("Row proportions:\n"); print(prop.table(tab, 1))
})

################################################################################
library(dplyr); library(ggplot2)

# tidy ordering
counts$group <- factor(counts$group, levels = c("Sag","Nem","Hybrid"))
counts$year  <- factor(counts$year, levels = sort(unique(counts$year)))

# totals once per bar
totals_df <- counts %>% distinct(site, year, N)

# Fisher (Monte-Carlo) per site on Year × Group counts
Biter <- 100000L
site_tests <- counts %>%
  group_by(site) %>%
  do({
    tab <- xtabs(n ~ year + group, data = .)
    p   <- fisher.test(tab, simulate.p.value = TRUE, B = Biter)$p.value
    tibble(p = p)
  }) %>%
  ungroup() %>%
  mutate(
    label = paste0("Fisher (MC)  p=",
                   ifelse(p < 0.001, "<0.001", signif(p, 3))),
    x = factor(tail(levels(counts$year), 1), levels = levels(counts$year)),
    y = 1.08
  )

# colors
cols <- c(Sag = "#56B4E9", Nem = "tomato", Hybrid = "grey50")

p <- ggplot(counts, aes(x = year, y = prop, fill = group)) +
  geom_col(width = 0.8) +
  geom_text(data = totals_df,
            aes(x = year, y = 1.02, label = as.character(N)),
            inherit.aes = FALSE, size = 3.2) +
  geom_text(data = site_tests,
            aes(x = x, y = 1.08, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = 0, size = 3.1) +
  scale_fill_manual(values = cols) +
  # ⬇️ no 'limits' here; give a bit of headroom
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.16))) +
  facet_wrap(~ site, nrow = 1) +
  labs(title = paste0("Composition by year at sites B and D (threshold = ", thr, ")"),
       subtitle = "Fisher’s exact test (Monte-Carlo) on Year × Group counts, per site",
       x = "Year", y = "Proportion", fill = "Group") +
  theme_classic() +
  theme(legend.position = "right",
        plot.margin = margin(5.5, 18, 5.5, 5.5)) +
  # axis stays 0–100%, but labels can draw outside
  coord_cartesian(ylim = c(0, 1), clip = "off")

ggsave(paste0("ADMIX_proportions_siteB_siteD_thr", gsub("\\.","",thr), "_FisherP.png"),
       p, width = 9.8, height = 4.9, dpi = 150)


################################################################################
############### 95 threshold ###################################################
################################################################################

# setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs")

library(readr); library(dplyr); library(tidyr); library(ggplot2)

# --- Inputs & threshold ---
q_path <- "qmat_330_species_years_threshold95.txt"
meta_path <- "samples330_sites_year.txt"
thr <- 0.95

# --- Read & merge ---
Q <- read_tsv(q_path, show_col_types = FALSE)            # Sample_ID, q1, q2, species_assignment, year
META <- read_tsv(meta_path, show_col_types = FALSE)      # Sample_ID, site, year

dat <- Q %>%
  select(Sample_ID, q1, q2, year_q = year) %>%
  left_join(META, by = "Sample_ID") %>%
  mutate(year = coalesce(year, year_q)) %>%
  select(Sample_ID, site, year, q1, q2) %>%
  filter(site %in% c("B","D"), !is.na(year))

# --- Classify by ADMIXTURE threshold (0.95) ---
dat <- dat %>%
  mutate(group = case_when(
    q1 >= thr ~ "Sag",
    q2 >= thr ~ "Nem",
    TRUE      ~ "Hybrid"
  ))

# --- Counts & proportions per site × year × group ---
counts <- dat %>%
  count(site, year, group) %>%
  group_by(site, year) %>%
  mutate(N = sum(n), prop = n / N) %>%
  ungroup() %>%
  mutate(
    group = factor(group, levels = c("Sag","Nem","Hybrid")),
    year  = factor(year, levels = c(2015, 2016, 2023, 2024))
  )

# --- Totals (one label per bar) ---
totals_df <- counts %>% distinct(site, year, N)

# --- Fisher (Monte-Carlo) per site on Year × Group counts ---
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
    # put at top-right of each facet
    x = factor(2024, levels = levels(counts$year)),
    y = 1.08
  )

print(site_tests)  # also show in console

# --- Plot (stacked proportions; totals on top; Fisher p on top-right) ---
cols <- c(Sag="#56B4E9", Nem="tomato", Hybrid="grey50")

p <- ggplot(counts, aes(x = year, y = prop, fill = group)) +
  geom_col(width = 0.8) +
  # totals
  geom_text(data = totals_df,
            aes(x = year, y = 1.02, label = as.character(N)),
            inherit.aes = FALSE, size = 3.2) +
  # Fisher p-value per site
  geom_text(data = site_tests,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = 0, size = 3.1) +
  scale_fill_manual(values = cols) +
  # force 0–100% axis, but allow labels above bars
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.16))) +
  facet_wrap(~ site, nrow = 1) +
  labs(
    title = paste0("Composition by year at sites B and D (threshold = ", thr, ")"),
    subtitle = "Fisher’s exact test (Monte-Carlo) on Year × Group counts, per site",
    x = "Year", y = "Proportion", fill = "Group"
  ) +
  theme_classic() +
  theme(legend.position = "right",
        plot.margin = margin(5.5, 18, 5.5, 5.5)) +
  coord_cartesian(ylim = c(0, 1), clip = "off")

ggsave(paste0("ADMIX_proportions95_siteB_siteD_thr", gsub("\\.","",thr), "_FisherP.png"),
       p, width = 9.8, height = 4.9, dpi = 150)

p  # display in R session



