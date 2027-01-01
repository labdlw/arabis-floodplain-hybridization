setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/filter_admixture_rad_only")

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(LEA)
proj <- snmf("RAD_admix_base_goodindv_pruned.vcf", K = 2, repetitions = 200, entropy = TRUE, seed = 123) # don't rerun, takes time
# Pick the best replicate
ce   <- cross.entropy(proj, K = 2)
best <- which.min(ce)
cat("Best replicate:", best, "CE =", ce[best], "\n")

#matching years with the sample order in the vcf
library(dplyr); library(readr)


# Extract the Q‐matrix and save
Qmat_rad <- Q(proj, K = 2, run = best)
write.table(
  Qmat_rad2,
  file      = "snmf_K2_alpha10_200reps_bestQ.txt",
  sep       = "\t",
  quote     = FALSE,
  col.names = c("V1","V2"),
  row.names = TRUE
)
# 8) Plot the admixture results
library(ggplot2)
# Read the Q-matrix

Qmat_rad <- read.table("snmf_K2_alpha10_200reps_bestQ.txt", header = TRUE, row.names = 1)
#get the sample names from sample_name_vcf.txt

sample_names <- read.table("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/filter_admixture_rad_only/popmap270.txt", header = FALSE, stringsAsFactors = FALSE)

Qmat_rad <- bind_cols(sample_names, Qmat_rad)
colnames(Qmat_rad) <- c("Sample_ID", "year", "V1", "V2") #V1 is nemorensis here
######
num_hybrids <- Qmat_rad %>% filter(V1 > 0.05 & V1 < 0.95) %>% nrow()
# Plot the admixture results with shaded hybrid zone and vertical cutoff lines
library(ggplot2)
ggplot(Qmat_rad, aes(x = V1)) +
  geom_histogram(binwidth = 0.015, fill = "lightblue", color = "black") +
  
  # New shaded region for hybrids
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = 0, ymax = Inf, 
           alpha = 0.2, fill = "orange") +
  
  # New vertical cutoff lines
  geom_vline(xintercept = c(0.05, 0.95), linetype = "dashed", color = "red") +
  
  # Label number of hybrids
  annotate("text", x = 0.5, y = 12, 
           label = paste("Hybrids:", num_hybrids), 
           size = 4.5, fontface = "bold") +
  
  labs(
    title = "Admixture Distribution with Hybrid Zone (K = 2)",
    x = "V1 (nemorensis ancestry)",
    y = "Number of Individuals"
  ) +
  theme_minimal()

#save plot
ggsave("admixture_distribution_with_hybrid_zone_shaded_95cutoff.png", width = 8, height = 4, dpi = 300)


################################# facet wrap 4 years ##################

library(dplyr)
library(ggplot2)

# classify hybrids + (optional) species calls from K=2
Qmat_rad2 <- Qmat_rad %>%
  mutate(
    hybrid = V1 > 0.05 & V1 < 0.95, 
    species_call = case_when(
      V1 >= 0.95 ~ "A. sagittata",
      V1 <= 0.05 ~ "A. nemorensis",
      TRUE        ~ "hybrid"
    )
  )

# per-year hybrid counts (for facet labels)
hyb_counts <- Qmat_rad2 %>%
  group_by(year) %>%
  summarise(hybrids = sum(hybrid), .groups = "drop")

ggplot(Qmat_rad2, aes(x = V1)) +
  geom_histogram(binwidth = 0.015, fill = "lightblue", color = "black") +
  # shade hybrid window in every facet
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = -Inf, ymax = Inf,
           alpha = 0.2, fill = "orange") +
  geom_vline(xintercept = c(0.05, 0.95), linetype = "dashed", color = "red") +
  # per-year hybrid count at top of each facet
  geom_text(data = hyb_counts,
            aes(x = 0.5, y = Inf, label = paste("Hybrids:", hybrids)),
            vjust = 1.2, inherit.aes = FALSE) +
  facet_wrap(~ year, ncol = 2) +
  labs(
    title = "Admixture (K = 2) by year",
    x = "V1 (A. sagittata ancestry)",
    y = "Number of individuals"
  ) +
  theme_minimal()
#save plot 
ggsave("admixture_by_year_with_hybrid_zone.png", width = 8, height = 6, dpi = 300)
head(Qmat_rad2)


#save Qmat_rad2_rad2 as a csv
write.csv(Qmat_rad2, "Qmat_3years_rad_only_speciescalled.csv", row.names = FALSE)
write.table(Qmat_rad2, "Qmat_3years_rad_only_speciescalled.txt", row.names = FALSE, quote=F)

################# sorted q admixture plot ######################################

library(ggplot2)
library(dplyr)
library(tidyr)

# Step 1: Sort and index individuals by V1
Qmat_rad2_sorted <- Qmat_rad2 %>% arrange(desc(V1)) %>% mutate(Index = row_number())

# Step 2: Get boundaries
high_V1_cutoff <- max(Qmat_rad2_sorted$Index[Qmat_rad2_sorted$V1 >= 0.95])
low_V1_cutoff  <- min(Qmat_rad2_sorted$Index[Qmat_rad2_sorted$V1 <= 0.05])

# Step 3: Convert to long format
Qmat_rad2_long_sorted <- Qmat_rad2_sorted %>%
  pivot_longer(cols = c(V1, V2), names_to = "Cluster", values_to = "Ancestry") %>%
  mutate(Cluster = recode(Cluster,
                          V1 = "A. sagittata",
                          V2 = "A. nemorensis"))
head(Qmat_rad2_long_sorted)
# Step 4: Plot with custom labels
ggplot(Qmat_rad2_long_sorted, aes(x = factor(Index), y = Ancestry, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  geom_vline(xintercept = high_V1_cutoff + 0.5, linetype = "dashed", color = "black") +
  geom_vline(xintercept = low_V1_cutoff - 0.5, linetype = "dashed", color = "black") +
  annotate("text", x = high_V1_cutoff / 2, y = 1.05, label = "A. sag ancestry proportion > 0.95", size = 3, hjust = 0.5) +
  annotate("text", x = (high_V1_cutoff + low_V1_cutoff)/2, y = 1.05, label = "Admixed", size = 3, hjust = 0.5) +
  annotate("text", x = (low_V1_cutoff + max(Qmat_rad2_rad2_sorted$Index)) / 2, y = 1.05, label = "A. nemo ancestry proportion > 0.95", size = 3, hjust = 0.5) +
  scale_fill_manual(values = c("A. sagittata" = "skyblue", "A. nemorensis" = "tomato")) +
  labs(x = "270 individuals from 2015, 2016, 2023", y = "Ancestry Proportion", fill = "Species") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top"
  )

#save plot  
ggsave("sorted_admixture_plot_338ind_radWGS_4years.png", width = 15, height = 5, dpi = 300)
################################################################################
################ facet wrap by years the sorted q plot #########################
library(dplyr)
library(tidyr)
library(ggplot2)

# 1) order individuals *within each year* by V1 (nemorensis) and index them
Q_byyr <- Qmat_rad2 %>%
  mutate(year = factor(year, levels = c("2015","2016","2023"))) %>%
  group_by(year) %>%
  arrange(desc(V1), .by_group = TRUE) %>%                      # sort per year
  mutate(Index = row_number(),
         hybrid = V1 > 0.05 & V1 < 0.95) %>%                   # your rule
  ungroup()

# 2) per-year boundaries for the dashed lines, + hybrid counts
cuts <- Q_byyr %>%
  group_by(year) %>%
  summarise(
    left  = ifelse(any(V1 >= .95), max(Index[V1 >= .95]), NA_real_),  # last pure-nemo index
    right = ifelse(any(V1 <= .05), min(Index[V1 <= .05]), NA_real_),  # first pure-sag index
    n     = n(),
    hybrids = sum(hybrid),
    .groups = "drop"
  )

# 3) long format for stacked admixture bars; label clusters
Q_long <- Q_byyr %>%
  pivot_longer(c(V1, V2), names_to = "Cluster", values_to = "Ancestry") %>%
  mutate(Cluster = recode(Cluster,
                          V1 = "A. sagittata",
                          V2 = "A. nemorensis"))

# 4) facetted admixture plot (one panel per year)
ggplot(Q_long, aes(Index, Ancestry, fill = Cluster)) +
  geom_col(width = 1) +
  facet_wrap(~ year, ncol = 1, scales = "free_x") +
  # year-specific dashed lines
  geom_vline(data = cuts, aes(xintercept = left + 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  geom_vline(data = cuts, aes(xintercept = right - 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  # per-year hybrid count label, centered between the two lines
  geom_text(data = cuts,
            aes(x = (coalesce(left, 0) + coalesce(right, n)) / 2,
                y = Inf, label = paste("Hybrids:", hybrids)),
            vjust = 1.2, inherit.aes = FALSE) +
  scale_fill_manual(values = c("A. nemorensis" = "tomato",
                               "A. sagittata" = "skyblue")) +
  labs(x = NULL, y = "Ancestry proportion", fill = "Species") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank(),
        legend.position = "top")

#save plot
ggsave("sorted_admixture_by_3years.png", width = 8, height = 6, dpi = 300)
###############################################################################
############### hybrid proportions/percentages ################################
library(dplyr)
getwd()

hyb_summary <- Qmat_rad2 %>%
  mutate(hybrid = V1 > 0.05 & V1 < 0.95) %>%
  filter(year %in% c("2015","2016","2023")) %>%   # keep only the RAD years
  group_by(year) %>%
  summarise(
    n_total  = n(),
    n_hybrid = sum(hybrid),
    pct_hybrid = round(100 * n_hybrid / n_total, 1)
  ) %>%
  arrange(year)

hyb_summary
pct_by_year <- setNames(hyb_summary$pct_hybrid, hyb_summary$year)
pct_by_year

hyb_summary_ci <- hyb_summary %>%
  rowwise() %>%
  mutate(
    ci_low  = round(100 * prop.test(n_hybrid, n_total)$conf.int[1], 1),
    ci_high = round(100 * prop.test(n_hybrid, n_total)$conf.int[2], 1)
  ) %>%
  ungroup()
hyb_summary_ci

prop.test(x = c(15, 22, 43, 9), n = c(50, 84, 136, 60))  # counts of hybrids, totals
prop.trend.test(x = c(15,22,43,9), n = c(50,84,136,60), score = c(2015,2016,2023,2024))


############# adding info from WGS from 2024 ##########################
qmat_2024_wgs <- read.table("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/filter_admixture_rad_only/qmat_2024_WGS.txt", header = T)
colnames(qmat_2024_wgs) <- c("Sample_ID", "V1", "V2" ,"species", "year")

num_hybrids <- qmat_2024_wgs %>% filter(V1 > 0.05 & V1 < 0.95) %>% nrow()

ggplot(qmat_2024_wgs, aes(x = V1)) +
  geom_histogram(binwidth = 0.015, fill = "lightblue", color = "black") +
  
  # New shaded region for hybrids
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = 0, ymax = Inf, 
           alpha = 0.2, fill = "orange") +
  
  # New vertical cutoff lines
  geom_vline(xintercept = c(0.05, 0.95), linetype = "dashed", color = "red") +
  
  # Label number of hybrids
  annotate("text", x = 0.5, y = 12, 
           label = paste("Hybrids:", num_hybrids), 
           size = 4.5, fontface = "bold") +
  
  labs(
    title = "Admixture Distribution with Hybrid Zone (K = 2)",
    x = "q1 (Sagittata ancestry)",
    y = "Number of Individuals (60) in total"
  ) +
  theme_minimal()
################################################################################
######### qmat with all 4 years, but the wgs admixture was done slone and then cbind to this one 
qmat_330_species_years <- read.table("qmat_330_species_years.txt", header = TRUE) 
colnames(qmat_330_species_years)
head(qmat_330_species_years)
table(qmat_330_species_years$year)
table(qmat_330_species_years$species)
table(qmat_330_species_years$year, qmat_330_species_years$species)
summary(qmat_330_species_years)

library(readr); library(dplyr); library(ggplot2)

df <- read_tsv("qmat_330_species_years.txt",
               col_types = cols(.default = col_guess(),
                                Sample_ID = col_character(),
                                year = col_character())) %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")),
         is_hybrid = species_assignment == "hybrid")

# per-year hybrid counts (using your species_assignment)
hyb_counts <- df %>%
  group_by(year) %>% summarise(hybrids = sum(is_hybrid), .groups="drop")

ggplot(df, aes(x = q1)) +
  geom_histogram(binwidth = 0.02, colour = "black", fill = "grey85") +
  # shade 0.05–0.95 “hybrid” window
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = -Inf, ymax = Inf,
           alpha = 0.2, fill = "orange") +
  geom_vline(xintercept = c(0.05, 0.95), linetype = "dashed", colour = "red") +
  # per-year labels
  geom_text(data = hyb_counts,
            aes(x = 0.5, y = Inf, label = paste("Hybrids:", hybrids)),
            vjust = 1.2, inherit.aes = FALSE) +
  facet_wrap(~ year, ncol = 2) +
  labs(title = "Admixture distribution with hybrid window",
       x = "q1 (A. sagittata ancestry)", y = "Individuals") +
  theme_minimal()
#save plot
ggsave("admixture_distribution_with_hybrid_window_4years.png", width = 8, height = 6, dpi = 300)


library(tidyr)

# order individuals *within each year* by q1 (sagittata ancestry)
Q_byyr <- df %>%
  group_by(year) %>%
  arrange(desc(q1), .by_group = TRUE) %>%
  mutate(Index = row_number(),
         hybrid_rule = q1 > 0.05 & q1 < 0.95) %>%
  ungroup()

# dashed-line positions for each year
cuts <- Q_byyr %>%
  group_by(year) %>%
  summarise(
    left  = ifelse(any(q1 >= .95), max(Index[q1 >= .95]), NA_real_), # last pure-sag
    right = ifelse(any(q1 <= .05), min(Index[q1 <= .05]), NA_real_), # first pure-nemo
    n     = n(),
    .groups="drop"
  )

# long format for stacked bars
Q_long <- Q_byyr %>%
  pivot_longer(c(q1, q2), names_to = "Cluster", values_to = "Ancestry") %>%
  mutate(Cluster = recode(Cluster, q1 = "A. sagittata", q2 = "A. nemorensis"))

ggplot(Q_long, aes(Index, Ancestry, fill = Cluster)) +
  geom_col(width = 1) +
  facet_wrap(~ year, ncol = 1, scales = "free_x") +
  geom_vline(data = cuts, aes(xintercept = left + 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  geom_vline(data = cuts, aes(xintercept = right - 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = c("A. nemorensis" = "tomato",
                               "A. sagittata" = "skyblue")) +
  labs(x = NULL, y = "Ancestry proportion", fill = "Species",
       title = "Admixture (K=2) per year") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid = element_blank(), legend.position = "top")
#save plot
ggsave("sorted_admixture_by_4years.png", width = 8, height = 6, dpi = 300)

df <- read_tsv("qmat_330_species_years_threshold95.txt",
               col_types = cols(.default = col_guess(),
                                Sample_ID = col_character(),
                                year = col_character())) %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")),
         is_hybrid = species_assignment == "hybrid")
# counts and 95% CIs by year (binomial score/Wilson CI via prop.test)
hyb_summary <- df %>%
  group_by(year) %>%
  summarise(
    n_total  = n(),
    n_hybrid = sum(species_assignment == "hybrid"),
    pct_hybrid = 100 * n_hybrid / n_total,
    ci_low  = 100 * prop.test(n_hybrid, n_total)$conf.int[1],
    ci_high = 100 * prop.test(n_hybrid, n_total)$conf.int[2],
    .groups="drop"
  )

hyb_summary   # -> table with % and 95% CI per year

# overall test: are proportions equal across years?
overall <- prop.test(hyb_summary$n_hybrid, hyb_summary$n_total)

# pairwise year-by-year comparisons (Holm-adjusted)
pw <- pairwise.prop.test(hyb_summary$n_hybrid, hyb_summary$n_total,
                         p.adjust.method = "holm")

# monotonic trend across 2015–2024 (Cochran–Armitage test)
trend <- prop.trend.test(hyb_summary$n_hybrid, hyb_summary$n_total,
                         score = as.numeric(as.character(hyb_summary$year)))

overall
pw
trend
library(dplyr)
library(ggplot2)
library(scales)

# ensure year order



hyb_summary <- hyb_summary %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")))

p3_bar <- ggplot(hyb_summary, aes(year, pct_hybrid)) +
  geom_col(width = 0.65, fill = "grey80") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.15, linewidth = 0.8) +
  geom_text(aes(y = pct_hybrid + 20, label = sprintf("%d/%d", n_hybrid, n_total)),
            size = 3.2) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     limits = c(0, max(hyb_summary$ci_high) + 10)) +
  labs(x = "Year", y = "% hybrids (95% CI)",
       subtitle = sprintf("overall p = %.3f | trend p = %.3f",
                          overall$p.value, trend$p.value)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())+
  ggtitle("Hybrid proportions per year (threshold 0.95)")
p3_bar
#save plot
ggsave("hybrid_proportions_by_years_test_threshold95.png", width = 8, height = 5, dpi = 300)
###############################################################################
################# change hybrid threshold from 0.95 to 0.98 ###################
###############################################################################
library(readr); library(dplyr); library(tidyr); library(ggplot2); library(scales)

df <- read_tsv("qmat_330_species_years_threshold98.txt",
               col_types = cols(.default = col_guess(),
                                Sample_ID = col_character(),
                                year = col_character())) %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")),
         is_hybrid = species_assignment == "hybrid")

# convenience constants for the 0.98 rule
pure_lo <- 0.02   # 1 - 0.98
pure_hi <- 0.98

hyb_counts <- df %>%
  group_by(year) %>% summarise(hybrids = sum(is_hybrid), .groups="drop")

p1 <- ggplot(df, aes(x = q1)) +
  geom_histogram(binwidth = 0.03, color = "black", fill = "grey85") +
  annotate("rect", xmin = pure_lo, xmax = pure_hi, ymin = -Inf, ymax = Inf,
           alpha = 0.2, fill = "orange") +
  geom_vline(xintercept = c(pure_lo, pure_hi), linetype = "dashed", color = "red") +
  geom_text(data = hyb_counts, aes(x = 0.5, y = Inf, label = paste("Hybrids:", hybrids)),
            vjust = 1.2, inherit.aes = FALSE) +
  facet_wrap(~ year, ncol = 2) +
  labs(title = "Admixture distribution with hybrid window (q1: A. sagittata) using 0.98 threshold",
       x = "q1 (A. sagittata ancestry)", y = "Individuals") +
  theme_minimal()
p1
#save plot
getwd()
ggsave("admixture_distribution_with_hybrid_window_4years_threshold98.png", width = 8, height = 6, dpi = 300)

# order individuals within each year by q1 (sagittata) descending
Q_byyr <- df %>%
  group_by(year) %>%
  arrange(desc(q1), .by_group = TRUE) %>%
  mutate(Index = row_number()) %>%
  ungroup()

# dashed-line cut positions (per year)
cuts <- Q_byyr %>%
  group_by(year) %>%
  summarise(
    left  = ifelse(any(q1 >= pure_hi), max(Index[q1 >= pure_hi]), NA_real_),  # last pure-sag
    right = ifelse(any(q1 <= pure_lo), min(Index[q1 <= pure_lo]), NA_real_),  # first pure-nemo
    n = n(), .groups="drop"
  )

# long format for stacked bars
Q_long <- Q_byyr %>%
  pivot_longer(c(q1, q2), names_to = "Cluster", values_to = "Ancestry") %>%
  mutate(Cluster = recode(Cluster, q1 = "A. sagittata", q2 = "A. nemorensis"))

p2 <- ggplot(Q_long, aes(Index, Ancestry, fill = Cluster)) +
  geom_col(width = 1) +
  facet_wrap(~ year, ncol = 1, scales = "free_x") +
  geom_vline(data = cuts, aes(xintercept = left + 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  geom_vline(data = cuts, aes(xintercept = right - 0.5),
             linetype = "dashed", colour = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = c("A. nemorensis" = "tomato",
                               "A. sagittata" = "skyblue")) +
  labs(title = "Admixture (K=2) per year",
       x = NULL, y = "Ancestry proportion", fill = "Species") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid = element_blank(), legend.position = "top")
p2
#save plot
ggsave("sorted_admixture_by_4years_threshold98.png", width = 8, height = 6, dpi = 300)

hyb_summary <- df %>%
  group_by(year) %>%
  summarise(
    n_total  = n(),
    n_hybrid = sum(species_assignment == "hybrid"),
    pct_hybrid = 100 * n_hybrid / n_total,
    ci_low  = 100 * prop.test(n_hybrid, n_total)$conf.int[1],
    ci_high = 100 * prop.test(n_hybrid, n_total)$conf.int[2],
    .groups="drop"
  ) %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")))

overall <- prop.test(hyb_summary$n_hybrid, hyb_summary$n_total)
trend   <- prop.trend.test(hyb_summary$n_hybrid, hyb_summary$n_total,
                           score = as.numeric(as.character(hyb_summary$year)))
pairwise <- pairwise.prop.test(hyb_summary$n_hybrid, hyb_summary$n_total,
                               p.adjust.method = "holm")

# Plot: points + error bars (+ counts)
p3 <- ggplot(hyb_summary, aes(x = year, y = pct_hybrid)) +
  geom_linerange(aes(ymin = ci_low, ymax = ci_high), linewidth = 0.9) +
  geom_point(size = 3) +
  geom_text(aes(y = ci_high + 3, label = sprintf("%d/%d", n_hybrid, n_total)),
            size = 3.1) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     limits = c(0, max(hyb_summary$ci_high) + 8)) +
  labs(x = "Year", y = "% hybrids (95% CI)",
       subtitle = sprintf("overall p = %.3f | trend p = %.3f",
                          overall$p.value, trend$p.value)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
p3

library(ggplot2); library(scales); library(dplyr)

hyb_summary <- hyb_summary %>%
  mutate(year = factor(year, levels = c("2015","2016","2023","2024")))

p3_bar <- ggplot(hyb_summary, aes(year, pct_hybrid)) +
  geom_col(width = 0.65, fill = "grey80") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.15, linewidth = 0.8) +
  geom_text(aes(y = pct_hybrid + 20, label = sprintf("%d/%d", n_hybrid, n_total)),
            size = 3.2) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     limits = c(0, max(hyb_summary$ci_high) + 10)) +
  labs(x = "Year", y = "% hybrids (95% CI)",
       subtitle = sprintf("overall p = %.3f | trend p = %.3f",
                          overall$p.value, trend$p.value)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  ggtitle("Hybrid proportions per year (threshold 0.98)")
p3_bar
#save plot
getwd()
ggsave("hybrid_proportions_by_years_test_threshold98.png", width = 8, height = 5, dpi = 300)

# inspect results tables if you want
hyb_summary
overall
pairwise
trend
###############################################################################
# aggregated counts per year
glm_fit <- glm(cbind(n_hybrid, n_total - n_hybrid) ~ factor(year),
               family = binomial, data = hyb_summary)
anova(glm_fit, test = "Chisq")         # overall difference (same logic as prop.test)

glm_trend <- glm(cbind(n_hybrid, n_total - n_hybrid) ~ as.numeric(as.character(year)),
                 family = binomial, data = hyb_summary)
anova(glm_trend, test = "Chisq")       # linear trend (same logic as trend test)

