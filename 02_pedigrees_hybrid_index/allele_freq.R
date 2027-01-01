setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs")

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(zoo)   # for optional smoothing

# 1) Load the table
af <- read_tsv("allele_freq_by_year_and_deltas.tsv", col_types = cols())

# 2) Order chromosomes and compute cumulative genomic positions
#    This works whether CHROM are "1..8" or "Chr1..Chr8".
af <- af %>%
  mutate(CHROM_fac = suppressWarnings(as.numeric(gsub("[^0-9]+", "", CHROM))),
         CHROM_fac = ifelse(is.na(CHROM_fac), as.numeric(factor(CHROM, levels = unique(CHROM))), CHROM_fac)) %>%
  arrange(CHROM_fac, POS)

chr_len <- af %>%
  group_by(CHROM, CHROM_fac) %>%
  summarise(chr_len = max(POS), .groups = "drop") %>%
  arrange(CHROM_fac) %>%
  mutate(offset = lag(cumsum(chr_len), default = 0),
         mid = offset + chr_len/2)

af <- af %>%
  left_join(chr_len %>% select(CHROM, offset), by = "CHROM") %>%
  mutate(genomic_pos = POS + offset)

# 3) Long format (years)
af_long <- af %>%
  select(CHROM, genomic_pos, p2015, p2016, p2023, p2024) %>%
  pivot_longer(cols = starts_with("p20"),
               names_to = "year", values_to = "p") %>%
  mutate(year = factor(year, levels = c("p2015","p2016","p2023","p2024"),
                       labels = c("2015","2016","2023","2024")))

# Optional smoothing to make lines less jagged
k <- 201  # window in SNPs; increase if still noisy
af_long <- af_long %>%
  group_by(year) %>%
  arrange(genomic_pos, .by_group = TRUE) %>%
  mutate(p_smooth = rollmean(p, k = k, fill = NA, align = "center")) %>%
  ungroup()

# 4) Plot (Manhattan-style single x-axis)
ggplot(af_long, aes(genomic_pos, p_smooth, colour = year, group = year)) +
  geom_line(linewidth = 0.3, alpha = 0.95, na.rm = TRUE) +
  geom_vline(xintercept = (chr_len$offset)[-1], linewidth = 0.2, alpha = 0.4) +
  scale_x_continuous(breaks = chr_len$mid, labels = chr_len$CHROM, expand = c(0.002, 0)) +
  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Chromosome", y = "ALT allele frequency", colour = "Year") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "top")+
  facet_wrap(~CHROM, scales = "free_y") 

library(ggplot2)
##### or facet wrap by CHROM
ggplot(af_long, aes(genomic_pos, p_smooth, colour = year, group = year)) +
  geom_line(linewidth = 0.3, alpha = 0.95, na.rm = TRUE) +
  facet_wrap(~ CHROM, ncol = 4, scales = "free_x") +  # <- key line
  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Position (bp)", y = "Sag allele frequency", colour = "Year") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "top")
#####

# Pick the delta you want; here are three ready-made choices:
af_delta <- af %>%
  transmute(CHROM, genomic_pos,
            d23_15 = d23_15,
            d24_15 = d24_15,
            d23_16 = d23_16
            ) %>%
  pivot_longer(cols = everything() & !c(CHROM, genomic_pos),
               names_to = "contrast", values_to = "dp")

# optional smoothing
k <- 201
af_delta <- af_delta %>%
  group_by(contrast) %>%
  arrange(genomic_pos, .by_group = TRUE) %>%
  mutate(dp_smooth = rollmean(dp, k = k, fill = NA, align = "center")) %>%
  ungroup()

ggplot(af_delta, aes(genomic_pos, dp_smooth, colour = contrast)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(linewidth = 0.3, alpha = 0.95, na.rm = TRUE) +
  geom_vline(xintercept = (chr_len$offset)[-1], linewidth = 0.2, alpha = 0.4) +
  scale_x_continuous(breaks = chr_len$mid, labels = chr_len$CHROM, expand = c(0.002, 0)) +
  labs(x = "Chromosome", y = expression(Delta*p),
       colour = "Contrast") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "top")
###############################################################################
######### ALLELE FREQ DIFF USING 98 THRESHOLD #################################
###############################################################################

library(readr); library(dplyr); library(tidyr); library(ggplot2); library(zoo)
setwd("data/radseq_data/processed_data_ref_genome_feb2025/bcftools_snp_calling/filtered_vcfs/allele_freq_330_per_year")

library(readr); library(dplyr); library(tidyr); library(ggplot2); library(zoo)

df <- readr::read_tsv(
  "ALT_by_species_year.tsv",
  col_types = readr::cols(
    CHROM   = readr::col_character(),
    POS     = readr::col_double(),
    species = readr::col_factor(levels = c("nemorensis","sagittata","hybrid")),
    year    = readr::col_factor(levels = c("2015","2016","2023","2024")),
    p_alt   = readr::col_double()
  )
)

# compute cumulative genomic positions for a single across-genome x-axis
chr_len <- df %>%
  group_by(CHROM) %>% summarise(chr_len = max(POS), .groups="drop") %>%
  arrange(suppressWarnings(as.numeric(CHROM)), CHROM) %>%
  mutate(offset = lag(cumsum(chr_len), default = 0),
         mid = offset + chr_len/2)

df2 <- df %>%
  left_join(chr_len, by = "CHROM") %>%
  mutate(genomic_pos = POS + offset)

# optional smoothing (rolling mean over k SNPs) to reduce jaggedness
k <- 201
df2 <- df2 %>%
  arrange(species, year, genomic_pos) %>%
  group_by(species, year) %>%
  mutate(p_smooth = rollmean(p_alt, k = k, fill = NA, align = "center")) %>%
  ungroup()

# plot: one facet per species, four coloured lines (years)
ggplot(df2, aes(x = genomic_pos, y = p_smooth, colour = year, group = year)) +
  geom_line(linewidth = 0.3, na.rm = TRUE) +
  geom_vline(xintercept = chr_len$offset[-1], linewidth = 0.2, alpha = 0.4) +
  scale_x_continuous(breaks = chr_len$mid, labels = chr_len$CHROM, expand = c(0.002,0)) +
  scale_y_continuous(limits = c(0,1)) +
  facet_wrap(~ species, ncol = 1) +
  labs(x = "Chromosome", y = "ALT allele frequency", colour = "Year",
       title = "Genome-wide ALT allele frequency by species (hybrids: 0.98 threshold) and year") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "top")

#save plot
ggsave("allele_freq_by_species_and_year_threshold 0.98.png", width = 9, height = 6, units = "in", dpi = 300)

# choose k to approximate a W-bp window (per species/year, per chr)
library(dplyr)

# 1) collapse to unique genomic positions
pos_unique <- df %>% distinct(CHROM, POS)

# 2) median gap per chromosome, then overall median (ignore single-SNP chroms)
gap_chr <- pos_unique %>%
  arrange(CHROM, POS) %>%
  group_by(CHROM) %>%
  summarise(med_gap_chr = median(diff(POS)), .groups = "drop")

med_gap <- median(gap_chr$med_gap_chr[gap_chr$med_gap_chr > 0], na.rm = TRUE)

# 3) choose an odd k that approximates a W-bp window
W <- 250000  # 250 kb
k <- max(3, 2 * floor((W / med_gap) / 2) + 1)
k
summary(gap_chr$med_gap_chr)
sum(gap_chr$med_gap_chr == 0 | is.na(gap_chr$med_gap_chr))  # chromosomes with no/duplicate gaps


library(dplyr); library(ggplot2); library(readr)

win <- 25000  # 25 kb windows; change to 50k/100k as you like

binned <- df %>%
  mutate(bin = floor(POS / win)) %>%
  group_by(species, year, CHROM, bin) %>%
  summarise(p_alt = mean(p_alt), bin_pos = bin*win + win/2, .groups="drop")

# build cumulative genome axis (as you did before)
chr_len <- binned %>%
  group_by(CHROM) %>% summarise(chr_len = max(bin_pos), .groups="drop") %>%
  arrange(suppressWarnings(as.numeric(CHROM)), CHROM) %>%
  mutate(offset = lag(cumsum(chr_len), default = 0), mid = offset + chr_len/2)

binned2 <- binned %>% left_join(chr_len, by="CHROM") %>%
  mutate(genomic_pos = bin_pos + offset)

ggplot(binned2, aes(genomic_pos, p_alt, colour = year, group = year)) +
  geom_line(linewidth = 0.5) +
  geom_vline(xintercept = chr_len$offset[-1], linewidth = 0.2, alpha = 0.4) +
  scale_x_continuous(breaks = chr_len$mid, labels = chr_len$CHROM, expand = c(0.002,0)) +
  scale_y_continuous(limits = c(0,1)) +
  facet_wrap(~ species, ncol = 1) +
  labs(x = "Chromosome", y = "ALT allele frequency (window mean)", colour = "Year")
