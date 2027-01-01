# 1) Load libraries
library(dplyr)
library(ggplot2)
library(ggsci)  # For color palettes
library(ggpubr)  # For additional ggplot functionalities
library(ggthemes)  # For additional themes and scales

# 2) Set working directory

setwd("data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/filter_for_admixture_pca/")
# 2) Read the PCA results
pca <- read.table("minQ30_NOindels_10meanDP60_5DP200_maf05_miss70_152_samples.eigenvec", 
                  col.names = c("FID","IID", paste0("PC",1:20)))
# You can adjust the number 20 if you computed fewer/more PCs.

# 3) Read eigenvalues to compute % variance explained
eigs <- scan("minQ30_NOindels_10meanDP60_5DP200_maf05_miss70_152_samples.eigenval")
var_explained <- round(eigs / sum(eigs) * 100, 1)  # percentages

# 4) Read your metadata (assuming it has columns Sample_ID and group)
metadata <- read.table("data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/popmap_year_152.txt", header=F, sep="\t", stringsAsFactors=FALSE)
colnames(metadata) <- c("Sample_ID", "pop", "year")
metadata$year <- as.factor(metadata$year)  # Convert year to factor if needed
# 5) Merge PCA with metadata by sample ID (IID)
pca_df <- pca %>%
  inner_join(metadata, by = c("IID" = "Sample_ID"))
head(pca_df)
# 6) Plot PC1 vs PC2


# ensure pop is a factor and grab its levels
pca_df$pop <- factor(pca_df$pop)
pop_levels <- levels(pca_df$pop)

# assign pch codes 0:9 to those 10 levels
pop_shapes <- setNames(10:20, pop_levels)

# your custom year colors

year_cols <- c(
  "2015" = "#E4A0F7",
  "2016" = "darkviolet",
  "2023" = "#311432",
  "2024" = "cyan"
)
ggplot(pca_df, aes(x = PC1, y = PC2, color = year, shape = pop)) +
  geom_point(size = 3, alpha = 0.5) +
  scale_color_manual(values = year_cols) +
  scale_shape_manual(values = pop_shapes) +
  labs(
    x     = paste0("PC1 (", var_explained[1], "%)"),
    y     = paste0("PC2 (", var_explained[2], "%)"),
    color = "Year",
    shape = "Population",
    title = "PCA of filtered, LD-pruned SNPs"
  ) +
  theme_minimal() +
  theme(
    legend.position  = "right",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )
library(dplyr)
library(ggplot2)

# 1. Ensure factors are ordered
pca_df$year <- factor(pca_df$year, levels = c("2015","2016","2023","2024"))
pca_df$pop  <- factor(pca_df$pop)

# 2. Define your palettes
year_cols <- c(
  "2015" = "#E4A0F7",
  "2016" = "darkviolet",
  "2023" = "#311432",
  "2024" = "cyan"
)

# pick 10 distinct pch codes for your 10 populations
pop_shapes <- setNames(
  c(10:20),        # or any other vector of length 10
  levels(pca_df$pop)
)

# 3. Cumulative loop
years <- levels(pca_df$year)
for(i in seq_along(years)) {
  yrs    <- years[1:i]
  sub_df <- filter(pca_df, year %in% yrs)
  
  p <- ggplot(sub_df, aes(x = PC1, y = PC2, color = year, shape = pop)) +
    geom_point(size = 4, alpha = 0.6) +
    scale_color_manual(values = year_cols) +
    scale_shape_manual(values = pop_shapes) +
    labs(
      x     = paste0("PC1 (", var_explained[1], "%)"),
      y     = paste0("PC2 (", var_explained[2], "%)"),
      color = "Year",
      shape = "Population",
      title = paste("PCA: Years", paste(yrs, collapse = " & "))
    ) +
    theme_minimal() +
    theme(
      legend.position  = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 4. Save each as its own SVG
  fn <- paste0("PCA_years_", paste(yrs, collapse="_"), ".svg")
  svg(fn, width = 10, height = 6)
  print(p)
  dev.off()
}



# 7) Run SNMF for admixture analysis
library(SNMF)
library(LEA)

# Point at the pruned VCF (must be uncompressed .vcf, not .vcf.gz)
vcf   <- "data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/filter_for_admixture_pca/minQ30_NOindels_10meanDP60_5DP200_maf05_miss70_152_samples_pruned.vcf"

# Run snmf: K=2, alpha=10, 200 repetitions
project <- snmf(
  vcf,
  K           = 2,
  alpha       = 10,
  repetitions = 200,
  entropy     = TRUE,
  project     = "new"
)

# Pick the best replicate
ce   <- cross.entropy(project, K = 2)
best <- which.min(ce)
cat("Best replicate:", best, "CE =", ce[best], "\n")

# Extract the Q‐matrix and save
Qmat <- Q(project, K = 2, run = best)
write.table(
  Qmat,
  file      = "snmf_K2_alpha10_200reps_bestQ.txt",
  sep       = "\t",
  quote     = FALSE,
  col.names = c("q1","q2"),
  row.names = TRUE
)
# Save the cross-entropy values
write.table(
  ce,
  file      = "snmf_K2_alpha10_200reps_CE.txt",
  sep       = "\t",
  quote     = FALSE,
  col.names = c("CrossEntropy"),
  row.names = TRUE
)

######################### alpha 100 #########################
# Run snmf: K=2, alpha=100, 200 repetitions

project_100 <- snmf(
  vcf,
  K           = 2,
  alpha       = 100,
  repetitions = 200,
  entropy     = TRUE,
  project     = "new"
)

# Pick the best replicate
ce   <- cross.entropy(project_100, K = 2)
best <- which.min(ce)
cat("Best replicate:", best, "CE =", ce[best], "\n")

# Extract the Q‐matrix and save
Qmat <- Q(project_100, K = 2, run = best)
write.table(
  Qmat,
  file      = "snmf_K2_alpha100_200reps_bestQ.txt",
  sep       = "\t",
  quote     = FALSE,
  col.names = c("q1","q2"),
  row.names = TRUE
)
# Save the cross-entropy values
write.table(
  ce,
  file      = "snmf_K2_alpha100_200reps_CE.txt",
  sep       = "\t",
  quote     = FALSE,
  col.names = c("CrossEntropy"),
  row.names = TRUE
)
# 8) Plot the admixture results
library(ggplot2)
# Read the Q-matrix

Qmat <- read.table("snmf_K2_alpha10_200reps_bestQ.txt", header = TRUE, row.names = 1)
#get the sample names from sample_name_vcf.txt
sample_names <- read.table("data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/filter_for_admixture_pca/sample_name_vcf.txt", header = FALSE, stringsAsFactors = FALSE)
library(dplyr)
library(tibble)
# Merge Q-matrix with sample names, add Sample_ID column
Qmat <- Qmat %>%
  rownames_to_column("Sample_ID") %>%
  inner_join(sample_names, by = c("Sample_ID" = "V1")) %>%
  select(Sample_ID, q1, q2)

library(ggplot2)
library(dplyr)
library(tidyr)
#save Qmat
write.table(Qmat, file = "Qmat_with_152sample_names.txt", sep = "\t", quote = FALSE, row.names = FALSE)
summary(Qmat)


#### plot distribution of q1 with hybrid zone
num_hybrids <- Qmat %>% filter(q1 > 0.05 & q1 < 0.95) %>% nrow()

library(ggplot2)

ggplot(Qmat, aes(x = q1)) +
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
    y = "Number of Individuals"
  ) +
  theme_minimal()

#save plot
ggsave("admixture_distribution_with_hybrid_zone_shaded_95cutoff.png", width = 8, height = 4, dpi = 300)
# Reshape to long format for ggplot
Qmat_long <- Qmat %>%
  pivot_longer(cols = c(q1, q2), names_to = "Cluster", values_to = "Ancestry")

# Add index to order individuals
Qmat_long <- Qmat_long %>%
  group_by(Sample_ID) %>%
  mutate(Index = cur_group_id()) %>%
  ungroup()

# Define cluster colors (red for q1, blue for q2)
cluster_colors <- c("q1" = "skyblue", "q2" = "tomato")

# Plot
ggplot(Qmat_long, aes(x = factor(Index), y = Ancestry, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  scale_fill_manual(values = cluster_colors) +
  labs(x = "Individuals", y = "Ancestry Proportion", fill = "Cluster") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top"
  )
################ sorted Q 

library(ggplot2)
library(dplyr)
library(tidyr)

# Step 1: Sort and index individuals by q1
Qmat_sorted <- Qmat %>% arrange(desc(q1)) %>% mutate(Index = row_number())

# Step 2: Get boundaries
high_q1_cutoff <- max(Qmat_sorted$Index[Qmat_sorted$q1 >= 0.95])
low_q1_cutoff  <- min(Qmat_sorted$Index[Qmat_sorted$q1 <= 0.05])

# Step 3: Convert to long format
Qmat_long_sorted <- Qmat_sorted %>%
  pivot_longer(cols = c(q1, q2), names_to = "Cluster", values_to = "Ancestry") %>%
  mutate(Cluster = recode(Cluster,
                          q1 = "A. sagittata",
                          q2 = "A. nemorensis"))

# Step 4: Plot with custom labels
ggplot(Qmat_long_sorted, aes(x = factor(Index), y = Ancestry, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  geom_vline(xintercept = high_q1_cutoff + 0.5, linetype = "dashed", color = "black") +
  geom_vline(xintercept = low_q1_cutoff - 0.5, linetype = "dashed", color = "black") +
  annotate("text", x = high_q1_cutoff / 2, y = 1.05, label = "A. sag ancestry proportion > 0.95", size = 3, hjust = 0.5) +
  annotate("text", x = (high_q1_cutoff + low_q1_cutoff)/2, y = 1.05, label = "Admixed", size = 3, hjust = 0.5) +
  annotate("text", x = (low_q1_cutoff + max(Qmat_sorted$Index)) / 2, y = 1.05, label = "A. nemo ancesty proportion > 0.95", size = 3, hjust = 0.5) +
  scale_fill_manual(values = c("A. sagittata" = "skyblue", "A. nemorensis" = "tomato")) +
  labs(x = "152 individuals", y = "Ancestry Proportion", fill = "Species") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top"
  )

#save plot  
ggsave("sorted_admixture_plot_152ind_WGS.png", width = 15, height = 5, dpi = 300)
#save plot as svg
ggsave("sorted_admixture_plot_152ind_WGS.svg", width = 15, height = 5, dpi = 300)

################################################################################
qmat_years_species <- read.table("data/WGS_data/processed_data_masked_genome/gatk/genotypegvcfs_with_new_samples_2024/filter_for_admixture_pca/Qmat_species_assignment.txt", header = TRUE, row.names = 1)
# Read the Q-matrix with species assignment
colnames(qmat_years_species)
qmat_2024 <- subset(qmat_years_species, year == "2024")
