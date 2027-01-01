library(vcfR)
library(poppr)
library(adegenet)
library(data.table)

F3_DIR <- paste0(
  "data/F3_genotypes/",
  "filter_diagonistic_snps_sagNm_CE/intersect_F3_SgNm_CE/",
  "Noisymputer/all_chr_80pc_f3_nat.hyb/NoisymputerResults/",
  "sig_snp_hc_clust_bootstrap"
)
ANALYSIS_DIR <- "data/hybrid_analysis"

vcf_path      <- file.path(F3_DIR, "all_GT.vcf.gz")
survivors_path <- file.path(F3_DIR, "survivors.txt")
nonsurv_path   <- file.path(F3_DIR, "non-survivors.txt")
windows_path   <- file.path(F3_DIR, "significant_windows_bonferroni.tsv")
rds_path       <- file.path(ANALYSIS_DIR, "precomputed.rds")

# ── 1. Read VCF ───────────────────────────────────────────────────────────────
cat(format(Sys.time()), "Reading VCF...\n")
vcf <- read.vcfR(vcf_path, verbose = FALSE)
cat("  SNPs:", nrow(vcf@fix), "| Samples:", ncol(vcf@gt) - 1, "\n")

# ── 2. Subset to survival-associated windows ──────────────────────────────────
cat(format(Sys.time()), "Subsetting to significant windows...\n")
windows <- fread(windows_path)
windows <- windows[, .(CHROM = as.character(CHROM),
                        START = as.integer(START),
                        END   = as.integer(END))]
setkey(windows, CHROM, START, END)

snp <- data.table(CHROM = as.character(getCHROM(vcf)),
                  START = as.integer(getPOS(vcf)),
                  END   = as.integer(getPOS(vcf)),
                  idx   = seq_len(nrow(vcf@fix)))
hits      <- foverlaps(snp, windows, type = "within", nomatch = NULL)
in_window <- snp$idx %in% unique(hits$idx)

vcf_sign_windows <- vcf[in_window, ]
cat("  SNPs in survival windows:", nrow(vcf_sign_windows@fix), "\n")

# ── 3. Convert to genind ──────────────────────────────────────────────────────
cat(format(Sys.time()), "Converting to genind...\n")
genind_full <- vcfR2genind(vcf)
genind_win  <- vcfR2genind(vcf_sign_windows)
rm(vcf, vcf_sign_windows); gc()

# ── 4. Sample groups ──────────────────────────────────────────────────────────
ids           <- indNames(genind_full)
survivors     <- intersect(readLines(survivors_path), ids)
non_survivors <- intersect(readLines(nonsurv_path),   ids)
survivors     <- survivors[nzchar(survivors)]
non_survivors <- non_survivors[nzchar(non_survivors)]

cat("  Survivors:", length(survivors),
    "| Non-survivors:", length(non_survivors), "\n")

# ── 5. Distance matrices ──────────────────────────────────────────────────────
cat(format(Sys.time()), "Computing Prevosti distance — full genome...\n")
D_prev_full <- as.matrix(diss.dist(genind_full, percent = TRUE))
cat(format(Sys.time()), "Computing Prevosti distance — survival windows...\n")
D_prev_win  <- as.matrix(diss.dist(genind_win,  percent = TRUE))

# ── 6. Save ───────────────────────────────────────────────────────────────────
cat(format(Sys.time()), "Saving to", rds_path, "...\n")
saveRDS(
  list(D_prev_full   = D_prev_full,
       D_prev_win    = D_prev_win,
       survivors     = survivors,
       non_survivors = non_survivors,
       in_window     = in_window),
  rds_path
)
cat(format(Sys.time()), "Done.\n")
