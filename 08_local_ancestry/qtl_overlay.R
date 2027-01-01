## =============================================================================
## qtl_overlay.R
##
## Question: the greenhouse QTL mapping (the greenhouse F2 QTL map) found 58 regions
## of the genome that control traits in a controlled cross. Field GEMMA
## scan found real hits only for bolting order and rosette diameter. We also
## have whole-genome sequencing of 141 wild Rhine hybrids. This script asks:
## in those wild hybrids, are the QTL regions kept (retained as A. sagittata
## DNA) more than the rest of the genome would predict? If yes, that is a sign
## that natural selection favours those regions outside the greenhouse too.
##
## Single R script, base R + data.table + ggplot2 only. Comments before each
## block explain *what* it does and *why*, written for someone who has not
## seen this analysis before.
## =============================================================================

library(data.table)   # fast reading, joining and windowing of large genotype tables
library(ggplot2)       # plotting

## ---- 1. Input files ---------------------------------------------------------

qtl_path <- "data/greenhouse_F2_QTL_peaks.tsv"

vcf_path <- paste0(
  "data/WGS_data/processed_data_masked_genome/",
  "gatk/genotypegvcfs_all_wgs_samples/combinechrom_all_wgs_samples_flagged_variants_PASS.vcf.gz"
)

# Field GEMMA output, the two traits with real hits (bolting order = trait1,
# rosette diameter = Diam_mm = trait4 -- confirmed from her own
# GWAS_Summary_sigSNPs.csv, which lists exactly these two traits as having
# Bonferroni/FDR-significant SNPs).
gemma_dir    <- paste0(
  "data/B4_GWAS_data (1)/B4_GWAS_data/",
  "results/GWAS_raw_results"
)
gemma_bolt_path <- file.path(gemma_dir, "trait1_GWAS.assoc.txt")
gemma_diam_path <- file.path(gemma_dir, "trait4_GWAS.assoc.txt")

# Reuse the exact same reference-individual definition as gwas_local_ancestry.qmd,
# so this analysis and that one can't disagree about who is "pure" of each species.
ancestry_dir  <- "data/hybrid_survivor_analysis"
pure_sag_path <- file.path(ancestry_dir, "pure_sag_ids.txt")
keep_path     <- file.path(ancestry_dir, "keep_samples_ancestry.txt")  # the 141 Rhine WGS individuals

out_dir <- "data/hybrid_survivor_analysis/qtl_overlay"
dir.create(out_dir, showWarnings = FALSE)

# Per instructions: if an input is missing, stop and say so. Do not substitute
# a different file and do not recompute someone else's analysis.
for (f in c(qtl_path, vcf_path, gemma_bolt_path, gemma_diam_path, pure_sag_path, keep_path)) {
  if (!file.exists(f)) stop("Expected input file not found:\n  ", f)
}

## ---- 2. Constants reused from gwas_local_ancestry.qmd -----------------------

# An ancestry-informative marker (AIM) is a SNP where the two parental species
# reliably carry different alleles. min_delta is how different their allele
# frequencies must be (in the pure reference individuals) for a site to count.
# Keeping this identical to gwas_local_ancestry.qmd on purpose -- one AIM
# definition for both analyses in the paper.
min_delta <- 0.6

pure_nem <- c("N32", "N61")               # 2 pure A. nemorensis references (same as gwas_local_ancestry.qmd)
pure_sag <- readLines(pure_sag_path)      # pure A. sagittata references (same file as gwas_local_ancestry.qmd)
pure_sag <- pure_sag[nzchar(pure_sag)]

window_size    <- 100000   # 100 kb sliding windows across the whole genome
min_aims       <- 10       # drop a window if it has fewer AIMs than this -- too few markers to trust
n_perm         <- 10000    # permutations for the circular-shift test

## ---- 3. Chromosome lengths, read straight from the VCF header --------------

# We need the length of every chromosome to (a) build one genome-wide x-axis
# that all three tracks share, and (b) know where each chromosome "wraps
# around" for the circular-shift test in step 8.
contig_lines <- system(paste("bcftools view -h", shQuote(vcf_path), "| grep '^##contig'"),
                        intern = TRUE)
chrom_len <- data.table(
  chrom  = as.integer(sub(".*ID=([^,]+),.*", "\\1", contig_lines)),
  length = as.numeric(sub(".*length=([0-9]+).*", "\\1", contig_lines))
)[order(chrom)]
# chrom is kept as a plain integer here (not character) so it matches the
# chrom column type in every other table (aims, hybrid genotypes, QTL table,
# GEMMA output all read chromosome numbers as integers) -- otherwise later
# joins on chrom silently fail to match.

# Cumulative offset per chromosome, used to turn (chrom, position) into one
# genome-wide number, and back again.
chrom_len[, offset := cumsum(shift(length, fill = 0))]
genome_length <- sum(chrom_len$length)

to_genome_pos <- function(chrom, pos) {
  chrom_len$offset[match(as.integer(chrom), chrom_len$chrom)] + pos
}
# The inverse of the function above: given a genome-wide position, which
# chromosome is it on, and what is the position within that chromosome? This
# is needed in step 13 to read off a window's ancestry-excess value after
# circularly shifting a QTL position around the whole genome.
from_genome_pos <- function(gpos) {
  chrom_idx <- findInterval(gpos, chrom_len$offset)
  data.table(chrom = chrom_len$chrom[chrom_idx],
             pos   = gpos - chrom_len$offset[chrom_idx])
}

## ---- 4. Find ancestry-informative markers (AIMs), genome-wide --------------

# Why we need this at all: at an AIM, the number of A. sagittata alleles an
# individual carries (0, 1 or 2) directly tells us its ancestry at that base
# pair. We can only estimate local ancestry at positions where the two
# species actually differ.
#
# This step reads every biallelic, PASS-filtered SNP in the VCF for just the
# 12 reference individuals (2 nemorensis + 10 sagittata), works out each
# site's allele frequency in each species, and keeps only sites where that
# frequency differs by at least min_delta. It also records, for each AIM,
# whether the sagittata allele is the REF or the ALT allele at that position
# (the "flip" column) -- this is needed to turn raw genotype dosage into
# sagittata dosage.
aim_path <- file.path(out_dir, "aim_sites.tsv")

if (!file.exists(aim_path)) {
  cat("Finding ancestry-informative markers genome-wide (one-off, a few minutes)...\n")
  refs <- paste(c(pure_nem, pure_sag), collapse = ",")
  # awk step: for each site, average the genotype dosage separately across the
  # nemorensis columns and the sagittata columns, then keep the site only if
  # those two averages differ by at least min_delta.
  awk_prog <- '
    { chrom=$1; pos=$2
      nem_sum=0; nem_n=0
      for(i=3;i<=%d;i++){ gt=$i; gsub(/\\|/,"/",gt)
        if(gt=="0/0"){nem_n++} else if(gt=="0/1"||gt=="1/0"){nem_sum+=1;nem_n++}
        else if(gt=="1/1"){nem_sum+=2;nem_n++} }
      sag_sum=0; sag_n=0
      for(i=%d;i<=NF;i++){ gt=$i; gsub(/\\|/,"/",gt)
        if(gt=="0/0"){sag_n++} else if(gt=="0/1"||gt=="1/0"){sag_sum+=1;sag_n++}
        else if(gt=="1/1"){sag_sum+=2;sag_n++} }
      if(nem_n==0||sag_n==0) next
      p_nem=nem_sum/(2*nem_n); p_sag=sag_sum/(2*sag_n); delta=p_nem-p_sag
      d=(delta<0)?-delta:delta
      if(d>=%f){ flip=(delta>0)?1:0; print chrom"\\t"pos"\\t"flip }
    }'
  awk_prog <- sprintf(awk_prog, 2 + length(pure_nem), 3 + length(pure_nem), min_delta)

  cmd <- sprintf(
    "bcftools query -s %s -i 'TYPE=\"snp\" && N_ALT=1 && FILTER=\"PASS\"' -f '%%CHROM\\t%%POS[\\t%%GT]\\n' %s | awk -F'\\t' '%s' > %s",
    shQuote(refs), shQuote(vcf_path), awk_prog, shQuote(aim_path)
  )
  status <- system(cmd)
  if (status != 0 || !file.exists(aim_path)) stop("AIM discovery (bcftools/awk) failed.")
}

aims <- fread(aim_path, col.names = c("chrom", "pos", "flip"))
cat("AIMs found genome-wide:", nrow(aims), "\n")

## ---- 5. Get every Rhine hybrid's genotype at every AIM ----------------------

# Same idea as step 4, but now for the 141 natural hybrids instead of the 12
# references, and only at the AIM positions we already found (so this pass is
# restricted to ~500k sites instead of scanning for AIMs again).
dosage_path <- file.path(out_dir, "hybrid_dosage.tsv.gz")
aim_pos_path <- file.path(out_dir, "aim_positions.tsv")

if (!file.exists(dosage_path)) {
  cat("Extracting AIM genotypes for the 141 Rhine hybrids (one-off, several minutes)...\n")
  fwrite(aims[, .(chrom, pos)], aim_pos_path, sep = "\t", col.names = FALSE)
  awk_prog <- '{ out=$1"\\t"$2
      for(i=3;i<=NF;i++){ gt=$i; gsub(/\\|/,"/",gt)
        if(gt=="0/0") d=0; else if(gt=="0/1"||gt=="1/0") d=1
        else if(gt=="1/1") d=2; else d="NA"
        out=out"\\t"d }
      print out }'
  cmd <- sprintf(
    "bcftools query -T %s -S %s -i 'TYPE=\"snp\" && N_ALT=1 && FILTER=\"PASS\"' -f '%%CHROM\\t%%POS[\\t%%GT]\\n' %s | awk -F'\\t' '%s' | gzip > %s",
    shQuote(aim_pos_path), shQuote(keep_path), shQuote(vcf_path), awk_prog, shQuote(dosage_path)
  )
  status <- system(cmd)
  if (status != 0 || !file.exists(dosage_path)) stop("AIM genotype extraction (bcftools/awk) failed.")
}

hybrid_ids <- readLines(keep_path)
hybrid_ids <- hybrid_ids[nzchar(hybrid_ids)]
dosage <- fread(dosage_path, header = FALSE, col.names = c("chrom", "pos", hybrid_ids))
cat("Rhine hybrids loaded:", length(hybrid_ids), "\n")

## ---- 6. Turn raw genotype dosage into sagittata ancestry --------------------

# dosage currently counts ALT alleles (0/1/2). At a site where nemorensis
# happens to carry the ALT allele (flip == 1), the sagittata allele is
# actually the REF allele, so we have to flip the count: sagittata dosage =
# 2 - ALT dosage. This step does that flip and converts the wide table
# (one column per individual) into one row per individual-per-AIM, which is
# the shape we need for the windowing step next.
dosage <- merge(dosage, aims, by = c("chrom", "pos"))

long <- melt(dosage, id.vars = c("chrom", "pos", "flip"),
             variable.name = "sample", value.name = "dosage", variable.factor = FALSE)
long[, dosage := as.numeric(dosage)]
long[flip == 1, dosage := 2 - dosage]
long[, sag_ancestry := dosage / 2]   # 0 = no sagittata allele here, 1 = both alleles sagittata
long <- long[!is.na(sag_ancestry)]

## ---- 7. Each individual's genome-wide sagittata ancestry --------------------

# This is each hybrid's overall "how backcrossed are you" number -- the
# average sagittata ancestry across every AIM in the genome, ignoring
# position. We need this so we can ask a fair question in step 9: not "does
# this hybrid carry sagittata DNA at the QTL windows" (which just re-measures
# how backcrossed it is) but "does it carry MORE sagittata DNA at the QTL
# windows than its own overall backcrossing predicts."
genome_wide <- long[, .(global_sag = mean(sag_ancestry)), by = sample]
cat("Genome-wide sagittata ancestry across hybrids: mean =",
    round(mean(genome_wide$global_sag), 3), "\n")

## ---- 8. Local sagittata ancestry in 100 kb windows --------------------------

# Cut the genome into 100 kb bins and average sagittata ancestry within each
# bin, separately for each individual. A window needs at least min_aims AIMs
# to be trusted -- with very few AIMs, one genotyping error can swing the
# whole window.
long[, win_start := floor(pos / window_size) * window_size]

window_n_aims <- unique(long[, .(chrom, pos, win_start)])[, .(n_aims = .N), by = .(chrom, win_start)]
n_windows_total   <- nrow(window_n_aims)
n_windows_dropped <- sum(window_n_aims$n_aims < min_aims)
cat("Windows genome-wide:", n_windows_total,
    "| dropped (< ", min_aims, " AIMs):", n_windows_dropped,
    "| kept:", n_windows_total - n_windows_dropped, "\n")

keep_windows <- window_n_aims[n_aims >= min_aims, .(chrom, win_start)]
long <- merge(long, keep_windows, by = c("chrom", "win_start"))   # drops thin windows

window_local <- long[, .(local_sag = mean(sag_ancestry)), by = .(sample, chrom, win_start)]
window_local <- merge(window_local, genome_wide, by = "sample")

## ---- 9. Ancestry excess: local minus that individual's own genome-wide value -

# The natural hybrids range from ~50% to ~99% sagittata genome-wide. If we
# just looked at local sagittata ancestry, a 99%-sagittata individual would
# look "enriched" everywhere, simply because it is sagittata almost
# everywhere -- that would measure backcrossing, not selection. Subtracting
# each individual's own genome-wide value removes that, so what is left is
# specific to that one window.
window_local[, excess := local_sag - global_sag]

# Average the excess across all 141 individuals, per window -- this is
# Track A, and the quantity the permutation test in step 13 uses.
window_excess <- window_local[, .(mean_excess = mean(excess)), by = .(chrom, win_start)]
window_excess[, xpos := to_genome_pos(chrom, win_start + window_size / 2)]
cat("Mean ancestry excess genome-wide:", round(mean(window_excess$mean_excess), 4), "\n")

## ---- 10. Track B data: field GEMMA scan for the two traits with real hits ---

gemma_bolt <- fread(gemma_bolt_path)[, .(chr, ps, p_wald)][, trait := "Bolting order"]
gemma_diam <- fread(gemma_diam_path)[, .(chr, ps, p_wald)][, trait := "Rosette diameter"]
gemma_all  <- rbind(gemma_bolt, gemma_diam)

# n_SNPs computed from this panel's own data (both traits were run on the
# same SNP panel, so one Bonferroni line covers both).
if (nrow(gemma_bolt) != nrow(gemma_diam)) {
  stop("Bolting-order and rosette-diameter GEMMA files test different numbers of SNPs -- check the input files.")
}
n_snps_gemma <- nrow(gemma_bolt)
bonf_gemma   <- 0.05 / n_snps_gemma

gemma_all[, xpos := to_genome_pos(chr, ps)]
gemma_all[, neglog10p := -log10(p_wald)]

## ---- 11. Track C data: the 58 greenhouse QTLs -------------------------------

qtl <- fread(qtl_path)
qtl[, xpos := to_genome_pos(chrom, peak_bp)]
qtl[, is_rosette := grepl("^Rosette Diameter", trait)]
# chr8:2,061,023 is the TFL1 flowering-time QTL (LOD 40.45) -- labelled
# specifically per the request, independent of its TRUE/FALSE status.
qtl[, is_tfl1 := chrom == 8 & peak_bp == 2061023]

n_independent <- sum(qtl$independent)
n_dependent   <- sum(!qtl$independent)
cat("QTLs: ", nrow(qtl), " total (", n_independent, " independent, ", n_dependent, " not)\n", sep = "")

## ---- 12. The three-track figure ---------------------------------------------

# One "track" column, used with facet_wrap, stacks the three panels with one
# shared x-axis (genome position). Each panel keeps its own y-axis, because
# ancestry excess, -log10(p), and a QTL tick mark are different kinds of
# numbers -- forcing them onto one shared y-axis would make two of the three
# unreadable. Track order is fixed by giving each one an "A./B./C." prefix
# and letting facet_wrap's normal alphabetical sort put them in that order.
track_A <- "A. Natural hybrid ancestry excess"
track_B <- "B. Field GWAS"
track_C <- "C. Greenhouse QTLs"

dt_A <- window_excess[, .(track = track_A, xpos, y = mean_excess)]

# Colours are worked out here, as plain colour-name text, rather than left
# for ggplot to assign. That way one colour scale (scale_colour_identity)
# can be shared by both Track B (coloured by trait) and Track C (coloured by
# independence) without them fighting over which colours mean what.
dt_B <- gemma_all[, .(track = track_B, xpos, y = neglog10p,
                       col = ifelse(trait == "Bolting order", "#2ca02c", "#9467bd"))]

dt_C <- qtl[, .(track = track_C, xpos, y = 1,
                col = ifelse(independent, "#d62728", "grey75"),
                is_rosette, is_tfl1)]

# Alternating grey chromosome shading, drawn once behind everything. It has
# to be repeated once per track so it appears in all three stacked panels.
shade_one_track <- chrom_len[, .(chrom, xmin = offset, xmax = offset + length,
                                  parity = factor(as.numeric(chrom) %% 2))]
chrom_shade <- rbindlist(lapply(c(track_A, track_B, track_C), function(tr) {
  d <- copy(shade_one_track)
  d[, track := tr]
  d
}))

# Guide lines through all three tracks, at the *independent* QTL peaks only.
# A couple of independent QTLs share the exact same peak position (one
# physical region affecting more than one trait) -- each position is only
# drawn once here so the guide lines don't overlap themselves.
guide_x <- unique(qtl[independent == TRUE, xpos])

fig <- ggplot() +
  geom_rect(data = chrom_shade,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, alpha = parity),
            fill = "grey50", show.legend = FALSE) +
  scale_alpha_manual(values = c("0" = 0, "1" = 0.08)) +
  geom_vline(xintercept = guide_x, colour = "grey40", linewidth = 0.25) +
  # Track A: ancestry excess, with a reference line at zero (no excess)
  geom_hline(data = data.table(track = track_A, y = 0), aes(yintercept = y),
             linetype = "dashed", colour = "grey30") +
  geom_line(data = dt_A, aes(xpos, y), colour = "#1f77b4", linewidth = 0.3) +
  # Track B: GEMMA -log10(p) for both traits, with the shared Bonferroni line
  geom_hline(data = data.table(track = track_B, y = -log10(bonf_gemma)), aes(yintercept = y),
             linetype = "dashed", colour = "firebrick") +
  geom_point(data = dt_B, aes(xpos, y, colour = col), size = 0.6, alpha = 0.7) +
  # geom_label (not geom_text) so this sits on its own white box -- with
  # points and a dashed threshold line already in this panel, plain text
  # would be unreadable wherever it happened to land on top of them.
  geom_label(data = data.table(track = track_B), aes(x = Inf, y = Inf),
             label = "Bolting order (green)\nRosette diameter (purple)",
             hjust = 1, vjust = 1, size = 3, linewidth = 0, alpha = 0.85) +
  # Track C: one tick per QTL (strong red = independent, faded grey = not),
  # a black triangle above any rosette-diameter QTL, and a label on the
  # TFL1 flowering-time QTL peak
  geom_segment(data = dt_C, aes(x = xpos, xend = xpos, y = 0, yend = 1, colour = col),
               linewidth = 0.6) +
  geom_point(data = dt_C[is_rosette == TRUE], aes(x = xpos, y = 1.15),
             shape = 17, size = 1.3, colour = "black") +
  geom_label(data = dt_C[is_tfl1 == TRUE], aes(x = xpos, y = 1.35),
             label = "TFL1 (LOD 40.45)", size = 2.6, linewidth = 0, alpha = 0.85) +
  # Below the ticks (y < 0), not above them -- the ticks and triangles run
  # the full width of the panel, top corners included, so any label placed
  # up there risks sitting on top of one of them (as the top-left version of
  # this label did, over chromosome 1's rosette-diameter QTLs, on the first
  # attempt at this figure).
  geom_label(data = data.table(track = track_C), aes(x = Inf, y = -0.35),
             label = "Independent QTL (red)  |  Not independent (grey)  |  Triangle = rosette-diameter QTL",
             hjust = 1, vjust = 0.5, size = 3, linewidth = 0, alpha = 0.85) +
  scale_colour_identity() +
  facet_wrap(~ track, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = chrom_len$offset + chrom_len$length / 2, labels = chrom_len$chrom,
                      expand = expansion(mult = 0.01)) +
  labs(x = "Chromosome", y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "figure_qtl_overlay.png"), fig, width = 180, height = 220, units = "mm", dpi = 300)
ggsave(file.path(out_dir, "figure_qtl_overlay.pdf"), fig, width = 180, height = 220, units = "mm")

## ---- 13. Step 3: circular-shift permutation test ----------------------------

# Question: is ancestry excess higher at the QTL peaks than at random
# positions in the genome? "Random" here specifically means a *circular
# shift*: keep the QTLs' spacing relative to each other exactly as it is
# (they are heavily clumped -- 20 of the 58 sit on chromosome 8 alone, and
# neighbouring windows are correlated through linkage), slide the whole set
# together by one random distance around the genome (wrapping past the last
# base back to the first), and see where they land. Doing that 10,000 times
# gives a null distribution of "what a clumped set of positions like this one
# looks like if it has nothing to do with ancestry excess." Scattering the
# QTLs at independent uniformly-random positions instead would break up the
# clumping itself, not just the alignment to the ancestry data, which would
# make the test unfairly easy to pass (an over-optimistic p-value).

# Lookup table: mean ancestry excess for each 100kb window that survived
# step 8. A window that was dropped there (too few AIMs) simply is not in
# this table, so looking it up correctly returns nothing (NA).
window_lookup <- window_excess[, .(chrom, win_start, mean_excess)]
setkey(window_lookup, chrom, win_start)

# Given a vector of genome-wide (concatenated) positions, look up the
# ancestry-excess value of the 100kb window each one falls in. A position
# landing in a dropped window returns NA, and is simply left out of whatever
# mean is being computed (na.rm = TRUE below) -- the simple choice, rather
# than inventing a value for a window we don't trust.
excess_at <- function(genome_pos) {
  loc <- from_genome_pos(genome_pos)
  loc[, win_start := floor(pos / window_size) * window_size]
  window_lookup[loc, on = c("chrom", "win_start"), mean_excess]
}

circular_shift_test <- function(qtl_genome_pos, label) {
  observed <- mean(excess_at(qtl_genome_pos), na.rm = TRUE)

  # One random offset per permutation, applied to every QTL position at once
  # (not a separate random offset per QTL) -- this is exactly what keeps the
  # QTLs' relative spacing intact while breaking their alignment to the real
  # ancestry-excess map.
  offsets <- runif(n_perm, 0, genome_length)
  shifted <- outer(qtl_genome_pos, offsets, FUN = "+") %% genome_length   # QTLs x n_perm

  null_excess <- excess_at(as.vector(shifted))
  null_excess <- matrix(null_excess, nrow = length(qtl_genome_pos), ncol = n_perm)
  null_stats  <- colMeans(null_excess, na.rm = TRUE)

  # One-sided: we are specifically asking whether excess is HIGHER at the
  # QTLs than chance, not just "different".
  p_value <- (sum(null_stats >= observed) + 1) / (n_perm + 1)
  cat(sprintf("%-30s observed = %+.4f | null mean = %+.4f | p = %.4f\n",
              label, observed, mean(null_stats, na.rm = TRUE), p_value))
  list(observed = observed, null_stats = null_stats, p_value = p_value)
}

qtl_independent <- qtl[independent == TRUE]
qtl_dependent   <- qtl[independent == FALSE]
qtl_rosette     <- qtl[is_rosette == TRUE]

set.seed(42)   # same seed convention as the rest of this project's scripts
cat("\n---- Circular-shift permutation test (", n_perm, " permutations) ----\n", sep = "")
res_independent <- circular_shift_test(qtl_independent$xpos, "Independent QTLs (n=28)")
res_dependent   <- circular_shift_test(qtl_dependent$xpos,   "Non-independent QTLs (n=30)")
res_rosette     <- circular_shift_test(qtl_rosette$xpos,     "Rosette-diameter QTLs (n=11)")

# How many of the 28 independent QTLs individually sit in a window with
# excess > 0 -- a simple headcount, separate from the permutation test above.
independent_excess     <- excess_at(qtl_independent$xpos)
n_independent_positive <- sum(independent_excess > 0, na.rm = TRUE)

## ---- 14. Console summary -----------------------------

cat("\n==================== QTL overlay: summary ====================\n")
cat("AIMs used:", nrow(aims), "\n")
cat("100kb windows genome-wide:", n_windows_total,
    "| dropped (<", min_aims, "AIMs):", n_windows_dropped,
    "| kept:", n_windows_total - n_windows_dropped, "\n\n")
cat(sprintf("Mean ancestry excess -- genome-wide windows  : %+.4f\n", mean(window_excess$mean_excess)))
cat(sprintf("Mean ancestry excess -- independent QTLs (28): %+.4f (p = %.4f)\n",
            res_independent$observed, res_independent$p_value))
cat(sprintf("Mean ancestry excess -- non-independent (30) : %+.4f (p = %.4f)\n",
            res_dependent$observed, res_dependent$p_value))
cat(sprintf("Mean ancestry excess -- rosette-diameter (11): %+.4f (p = %.4f)\n",
            res_rosette$observed, res_rosette$p_value))
cat("\nOf the 28 independent QTLs,", n_independent_positive,
    "sit in a window with ancestry excess > 0.\n")
cat("================================================================\n\n")
