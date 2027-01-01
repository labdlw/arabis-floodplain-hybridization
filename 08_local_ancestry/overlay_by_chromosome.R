## =============================================================================
## overlay_by_chromosome.R
##
## Purpose: look at the data. For the wild Rhine individuals that are actually
## hybrids (not the many pure A. sagittata / pure A. nemorensis plants also in
## our WGS panel), paint their local ancestry along each chromosome and lay
## the QTL map on top, so we can see by eye whether ancestry tracts and QTLs
## line up anywhere.
##
## This is descriptive only. No statistics: no permutation, no null model, no
## p-value, no multiple-testing correction. If a later edit of this script
## adds any of those, that edit has gone off task.
##
## Single R script. Base R + data.table + ggplot2 only, with one exception
## explained where it's used: the `grid` package, which ships with every R
## installation and is what ggplot2 itself is built on. We use three of its
## plain layout functions purely to stack three separate ggplot panels with a
## truly shared x-axis (ggplot2 alone can't do that when the three panels are
## as different in kind as ours are) -- it does no analysis of any kind.
##
## HARD RULE: if an expected input file is missing, stop and say so. Never
## substitute a different file and never guess a path.
## =============================================================================

library(data.table)
library(ggplot2)

## ---- Why individuals are picked by block structure, not hybrid index -------
##
## Most of our 141 Rhine WGS individuals are not hybrids at all -- they are
## essentially pure A. sagittata or pure A. nemorensis plants. A pure plant
## can still show a little apparent ancestry from the other species at a
## handful of ancestry-informative markers (AIMs), but that comes from
## sequencing/genotyping noise and from variation the two species already
## shared before they diverged -- it is scattered, one marker at a time, not
## inherited as a block.
##
## A real hybrid looks different: hybridisation here is recent, so
## recombination has not yet had many generations to break up the tracts it
## inherited from each parent. Its minor-parent ancestry therefore comes in
## long runs of consecutive AIMs, not isolated singletons.
##
## This is why we select on run length (how many consecutive AIMs in a row
## carry a minor-parent allele) rather than on hybrid index. Hybrid index
## alone cannot tell a real hybrid apart from a pure plant with a bit of
## noise -- both can have the same overall percentage of "other-species"
## calls; only the block structure tells them apart.

## ---- Input files -------------------------------------------------------------

ancestry_dir <- "data/hybrid_analysis"
qtl_dir      <- file.path(ancestry_dir, "qtl_overlay")
out_dir      <- ancestry_dir   # figures and tables are written next to the script, as requested

aim_path    <- file.path(qtl_dir, "aim_sites.tsv")
dosage_path <- file.path(qtl_dir, "hybrid_dosage.tsv.gz")
keep_path   <- file.path(ancestry_dir, "keep_samples_ancestry.txt")
qtl_path    <- "data/greenhouse_F2_QTL_peaks.tsv"
gwas_path    <- "data/field_GWAS_directions.tsv"

required_files <- c(aim_path, dosage_path, keep_path, qtl_path, gwas_path)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Expected input file(s) not found -- stopping rather than substitute or guess:\n  ",
       paste(missing_files, collapse = "\n  "))
}

window_size <- 50000L   # 50 kb windows -- finer than the earlier statistical analysis,
                         # affordable now because these are one-chromosome-at-a-time figures
min_aims_window <- 5L   # a window needs at least this many AIMs to be trusted
min_run_to_keep <- 5L   # the run-length cutoff that defines "this individual is a real hybrid"

## ---- Load the cached AIM panel and dosage table (given, not recomputed) ----
##
## aim_sites.tsv: every ancestry-informative marker genome-wide (chrom, pos,
## flip). hybrid_dosage.tsv.gz: those same AIMs x the 141 Rhine WGS
## individuals, raw ALT-allele dosage (0/1/2, NA if missing), sample columns
## in the order given by keep_samples_ancestry.txt.
aims <- fread(aim_path, col.names = c("chrom", "pos", "flip"))
setorder(aims, chrom, pos)

hybrid_ids <- readLines(keep_path)
hybrid_ids <- hybrid_ids[nzchar(hybrid_ids)]
dosage <- fread(dosage_path, header = FALSE, col.names = c("chrom", "pos", hybrid_ids))
cat("AIMs loaded:", nrow(aims), "| Rhine WGS individuals loaded:", length(hybrid_ids), "\n")

## ---- Orient dosage to sagittata ancestry -------------------------------------
##
## dosage counts ALT alleles (0, 1 or 2). At a site where flip == 1 the
## sagittata allele is the REF allele, so ALT dosage has to be flipped
## (2 - dosage) before it means "how much sagittata DNA is here". Dividing by
## 2 turns that into a 0-1 fraction: 0 = no sagittata allele at this AIM,
## 1 = both copies are sagittata.
dosage <- merge(dosage, aims, by = c("chrom", "pos"))
long <- melt(dosage, id.vars = c("chrom", "pos", "flip"),
             variable.name = "sample", value.name = "dosage", variable.factor = FALSE)
long[, dosage := as.numeric(dosage)]
long[flip == 1, dosage := 2 - dosage]
long[, sag_ancestry := dosage / 2]
long <- long[!is.na(sag_ancestry)]
setorder(long, sample, chrom, pos)

## ---- Step 1a. Genome-wide hybrid index and each individual's minor parent ---
##
## HI is the mean sagittata ancestry across every AIM an individual has a
## call at. Whichever species HI says is in the minority for that individual
## is its "minor parent" -- the one we look for retained blocks of.
hi_tbl <- long[, .(HI = mean(sag_ancestry)), by = sample]
hi_tbl[, minor_parent := fifelse(HI > 0.5, "nemorensis", "sagittata")]
long <- merge(long, hi_tbl, by = "sample")

## ---- Step 1b. Does this AIM carry a minor-parent allele, for this individual?
##
## If an individual's minor parent is nemorensis (i.e. it is mostly
## sagittata), it "carries a minor-parent allele" at any AIM where it is not
## purely sagittata (sag_ancestry < 1 -- i.e. it has at least one nemorensis
## copy there). Symmetrically for a mostly-nemorensis individual.
long[, minor_present := fifelse(minor_parent == "nemorensis", sag_ancestry < 1, sag_ancestry > 0)]

## ---- Step 1c. Run lengths of consecutive minor-parent AIMs ------------------
##
## Walking along an individual's own called AIMs in genome order, `rleid`
## starts a new run ID every time either (a) minor_present flips between
## TRUE and FALSE, or (b) the chromosome changes -- point (b) matters so a
## "run" never accidentally bridges two different chromosomes just because
## they happen to be adjacent rows in the table.
long[, run_id := rleid(chrom, minor_present), by = sample]
runs <- long[, .(run_len = .N, minor_present = minor_present[1]), by = .(sample, run_id)]
true_runs <- runs[minor_present == TRUE]

run_summary <- true_runs[, .(median_run = median(run_len), longest_run = max(run_len)), by = sample]
# An individual with literally zero minor-parent AIMs (essentially never
# happens with real data, but guarded for) gets run length 0, not a missing
# row -- 0 is correctly below the keep threshold either way.
run_summary <- merge(data.table(sample = hybrid_ids), run_summary, by = "sample", all.x = TRUE)
run_summary[is.na(median_run), c("median_run", "longest_run") := 0]

selection <- merge(hi_tbl, run_summary, by = "sample")
selection[, minor_pct := round(100 * pmin(HI, 1 - HI), 2)]
selection[, kept := median_run >= min_run_to_keep]

## ---- Console output: the selection table, sorted two ways, plus the --------
##      distribution around the cutoff, so the cut point can be sanity-checked
cat("\n==================== Step 1: hybrid selection by run length ====================\n")
print(selection[, .(sample, HI = round(HI, 3), minor_pct, median_run, longest_run, kept)], nrows = Inf)
cat("\nKept as real hybrids (median run >=", min_run_to_keep, "):", sum(selection$kept),
    "of", nrow(selection), "\n")

cat("\n---- same table, sorted by median run length (ascending) ----\n")
print(selection[order(median_run), .(sample, HI = round(HI, 3), minor_pct, median_run, longest_run, kept)],
      nrows = Inf)

cat("\n---- distribution of median run length across all individuals ----\n")
print(table(median_run = selection$median_run))
gap_check <- selection[order(median_run), median_run]
cat("Looking for a gap around the cutoff of", min_run_to_keep, "-- values just below and above it:\n")
print(selection[order(median_run)][median_run >= min_run_to_keep - 3 & median_run <= min_run_to_keep + 3,
                                    .(sample, median_run, longest_run)])
cat("======================================================================================\n\n")

## ---- Step 1d. Class each kept individual for grouping in the figure ---------
kept_tbl <- selection[kept == TRUE]
kept_tbl[, class := fcase(
  HI >= 0.35 & HI <= 0.65, "F1-like",
  HI < 0.35, "nem-backcross",
  HI > 0.65, "sag-backcross"
)]
kept_tbl[, class := factor(class, levels = c("nem-backcross", "F1-like", "sag-backcross"))]
setorder(kept_tbl, class, HI)
kept_ids <- kept_tbl$sample

# `:=` inside a by-group assigns the group's value back onto every one of
# its rows without touching row order -- unlike merge(), which would sort by
# the join key and undo the class/HI ordering just set above.
kept_tbl[, N := .N, by = class]
kept_tbl[, class_label := sprintf("%s (n=%d)", class, N)]
class_label_levels <- unique(kept_tbl$class_label)
kept_tbl[, class_label := factor(class_label, levels = class_label_levels)]

# Captured as plain character before the next line turns `sample` into a
# factor (needed for individuals_kept.tsv, which lists plain sample names).
kept_class_lookup <- kept_tbl[, .(sample = as.character(sample), class = as.character(class))]
# Locking the sample factor order here (class block, then HI within block)
# means every one of the 8 chromosome figures uses the exact same row order --
# so a given individual sits in the same row on every chromosome's picture.
kept_tbl[, sample := factor(sample, levels = sample)]

fwrite(selection[, .(sample, HI = round(HI, 4), minor_pct, median_run, longest_run, kept)],
       file.path(out_dir, "individuals_kept.tsv"), sep = "\t")
# individuals_kept.tsv keeps every individual (for auditability); the class
# assignment (kept individuals only) is appended as its own column.
ik <- fread(file.path(out_dir, "individuals_kept.tsv"))
ik <- merge(ik, kept_class_lookup, by = "sample", all.x = TRUE)
fwrite(ik, file.path(out_dir, "individuals_kept.tsv"), sep = "\t")

# Where each class block starts/ends in the row order locked into the sample
# factor above -- the same for every chromosome, so it is computed once here
# rather than inside the per-chromosome loop. Used by Panel A to draw the
# black boundary line between class blocks and to place the class name/n
# text at the right height.
class_bounds <- kept_tbl[, .(n = .N), by = class_label]
class_bounds[, end := cumsum(n)]
class_bounds[, mid := end - n / 2]
# Panel A reverses the y axis (scale_y_discrete(limits = rev)), so the first
# sample is drawn at the TOP. ggplot still counts discrete positions from the
# bottom, so convert block ends/midpoints to bottom-up positions before using
# them for the boundary rule and the class labels.
n_total <- nrow(kept_tbl)
class_bounds[, y_line := n_total - end + 0.5]
class_bounds[, y_mid  := n_total - mid + 0.5]

## ---- Step 2. Local ancestry in 50 kb windows, kept individuals only ---------
##
## Restrict to the individuals just selected as real hybrids, cut the genome
## into 50kb bins, and average sagittata ancestry within each bin for each
## individual. A window needs at least min_aims_window AIMs (counted among
## these individuals' own calls) to be trusted.
kept_long <- long[sample %in% kept_ids]
kept_long[, sample := as.character(sample)]
kept_long[, win_start := as.integer(floor(pos / window_size) * window_size)]

window_n_aims <- unique(kept_long[, .(chrom, pos, win_start)])[, .(n_aims = .N), by = .(chrom, win_start)]
n_windows_total   <- nrow(window_n_aims)
n_windows_dropped <- sum(window_n_aims$n_aims < min_aims_window)
cat("50kb windows genome-wide (among kept individuals' AIMs):", n_windows_total,
    "| dropped (<", min_aims_window, "AIMs):", n_windows_dropped,
    "| kept:", n_windows_total - n_windows_dropped, "\n\n")

keep_windows <- window_n_aims[n_aims >= min_aims_window, .(chrom, win_start)]
kept_long <- merge(kept_long, keep_windows, by = c("chrom", "win_start"))

window_local <- kept_long[, .(local_sag = mean(sag_ancestry)), by = .(sample, chrom, win_start)]

# Population summary per window: mean and interquartile range of local
# ancestry ACROSS kept individuals. The ribbon is not decoration -- a flat
# mean line with a wide ribbon means individuals disagree at that window,
# which looks nothing like "nothing is happening" once you can see it.
window_pop <- window_local[, .(mean_sag = mean(local_sag),
                                q25 = quantile(local_sag, 0.25),
                                q75 = quantile(local_sag, 0.75),
                                n_indiv = .N), by = .(chrom, win_start)]

## ---- Load the annotation tracks (QTLs, field-GWAS loci) --------------------------
qtl <- fread(qtl_path)
qtl[, is_rosette := grepl("^Rosette Diameter", trait)]
qtl[, peak_mb := peak_bp / 1e6]

gwas <- fread(gwas_path)
gwas[, pos_mb := pos / 1e6]

tfl1_chrom <- 8L
tfl1_bp <- 2061023
tfl1_mb <- tfl1_bp / 1e6

sd_chroms <- c(4L, 7L)   # segregation-distortion chromosomes, per the greenhouse F2 in_SD_chrom flag

## ---- Step 3. One three-panel figure per chromosome --------------------------
##
## Panel A (the picture), Panel B (population summary) and Panel C
## (annotation track) are three genuinely different kinds of plot -- a
## per-individual heatmap, a line-with-ribbon, and a tick/point track. A
## single ggplot object can't host three different y-axis meanings like that
## even with free facet scales, so each panel is built as its own ggplot and
## the three are stacked by hand afterwards (see stack_panels() below).

# 0 = fully nemorensis (red), 1 = fully sagittata (blue), 0.5 = intermediate
# (white) -- one colour scale reused on every chromosome's Panel A.
ancestry_fill <- scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac",
                                      midpoint = 0.5, limits = c(0, 1), na.value = "grey85",
                                      name = "Local\nsagittata\nancestry")

# Stacks three already-built ggplots into one image with a truly shared
# x-axis. `grid` (base R, the package ggplot2 itself is built on) is used
# for exactly two things: measuring each panel's rendered column widths so
# the three left margins can be forced equal (ggplotGrob, a ggplot2
# function), and placing the three panels into a 3-row layout
# (grid.layout/viewport, plain grid functions). No statistics, no data
# transformation happens here -- it is purely drawing/layout.
stack_panels <- function(pA, pB, pC, heights = c(3, 1, 1)) {
  gA <- ggplotGrob(pA); gB <- ggplotGrob(pB); gC <- ggplotGrob(pC)
  w <- grid::unit.pmax(gA$widths, gB$widths, gC$widths)
  gA$widths <- w; gB$widths <- w; gC$widths <- w
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 3, heights = grid::unit(heights, "null"))))
  grid::pushViewport(grid::viewport(layout.pos.row = 1)); grid::grid.draw(gA); grid::upViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2)); grid::grid.draw(gB); grid::upViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 3)); grid::grid.draw(gC); grid::upViewport()
}

for (cc in 1:8) {

  ## Chromosome-specific slices of everything computed above.
  win_c <- window_local[chrom == cc]
  pop_c <- window_pop[chrom == cc]
  qtl_c <- qtl[chrom == cc]
  qtl_indep_c <- qtl_c[independent == TRUE]
  gwas_c <- gwas[chr == cc]

  cat(sprintf("Chromosome %d: %d independent QTLs, %d non-independent QTLs, %d GWAS locus/loci%s\n",
              cc, nrow(qtl_indep_c), sum(!qtl_c$independent), nrow(gwas_c),
              if (nrow(qtl_c) == 0 && nrow(gwas_c) == 0) " -- no annotations on this chromosome, figure made anyway" else ""))

  # x-axis extent: derived from the data we already have (AIM positions,
  # QTL peaks, and the TFL1 position on chr8), not from an extra genome file
  # -- this script's only inputs are the ones listed above. A little padding
  # is added so a peak right at the chromosome's tip isn't drawn on the edge.
  chr_max_bp <- max(c(aims[chrom == cc]$pos, qtl_c$peak_bp, if (cc == tfl1_chrom) tfl1_bp else -Inf), na.rm = TRUE)
  chr_max_mb <- chr_max_bp / 1e6 * 1.01
  xlims <- c(0, chr_max_mb)

  # Vertical guide lines through all three panels: every independent QTL
  # peak and every GWAS locus on this chromosome -- so the eye can trace
  # straight down from an annotation into the ancestry picture above it.
  guide_mb <- c(qtl_indep_c$peak_mb, gwas_c$pos_mb)

  ## ---- Panel A: the ancestry painting, one row per kept individual --------
  ##
  ## Deliberately NOT built with facet_grid() for the class grouping: facets
  ## change a ggplot's internal grid structure (extra strip columns), which
  ## breaks the column-width-matching trick stack_panels() relies on to keep
  ## all three panels' x-axes aligned (checked directly -- a faceted Panel A
  ## silently rendered as blank tiles because of this). Instead, the class
  ## grouping is drawn by hand: a horizontal rule at each class boundary and
  ## the class name + n as plain text sitting in the left margin
  ## (coord_cartesian(clip = "off") lets that text spill outside the tile
  ## area rather than being cut off at the axis).
  grid_full <- CJ(sample = levels(kept_tbl$sample), win_start = keep_windows[chrom == cc]$win_start)
  grid_full <- merge(grid_full, win_c[, .(sample, win_start, local_sag)], by = c("sample", "win_start"), all.x = TRUE)
  grid_full[, sample := factor(sample, levels = levels(kept_tbl$sample))]
  grid_full[, win_mb := (win_start + window_size / 2) / 1e6]

  x_expand <- expansion(mult = 0.005)   # identical on all three panels -- see stack_panels() comment

  pA <- ggplot(grid_full, aes(win_mb, sample, fill = local_sag)) +
    geom_tile() +
    ancestry_fill +
    geom_vline(xintercept = guide_mb, colour = "grey30", linewidth = 0.2) +
    geom_hline(data = class_bounds[-.N], aes(yintercept = y_line), colour = "black", linewidth = 0.6) +
    annotate("text", x = xlims[1] - diff(xlims) * 0.095, y = class_bounds$y_mid,
             label = class_bounds$class_label, hjust = 1, size = 3, fontface = "bold") +
    scale_x_continuous(expand = x_expand) +
    scale_y_discrete(limits = rev) +
    coord_cartesian(xlim = xlims, clip = "off") +
    labs(x = NULL, y = NULL, title = sprintf("Chromosome %d", cc)) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 5),
          panel.grid = element_blank(), plot.margin = margin(5, 5, 2, 95))

  ## ---- Panel B: population summary (mean +/- interquartile range) ---------
  pop_c[, win_mb := (win_start + window_size / 2) / 1e6]
  pB <- ggplot(pop_c, aes(win_mb, mean_sag)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = "grey60", alpha = 0.4) +
    geom_line(colour = "black", linewidth = 0.4) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_vline(xintercept = guide_mb, colour = "grey30", linewidth = 0.2) +
    scale_x_continuous(expand = x_expand) +
    scale_y_continuous(limits = c(0, 1)) +
    coord_cartesian(xlim = xlims) +
    labs(x = NULL, y = "Mean sag.\nancestry") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid = element_blank(), plot.margin = margin(2, 5, 2, 5))

  ## ---- Panel C: QTLs, GWAS loci, TFL1, segregation-distortion shading -------
  is_sd_chrom <- cc %in% sd_chroms
  pC <- ggplot() +
    { if (is_sd_chrom) annotate("rect", xmin = xlims[1], xmax = xlims[2], ymin = -Inf, ymax = Inf,
                                 fill = "gold", alpha = 0.15) } +
    geom_vline(xintercept = guide_mb, colour = "grey30", linewidth = 0.2) +
    geom_segment(data = qtl_c, aes(x = peak_mb, xend = peak_mb, y = 0, yend = 1,
                                    colour = ifelse(independent, "#d62728", "grey75")),
                 linewidth = 0.6) +
    geom_point(data = qtl_c[is_rosette == TRUE], aes(x = peak_mb, y = 1.15),
               shape = 17, size = 1.5, colour = "black") +
    geom_point(data = gwas_c, aes(x = pos_mb, y = 0.5), shape = 23, size = 2,
               fill = "#2ca02c", colour = "black") +
    geom_text(data = gwas_c, aes(x = pos_mb, y = 0.55, label = trait), size = 2.3,
              angle = 90, hjust = 0, vjust = 0.5) +
    scale_colour_identity() +
    scale_x_continuous(expand = x_expand) +
    scale_y_continuous(limits = c(0, 1.65)) +
    coord_cartesian(xlim = xlims) +
    labs(x = "Position (Mb)", y = "QTLs /\nGWAS") +
    theme_bw(base_size = 9) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid = element_blank(), plot.margin = margin(2, 5, 5, 5))

  if (cc == tfl1_chrom) {
    pC <- pC +
      geom_point(data = data.table(x = tfl1_mb, y = 0), aes(x, y), shape = 8, size = 2, colour = "black") +
      geom_text(data = data.table(x = tfl1_mb, y = 1.35), aes(x, y), label = "TFL1", size = 2.6, fontface = "bold")
  }

  n_rows <- length(levels(kept_tbl$sample))
  png(file.path(out_dir, sprintf("figure_overlay_chr%d.png", cc)),
      width = 180, height = 60 + n_rows * 2.6, units = "mm", res = 300)
  stack_panels(pA, pB, pC, heights = c(max(3, n_rows / 10), 2.2, 1.6))
  dev.off()

  pdf(file.path(out_dir, sprintf("figure_overlay_chr%d.pdf", cc)),
      width = 180 / 25.4, height = (60 + n_rows * 2.6) / 25.4)
  stack_panels(pA, pB, pC, heights = c(max(3, n_rows / 10), 2.2, 1.6))
  dev.off()
}

cat("\nFigures written for all 8 chromosomes.\n")

## ---- Step 4: README.md -------------------------------------------------------

readme_text <- sprintf(
"# overlay_by_chromosome.R -- what this figure is and how it was built

This is a descriptive figure only: no statistics, no permutation test, no
p-value, and nothing here should be read as a significance claim.

## How individuals were selected, and why

Most of the 141 Rhine WGS individuals are essentially pure A. sagittata or
pure A. nemorensis plants, not hybrids. A pure plant can still show a little
apparent ancestry from the other species at a handful of ancestry-informative
markers (AIMs) -- sequencing noise and shared ancestral variation, not
inherited DNA -- but that shows up as isolated single markers, not as a
block. A real hybrid, because hybridisation here is recent and recombination
has not yet had many generations to break its parental tracts apart, carries
its minor-parent ancestry in long runs of consecutive AIMs. So individuals
were selected by that block structure -- the median length of an
individual's runs of consecutive minor-parent-carrying AIMs -- rather than by
overall hybrid index, which cannot on its own distinguish a real hybrid from
a pure plant with some noise. %d of %d individuals had a median run length of
at least %d consecutive AIMs and were kept; see individuals_kept.tsv for
every individual's numbers and the console output for the full distribution
around that cutoff.

## What each panel shows

Panel A is the picture itself: one row per kept hybrid, grouped into
nem-backcross / F1-like / sag-backcross blocks by hybrid index and sorted by
hybrid index within each block, coloured by local sagittata ancestry in 50kb
windows along the chromosome (red = nemorensis, blue = sagittata, white =
intermediate; grey = no data at that window for that individual). Panel B is
the same windows summarised across all kept individuals as a mean line with
an interquartile-range ribbon -- the ribbon matters because a flat mean with
a wide ribbon means individuals disagree at that window, which looks nothing
like 'nothing is happening' once the spread is visible. Panel C marks the 58
greenhouse QTLs from the greenhouse F2 QTL map (strong red = independent, faded
grey = not, triangle = rosette-diameter QTL), any of the field-GWAS loci
that fall on this chromosome (labelled by trait), TFL1 on chromosome 8, and
shades chromosomes 4 and 7 as the segregation-distortion chromosomes.
Vertical guide lines run through all three panels at every independent QTL
peak and every GWAS locus on that chromosome.
",
  sum(selection$kept), nrow(selection), min_run_to_keep
)
writeLines(readme_text, file.path(out_dir, "README.md"))

cat("Done. Outputs written to:", out_dir, "\n")
