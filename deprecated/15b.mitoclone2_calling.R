#!/usr/bin/env Rscript

# mitoClone2-based clone calling from mitochondrial 10x BAMs.
# Works on either the short-read chrM BAM (produced by 15.mgatk.sh) or the
# long-read chrM BAM (produced by 15a.mgatk_longread.sh) - just point BAM_IN
# at the right *.mt.bam. Output is a plain per-cell clone assignment table,
# directly comparable to the mgatk k-means clones from 15.mgatk.R and to
# numbat/copykat clones, by cell barcode.
#
# Function call sequence below (bam2R_10x -> mutationCallsFromExclusionlist
# -> quick_cluster -> getAlleleCount) is taken verbatim from the package's
# own vignette (overview.Rmd, "Exclusionlist Filtering" example), not
# guessed - https://github.com/benstory/mitoClone2/blob/main/vignettes/overview.Rmd
#
# bam2R_10x() has no cell-barcode-whitelist argument - its only filter is
# min_reads_per_barcode (default 50), and its own docs say memory scales
# with genome positions x number of barcodes processed. On the real BAM
# that meant ~65,000 barcodes (mostly ambient/empty droplets, not real
# cells) each getting a full-length mtDNA matrix, which OOM-killed the
# process. Fixed by pre-filtering the BAM to only the whitelisted real
# cell barcodes (the same file 15.mgatk.sh/15a.mgatk_longread.sh already
# use for mgatk) with `samtools view -D CB:<barcodes>` before bam2R_10x
# ever sees it - confirmed against the source
# (https://github.com/benstory/mitoClone2/blob/main/R/bam_functions.R),
# not guessed.
#
# quick_cluster()'s return value: confirmed (from real output, not a guess
# anymore) to be pheatmap-style with variants on rows and cells on columns -
# $tree_row clusters variants, $tree_col clusters cells. An earlier version
# of this script cut $tree_row, which silently produced a "clone" table
# keyed by mtDNA variant id (e.g. "X1941.G.A") instead of cell barcode - it
# ran without error, just with meaningless output, since nothing here checks
# that the labels look like 10x barcodes. extract_clone_labels() below now
# cuts $tree_col.

suppressPackageStartupMessages({
  library(mitoClone2)
  library(dplyr)
})

# ----------------------------
# Parameters - edit per run
# ----------------------------

args <- commandArgs(trailingOnly = TRUE)

# BAM_IN:   path to a *.mt.bam produced by 15.mgatk.sh or 15a.mgatk_longread.sh
# OUT_DIR:  where to write the clone table + heatmap
# SAMPLE:   label used in output filenames
# N_CLONES: how many clusters to cut the tree into (match 15.mgatk.R's n_clones=4
#           unless you have a reason to differ, so mgatk/mitoClone2 clone counts
#           are comparable)

if (length(args) >= 4) {
  BAM_IN   <- args[1]
  OUT_DIR  <- args[2]
  SAMPLE   <- args[3]
  BARCODES <- args[4]
  N_CLONES <- ifelse(length(args) >= 5, as.integer(args[5]), 4L)
} else {
  BAM_IN   <- "/scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/LK2-GEX.mt.bam"
  OUT_DIR  <- "/scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/mitoclone2"
  SAMPLE   <- "LK2-GEX"
  BARCODES <- "HBDN376_barcodes.txt"
  N_CLONES <- 4L
}

MT_SITES <- "chrM:1-16569"   # BAMs here use chrM, not MT - confirmed by direct BAM inspection
NCORES   <- 8

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(BAM_IN))
stopifnot(file.exists(BARCODES))

cat("BAM:", BAM_IN, "\n")
cat("Barcode whitelist:", BARCODES, "\n")
cat("Sites:", MT_SITES, "\n")
cat("Output:", OUT_DIR, "\n")

# ----------------------------
# 0. Pre-filter BAM to whitelisted real cell barcodes
# bam2R_10x() has no barcode filter of its own beyond min_reads_per_barcode,
# and builds a full-length mtDNA matrix per barcode it sees - without this
# step it processes every droplet with >=50 reads (tens of thousands on a
# pooled 10x library), which OOM-kills the process. Filtering first cuts
# that down to the actual called cells.
# ----------------------------

if (Sys.which("samtools") == "") {
  stop(
    "samtools not found on PATH. This step needs samtools available - ",
    "activate an environment that has it (e.g. the one used for 15.mgatk.sh) ",
    "before running this script, or load it alongside r_env."
  )
}

FILTERED_BAM <- file.path(OUT_DIR, paste0(SAMPLE, ".mt.whitelisted.bam"))

if (file.exists(FILTERED_BAM)) {
  cat("Whitelist-filtered BAM already exists, skipping filter step:", FILTERED_BAM, "\n")
} else {
  cat("Filtering BAM to whitelisted barcodes...\n")
  filter_cmd <- sprintf(
    "samtools view -@ %d -b -D CB:%s %s > %s && samtools index -@ %d %s",
    NCORES, shQuote(BARCODES), shQuote(BAM_IN), shQuote(FILTERED_BAM), NCORES, shQuote(FILTERED_BAM)
  )
  status <- system(filter_cmd)
  if (status != 0 || !file.exists(FILTERED_BAM)) {
    stop(
      "BAM whitelist filtering failed (exit status ", status, "). ",
      "This uses samtools view -D, which requires samtools >= 1.12 - check `samtools --version`."
    )
  }
}

n_reads_filtered <- as.integer(system(paste("samtools view -c", shQuote(FILTERED_BAM)), intern = TRUE))
cat("Reads in whitelist-filtered BAM:", n_reads_filtered, "\n")

# ----------------------------
# 1. Per-cell base counts
# ----------------------------

cat("Running bam2R_10x()...\n")

baseCounts <- bam2R_10x(
  file    = FILTERED_BAM,
  sites   = MT_SITES,
  ncores  = NCORES
)

cat("Number of cells with mitochondrial coverage:", length(baseCounts), "\n")

saveRDS(baseCounts, file.path(OUT_DIR, paste0(SAMPLE, ".baseCounts.rds")))

# ----------------------------
# 2. Variant filtering (de novo, no prior clone/patient labels needed)
# ----------------------------

cat("Running mutationCallsFromExclusionlist()...\n")

mutCalls <- mutationCallsFromExclusionlist(
  baseCounts,
  min.af               = 0.05,
  min.num.samples      = 5,
  universal.var.cells  = 0.5 * length(baseCounts),
  binarize             = 0.1
)

saveRDS(mutCalls, file.path(OUT_DIR, paste0(SAMPLE, ".mutCalls.rds")))

# ----------------------------
# 3. Cluster cells into clones
# ----------------------------

cat("Running quick_cluster()...\n")

pdf(file.path(OUT_DIR, paste0(SAMPLE, ".mitoclone2_heatmap.pdf")), width = 8, height = 10)
clustered <- quick_cluster(
  mutCalls,
  binarize          = TRUE,
  drop_empty        = TRUE,
  clustering.method = "ward.D2",
  show_colnames     = FALSE,
  fontsize_row      = 7
)
dev.off()

saveRDS(clustered, file.path(OUT_DIR, paste0(SAMPLE, ".clustered.rds")))

# ----------------------------
# 4. Extract a flat per-cell clone table
# ----------------------------

extract_clone_labels <- function(clustered_obj, k) {
  # Confirmed against real output: quick_cluster()'s object is pheatmap-style
  # with variants on rows and cells on columns (hence fontsize_row controlling
  # the variant-label size and show_colnames=FALSE hiding cell barcodes below
  # the heatmap) - $tree_row clusters VARIANTS, $tree_col clusters CELLS.
  # Cutting $tree_row (the original guess here) silently produced a "clone"
  # table keyed by variant id (e.g. "X1941.G.A") instead of cell barcode.
  if (!is.null(clustered_obj$tree_col)) {
    labels <- cutree(clustered_obj$tree_col, k = k)
    return(labels)
  }
  stop(
    "quick_cluster() output did not have $tree_col as expected. ",
    "Run str(clustered, max.level = 1) to inspect the actual structure ",
    "and update extract_clone_labels() in this script before trusting output."
  )
}

clone_labels <- extract_clone_labels(clustered, N_CLONES)

clone_df <- data.frame(
  cell  = names(clone_labels),
  clone = paste0("mitoclone2_", clone_labels),
  row.names = NULL
)

# Normalize barcode suffix to match the "-1" stripped convention used
# throughout 20.compare_shortread_longread_numbat.R
clone_df$cell <- sub("-1$", "", clone_df$cell)

write.csv(
  clone_df,
  file.path(OUT_DIR, paste0(SAMPLE, ".mitoclone2_clones.csv")),
  row.names = FALSE
)

cat("Wrote clone table:", file.path(OUT_DIR, paste0(SAMPLE, ".mitoclone2_clones.csv")), "\n")
cat("Clone sizes:\n")
print(table(clone_df$clone))

cat("Done.\n")
