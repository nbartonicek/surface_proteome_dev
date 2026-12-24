#!/usr/bin/env Rscript

# mitoClone2 clone calling on POOLED short-read + long-read allele counts.
#
# Reuses the per-cell base-count matrices already computed by
# 15b.mitoclone2_calling.R for each modality (its <SAMPLE>.baseCounts.rds
# output from bam2R_10x()) rather than re-running bam2R_10x - sums
# per-cell, per-position allele counts across modalities for cells present
# in both, then runs the same mutationCallsFromExclusionlist ->
# quick_cluster workflow used per-modality in 15b.
#
# Why matrix-level (not BAM-level) merging: see 15.mgatk.R's header comment
# for the same reasoning - each modality's own bam2R_10x() base-quality
# filtering (q = 25 by default) is tuned to that modality's error profile,
# so pooling counts after that filtering avoids mixing unfiltered
# long-read noise into short-read-confidence calls.
#
# Same fix as 15b.mitoclone2_calling.R: quick_cluster()'s return value is
# pheatmap-style with variants on rows, cells on columns - confirmed from
# real output (15b's SR run produced a "clone" table keyed by mtDNA variant
# id, e.g. "X1941.G.A", when cutting $tree_row). extract_clone_labels()
# below cuts $tree_col to get per-cell labels instead.

suppressPackageStartupMessages({
  library(mitoClone2)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop(
    "Usage: Rscript 15d.mitoclone2_merged_calling.R <SR_baseCounts_rds> <LR_baseCounts_rds> <OUT_DIR> <SAMPLE> [N_CLONES]\n",
    "Example:\n",
    "  Rscript 15d.mitoclone2_merged_calling.R \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/mitoclone2/LK2-GEX.baseCounts.rds \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones_longread/LK2/mitoclone2/LK2.baseCounts.rds \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/merged/LK2/mitoclone2 \\\n",
    "    LK2_merged"
  )
}

SR_BASECOUNTS_RDS <- args[1]
LR_BASECOUNTS_RDS <- args[2]
OUT_DIR            <- args[3]
SAMPLE             <- args[4]
N_CLONES           <- if (length(args) >= 5) as.integer(args[5]) else 4L

stopifnot(file.exists(SR_BASECOUNTS_RDS))
stopifnot(file.exists(LR_BASECOUNTS_RDS))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("SR baseCounts:", SR_BASECOUNTS_RDS, "\n")
cat("LR baseCounts:", LR_BASECOUNTS_RDS, "\n")
cat("Output:", OUT_DIR, "\n")

# ----------------------------
# Merge per-cell base-count matrices
# ----------------------------

sr_counts <- readRDS(SR_BASECOUNTS_RDS)
lr_counts <- readRDS(LR_BASECOUNTS_RDS)

norm_bc <- function(x) sub("-1$", "", x)

names(sr_counts) <- norm_bc(names(sr_counts))
names(lr_counts) <- norm_bc(names(lr_counts))

shared_barcodes <- intersect(names(sr_counts), names(lr_counts))

cat(
  "Cells shared between SR and LR mitoClone2 base counts:", length(shared_barcodes),
  " (SR:", length(sr_counts), ", LR:", length(lr_counts), ")\n"
)

if (length(shared_barcodes) == 0) {
  stop("No cells shared between SR and LR baseCounts - check barcode formats match.")
}

merged_counts <- lapply(shared_barcodes, function(bc) {
  sr_mat <- sr_counts[[bc]]
  lr_mat <- lr_counts[[bc]]
  if (!identical(dim(sr_mat), dim(lr_mat)) || !identical(colnames(sr_mat), colnames(lr_mat))) {
    stop(
      "SR/LR base-count matrices for cell ", bc, " have mismatched dimensions - ",
      "expected identical structure since both were called with the same `sites`. ",
      "Check both 15b.mitoclone2_calling.R runs used the same MT_SITES value."
    )
  }
  sr_mat + lr_mat
})
names(merged_counts) <- shared_barcodes

saveRDS(merged_counts, file.path(OUT_DIR, paste0(SAMPLE, ".merged_baseCounts.rds")))

# ----------------------------
# Variant filtering (same parameters as 15b.mitoclone2_calling.R)
# ----------------------------

cat("Running mutationCallsFromExclusionlist() on pooled counts...\n")

mutCalls <- mutationCallsFromExclusionlist(
  merged_counts,
  min.af               = 0.05,
  min.num.samples      = 5,
  universal.var.cells  = 0.5 * length(merged_counts),
  binarize             = 0.1
)

saveRDS(mutCalls, file.path(OUT_DIR, paste0(SAMPLE, ".merged_mutCalls.rds")))

# ----------------------------
# Cluster cells into clones
# ----------------------------

cat("Running quick_cluster()...\n")

pdf(file.path(OUT_DIR, paste0(SAMPLE, ".merged_mitoclone2_heatmap.pdf")), width = 8, height = 10)
clustered <- quick_cluster(
  mutCalls,
  binarize          = TRUE,
  drop_empty        = TRUE,
  clustering.method = "ward.D2",
  show_colnames     = FALSE,
  fontsize_row      = 7
)
dev.off()

saveRDS(clustered, file.path(OUT_DIR, paste0(SAMPLE, ".merged_clustered.rds")))

extract_clone_labels <- function(clustered_obj, k) {
  if (!is.null(clustered_obj$tree_col)) {
    return(cutree(clustered_obj$tree_col, k = k))
  }
  stop(
    "quick_cluster() output did not have $tree_col as expected. ",
    "Run str(clustered, max.level = 1) to inspect the actual structure ",
    "and update extract_clone_labels() in this script before trusting output."
  )
}

clone_labels <- extract_clone_labels(clustered, N_CLONES)

clone_df <- data.frame(
  cell  = sub("-1$", "", names(clone_labels)),
  clone = paste0("mitoclone2_merged_", clone_labels),
  row.names = NULL
)

write.csv(
  clone_df,
  file.path(OUT_DIR, paste0(SAMPLE, ".mitoclone2_merged_clones.csv")),
  row.names = FALSE
)

cat("Wrote merged clone table:", file.path(OUT_DIR, paste0(SAMPLE, ".mitoclone2_merged_clones.csv")), "\n")
cat("Clone sizes:\n")
print(table(clone_df$clone))

cat("Done.\n")
