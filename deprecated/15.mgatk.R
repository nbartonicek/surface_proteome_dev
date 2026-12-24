#!/usr/bin/env Rscript

# mgatk-based mitochondrial clone calling.
#
# Three entry points:
#   call_mgatk_clones(mgatk_rds, ...)             - single modality (SR or LR alone)
#   call_mgatk_clones_merged(sr_rds, lr_rds, ...)  - pools filtered allele
#                                                     counts from BOTH
#                                                     modalities per cell,
#                                                     for cells sequenced in
#                                                     both, before clustering
#   plot_mgatk_clones_on_umap(...)                 - optional short-read-only
#                                                     UMAP overlay
#
# Why a matrix-level merge instead of a raw-BAM merge: ONT long-read and
# Illumina short-read data have different error profiles and base-quality
# characteristics, so concatenating raw reads before mgatk's own
# per-modality quality filtering would let long-read noise corrupt
# short-read-confidence calls (and vice versa). Each modality is run
# through mgatk independently first (own quality filtering already
# applied by the time the .signac.rds exists), and only the resulting
# per-cell, per-variant ALT allele counts are pooled afterward - summing
# counts across modalities for the same cell/variant increases effective
# depth without mixing unfiltered reads.
#
# All three entry points produce the same (cell, mgatk_clone,
# mgatk_mt_depth) table shape, matching 15b.mitoclone2_calling.R's output,
# so 20a.compare_all_clone_methods.R can read any of them identically.

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(stringr)
})

# -----------------------------
# Helper functions
# -----------------------------

extract_10x <- function(x) {
  x <- as.character(x)
  bc <- stringr::str_extract(x, "[ACGT]{16}(-[0-9]+)?")
  bc[is.na(bc)] <- x[is.na(bc)]
  bc
}

add_dash_one <- function(x) {
  x <- as.character(x)
  ifelse(grepl("-[0-9]+$", x), x, paste0(x, "-1"))
}

# -----------------------------
# Load a single modality's mgatk output into a (variant x cell) counts
# matrix + named per-cell depth vector, both keyed on barcode (with "-1"
# suffix, so short-read and long-read barcodes line up directly for
# merging - same convention used throughout this project).
# -----------------------------

load_mgatk_matrix <- function(mgatk_rds) {

  stopifnot(file.exists(mgatk_rds))
  mgatk_obj <- readRDS(mgatk_rds)

  if (!all(c("counts", "depth") %in% names(mgatk_obj))) {
    stop("mgatk_obj must contain counts and depth: ", mgatk_rds)
  }

  mgatk_depth <- mgatk_obj$depth %>%
    as.data.frame() %>%
    rownames_to_column("mgatk_depth_row") %>%
    mutate(
      barcode = add_dash_one(extract_10x(sample)),
      mgatk_mt_depth = as.numeric(depth)
    )

  mt_counts <- mgatk_obj$counts

  if (ncol(mt_counts) != nrow(mgatk_depth)) {
    stop(
      "ncol(mgatk_obj$counts) does not equal nrow(mgatk_obj$depth) in ", mgatk_rds, ". ",
      "Cannot safely map depth rows to counts columns."
    )
  }

  colnames(mt_counts) <- mgatk_depth$barcode

  list(
    counts = mt_counts,
    depth  = setNames(mgatk_depth$mgatk_mt_depth, mgatk_depth$barcode)
  )
}

# -----------------------------
# Shared filtering + clustering logic, operating directly on a
# (variant x cell) counts matrix and a matching named per-cell depth
# vector. Used by both the single-modality and merged entry points below.
# -----------------------------

# Returns a data.frame(cell, mgatk_clone, mgatk_mt_depth) with one row per
# cell that had informative mt variant calls. "cell" has no "-1" suffix,
# matching the normalization used in 20.compare_shortread_longread_numbat.R.

cluster_mgatk_counts <- function(mt_counts, mt_depth,
                                  n_clones = 4,
                                  min_frac = 0.01,
                                  max_frac = 0.80,
                                  seed = 1,
                                  label = "mgatk") {

  variant_detected_fraction <- Matrix::rowMeans(mt_counts > 0)

  keep_variants <- which(
    variant_detected_fraction >= min_frac &
      variant_detected_fraction <= max_frac
  )

  mt_counts_filt <- mt_counts[keep_variants, , drop = FALSE]

  message(label, ": informative mt variants retained: ", nrow(mt_counts_filt))

  if (nrow(mt_counts_filt) < 2) {
    stop("Too few informative mt variants retained for ", label, ". Relax filtering thresholds.")
  }

  # NOTE: this is simple presence/absence clustering.
  # Proper mgatk-style analysis should ideally use filtered allele frequencies.
  mt_binary <- t(mt_counts_filt > 0)
  mt_binary <- as.matrix(mt_binary)

  set.seed(seed)

  n_clones_use <- min(n_clones, nrow(mt_binary))

  km <- kmeans(
    mt_binary,
    centers = n_clones_use,
    nstart = 50
  )

  clone_df <- data.frame(
    cell           = sub("-1$", "", rownames(mt_binary)),
    mgatk_clone    = paste0("mgatk_clone_", km$cluster),
    mgatk_mt_depth = mt_depth[rownames(mt_binary)],
    row.names      = NULL
  )

  message("Clone sizes:")
  print(table(clone_df$mgatk_clone))

  clone_df
}

# -----------------------------
# Single-modality entry point (same interface/output as before the refactor)
# -----------------------------

# mgatk_rds: path to an mgatk *.signac.rds file (short- or long-read)
# n_clones:  number of k-means clusters to fit
# min_frac / max_frac: keep only mt variants detected in this fraction of cells

call_mgatk_clones <- function(mgatk_rds,
                               n_clones = 4,
                               min_frac = 0.01,
                               max_frac = 0.80,
                               seed = 1) {
  m <- load_mgatk_matrix(mgatk_rds)
  cluster_mgatk_counts(
    m$counts, m$depth,
    n_clones = n_clones, min_frac = min_frac, max_frac = max_frac, seed = seed,
    label = basename(mgatk_rds)
  )
}

# -----------------------------
# Merged entry point: pools filtered allele counts across the short-read
# and long-read mgatk runs, for cells present in both, then clusters once
# on the summed counts. Variants not called in one modality are treated as
# zero-count (not missing) in that modality before summing.
# -----------------------------

call_mgatk_clones_merged <- function(sr_rds, lr_rds,
                                      n_clones = 4,
                                      min_frac = 0.01,
                                      max_frac = 0.80,
                                      seed = 1) {

  sr <- load_mgatk_matrix(sr_rds)
  lr <- load_mgatk_matrix(lr_rds)

  shared_cells <- intersect(colnames(sr$counts), colnames(lr$counts))
  message(
    "Cells shared between SR and LR mgatk runs: ", length(shared_cells),
    " (SR: ", ncol(sr$counts), ", LR: ", ncol(lr$counts), ")"
  )

  if (length(shared_cells) == 0) {
    stop("No cells shared between the SR and LR mgatk outputs - check barcode formats match.")
  }

  all_variants <- union(rownames(sr$counts), rownames(lr$counts))

  align_to <- function(m, variants, cells) {
    out <- Matrix::Matrix(
      0, nrow = length(variants), ncol = length(cells),
      sparse = TRUE, dimnames = list(variants, cells)
    )
    shared_variants <- intersect(rownames(m), variants)
    out[shared_variants, cells] <- m[shared_variants, cells, drop = FALSE]
    out
  }

  sr_aligned <- align_to(sr$counts, all_variants, shared_cells)
  lr_aligned <- align_to(lr$counts, all_variants, shared_cells)

  merged_counts <- sr_aligned + lr_aligned
  merged_depth  <- sr$depth[shared_cells] + lr$depth[shared_cells]

  cluster_mgatk_counts(
    merged_counts, merged_depth,
    n_clones = n_clones, min_frac = min_frac, max_frac = max_frac, seed = seed,
    label = "merged SR+LR"
  )
}

# -----------------------------
# Optional: project clones onto an existing Seurat UMAP
# (short-read GEX data only - long-read data has no matching reduction)
# -----------------------------

plot_mgatk_clones_on_umap <- function(seu, clone_df, reduction_use, out_dir, sample_label) {

  suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(patchwork)
  })

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (!reduction_use %in% names(seu@reductions)) {
    stop("Reduction not found: ", reduction_use)
  }

  seu_map <- tibble(
    seurat_cell = colnames(seu),
    cell = sub("-1$", "", extract_10x(colnames(seu)))
  )

  cell_map <- seu_map %>%
    inner_join(clone_df, by = "cell") %>%
    distinct(seurat_cell, .keep_all = TRUE)

  message("Matched cells: ", nrow(cell_map), " / ", ncol(seu))

  if (nrow(cell_map) == 0) {
    stop("No cells matched between Seurat object and clone table.")
  }

  seu_sub <- subset(seu, cells = cell_map$seurat_cell)

  cell_map <- cell_map %>%
    mutate(seurat_order = match(seurat_cell, colnames(seu_sub))) %>%
    arrange(seurat_order)

  stopifnot(identical(cell_map$seurat_cell, colnames(seu_sub)))

  seu_sub$mgatk_clone <- cell_map$mgatk_clone
  seu_sub$mgatk_mt_depth <- cell_map$mgatk_mt_depth

  p_clone <- DimPlot(
    seu_sub,
    reduction = reduction_use,
    group.by = "mgatk_clone",
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(paste0(sample_label, ": mgatk mitochondrial clones"))

  p_depth <- FeaturePlot(
    seu_sub,
    reduction = reduction_use,
    features = "mgatk_mt_depth"
  ) +
    ggtitle(paste0(sample_label, ": mgatk mtDNA depth"))

  if ("predicted_CellType_Broad" %in% colnames(seu_sub@meta.data)) {
    p_celltype <- DimPlot(
      seu_sub,
      reduction = reduction_use,
      group.by = "predicted_CellType_Broad",
      label = TRUE,
      repel = TRUE
    ) +
      ggtitle(paste0(sample_label, ": projected cell states"))
  } else {
    p_celltype <- DimPlot(
      seu_sub,
      reduction = reduction_use,
      group.by = "sample_name"
    ) +
      ggtitle(paste0(sample_label, ": cells"))
  }

  p_combined <- p_celltype + p_clone

  ggsave(file.path(out_dir, "umap_projected_mgatk_clones.png"), p_clone, width = 7, height = 6, dpi = 300)
  ggsave(file.path(out_dir, "umap_projected_mgatk_depth.png"), p_depth, width = 7, height = 6, dpi = 300)
  ggsave(file.path(out_dir, "umap_projected_celltype_and_mgatk_clones.png"), p_combined, width = 13, height = 6, dpi = 300)

  saveRDS(seu_sub, file.path(out_dir, paste0(sample_label, "_with_mgatk_clones_umap_projected.rds")))
  write.csv(cell_map, file.path(out_dir, "seurat_mgatk_cell_mapping.csv"), row.names = FALSE)

  message("Plots written to: ", out_dir)

  invisible(seu_sub)
}

# -----------------------------
# Example run (edit paths and un-comment to execute)
# -----------------------------

# mgatk_rds <- "../results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/mgatk/final/LK2-GEX.signac.rds"
# out_csv   <- "../results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/LK2-GEX.mgatk_clones.csv"
#
# clone_df <- call_mgatk_clones(mgatk_rds, n_clones = 4)
# write.csv(clone_df, out_csv, row.names = FALSE)
#
# # Optional short-read-only UMAP projection:
# # seu <- readRDS("path/to/your/seurat_object.rds")
# # plot_mgatk_clones_on_umap(
# #   seu, clone_df,
# #   reduction_use = "umap_projected",
# #   out_dir = "../results/mitochondrial_clones/umap_plots/HBDN498-TP53",
# #   sample_label = "HBDN498-TP53"
# # )
#
# # Merged SR+LR clone calling - see 15c.mgatk_merged_clones.R for the CLI
# # wrapper around this same function:
# # sr_rds <- "../results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/mgatk/final/LK2-GEX.signac.rds"
# # lr_rds <- "../results/mitochondrial_clones_longread/LK2/mgatk/final/LK2.signac.rds"
# # merged_clone_df <- call_mgatk_clones_merged(sr_rds, lr_rds, n_clones = 4)
