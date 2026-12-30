#!/usr/bin/env Rscript

# Biotin ADT comparison across runs - extracted from 6b.QC_HTO_comparison.R
# (which does a broader HTO+ADT comparison; this pulls out just the biotin
# piece so it can be run on its own without the HTO/demux steps). Same
# run list, same output directory/filenames as the original.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(tidyverse)
})

# ============================================================
# Compare biotin ADT levels across LK1 vs LK2 runs
# ============================================================

run_tbl <- tibble::tribble(
  ~run,                              ~project, ~label,
  "260522_VH01624_461_222JLJVNX",    "LK1",    "LK1",
  "260528_VH01624_464_222K7VKNX",    "LK2",    "LK2",
  "260717_VH01624_477_222KG22NX",    "LK3",    "LK3",
  "260820_VH01624_484_222KYVGNX",    "LK4",    "LK4",
  "260825_VH01624_486_222LJKFNX",    "LK5",    "LK5"
)

out_dir <- file.path(
  "../../results/seurat_demux_test",
  "LK1_vs_LK2_test_HTO_ADT_comparison"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean_adt_name <- function(x) {
  x %>%
    gsub("-[ACGT]+$", "", .) %>%
    gsub("_TotalSeq.*$", "", .)
}

read_csc_matrix <- function(dir, add_suffix = TRUE) {
  mat <- Matrix::readMM(file.path(dir, "matrix.mtx.gz"))

  barcodes <- data.table::fread(
    file.path(dir, "barcodes.tsv.gz"),
    header = FALSE
  )$V1

  features <- data.table::fread(
    file.path(dir, "features.tsv.gz"),
    header = FALSE
  )

  feature_names <- if (ncol(features) >= 2) features$V2 else features$V1
  feature_names <- make.unique(feature_names)

  if (add_suffix) {
    barcodes <- paste0(barcodes, "-1")
  }

  rownames(mat) <- feature_names
  colnames(mat) <- barcodes

  mat
}

process_one_run_biotin <- function(run, project, label) {

  message("Processing ", label, " | ", run, " | ", project)

  sample_name <- paste0(project, "-GEX")

  doublet_dir <- file.path(
    "../../results_nf", run, "rds", "05_scdblfinder", sample_name, "rds"
  )

  adt_dir <- file.path(
    "../../results_nf", run, "04_cite_seq_count", sample_name,
    paste0("adt_counts_", project, "_raw"),
    "umi_count"
  )

  seu <- readRDS(
    file.path(doublet_dir, "seurat_emptyDrops_RNA_scDblFinder_filtered.rds")
  )

  adt_mat <- read_csc_matrix(adt_dir, add_suffix = TRUE)

  rownames(adt_mat) <- clean_adt_name(rownames(adt_mat))
  rownames(adt_mat) <- make.unique(rownames(adt_mat))

  common_adt <- intersect(colnames(seu), colnames(adt_mat))
  adt_mat_shared <- adt_mat[, common_adt, drop = FALSE]

  adt_feature_counts <- Matrix::rowSums(adt_mat_shared)

  adt_feature_summary <- tibble(
    run = run,
    project = project,
    label = label,
    adt = names(adt_feature_counts),
    total_reads_shared_cells = as.numeric(adt_feature_counts),
    rank_shared_cells = rank(-as.numeric(adt_feature_counts), ties.method = "first"),
    is_biotin = grepl("biotin", names(adt_feature_counts), ignore.case = TRUE)
  ) %>%
    arrange(rank_shared_cells)

  biotin_summary <- adt_feature_summary %>%
    filter(is_biotin) %>%
    mutate(
      biotin_match = adt,
      n_gex_cells = ncol(seu)
    )

  biotin_summary
}

res <- pmap(
  run_tbl,
  process_one_run_biotin
)

biotin_summary <- bind_rows(res)

# ----------------------------
# Save tables
# ----------------------------

write_csv(biotin_summary, file.path(out_dir, "test_biotin_read_rank_summary.csv"))

biotin_compare <- biotin_summary %>%
  select(label, adt, total_reads_shared_cells, rank_shared_cells) %>%
  pivot_wider(
    names_from = label,
    values_from = c(total_reads_shared_cells, rank_shared_cells)
  )

write_csv(biotin_compare, file.path(out_dir, "test_biotin_before_after_comparison.csv"))

# ----------------------------
# Plots
# ----------------------------

p_biotin <- biotin_summary %>%
  ggplot(aes(x = label, y = total_reads_shared_cells, fill = adt)) +
  geom_col(position = "dodge") +
  theme_bw(base_size = 12) +
  labs(
    title = "Biotin ADT reads before vs after",
    x = NULL,
    y = "Total reads in shared cells",
    fill = "Biotin feature"
  )

ggsave(
  file.path(out_dir, "test_biotin_reads_before_after.pdf"),
  p_biotin,
  width = 8,
  height = 5
)

biotin_summary <- biotin_summary %>%
  mutate(
    reads_per_cell_shared = total_reads_shared_cells / n_gex_cells
  )

p_biotin_per_cell <- biotin_summary %>%
  ggplot(
    aes(
      x = label,
      y = reads_per_cell_shared,
      fill = adt
    )
  ) +
  geom_col(position = "dodge") +
  theme_bw(base_size = 12) +
  labs(
    title = "Biotin ADT reads per cell before vs after",
    x = NULL,
    y = "Reads per shared cell",
    fill = "Biotin feature"
  )

ggsave(
  file.path(out_dir, "test_biotin_reads_per_cell_before_after.pdf"),
  p_biotin_per_cell,
  width = 8,
  height = 5
)

cat("\nDone.\n")
cat("Output written to:\n", out_dir, "\n\n")

cat("Biotin summary:\n")
print(biotin_summary)

# ============================================================
# PART B: biotin on the projected UMAP, per patient
# ============================================================
# Everything above reads the raw CITE-seq-Count matrices, which contain counts
# but no cell embeddings - there is nothing there to draw a UMAP on. This part
# therefore loads the pipeline's final object per run, which is the only place
# carrying both the DSB-normalised ADT and the BoneMarrowMap-projected UMAP.
#
# This replaces four lines that used to sit here calling VlnPlot() on `seu` with
# `dsb_markers`. Neither is ever defined in this script, so those lines could
# not run - the figure they were meant to make only ever existed as a slide
# image. They also used the `slot=` argument, deprecated in Seurat 5.

MARKER <- "biotin"
ASSAY  <- "CITE_DSB"

umap_dir <- file.path(out_dir, "biotin_umaps")
dir.create(umap_dir, recursive = TRUE, showWarnings = FALSE)

# The pipeline's final object for a run, e.g.
# results_nf/260820.../rds/11_final/LK4-GEX/rds/LK4_final.rds
final_rds_path <- function(run, label) {
  file.path("../../results_nf", run, "rds", "11_final",
            paste0(label, "-GEX"), "rds", paste0(label, "_final.rds"))
}

# The ADT feature name has been "biotin" and "Biotin" in different panel
# versions, so match case-insensitively rather than assuming.
find_marker <- function(features, marker) {
  hit <- features[grepl(paste0("^", marker, "$"), features, ignore.case = TRUE)]
  if (!length(hit)) hit <- features[grepl(marker, features, ignore.case = TRUE)]
  if (!length(hit)) NA_character_ else hit[1]
}

# Pull biotin plus the projected UMAP coordinates for one run, as a plain table.
biotin_umap_table <- function(run, label) {

  f <- final_rds_path(run, label)

  if (!file.exists(f)) {
    message("No final object for ", label, " - skipping: ", f)
    return(NULL)
  }

  message("Loading ", label, ": ", f)
  seu <- readRDS(f)

  if (!(ASSAY %in% Assays(seu))) {
    message("  no ", ASSAY, " assay in ", label, " - skipping")
    return(NULL)
  }

  mat  <- SeuratObject::GetAssayData(seu, assay = ASSAY, layer = "data")
  feat <- find_marker(rownames(mat), MARKER)

  if (is.na(feat)) {
    message("  no feature matching '", MARKER, "' in ", label, " - skipping")
    return(NULL)
  }

  red <- if ("umap_projected" %in% Reductions(seu)) "umap_projected" else "umap"
  message("  feature: ", feat, " | reduction: ", red, " | cells: ", ncol(seu))

  emb <- Embeddings(seu, red)

  # predicted_CellType_Broad may be absent if the object predates annotation,
  # so fall back to NA rather than failing the whole run.
  ct <- if ("predicted_CellType_Broad" %in% colnames(seu@meta.data)) {
    as.character(seu$predicted_CellType_Broad)
  } else {
    rep(NA_character_, ncol(seu))
  }

  out <- tibble(
    run      = run,
    label    = label,
    cell     = colnames(seu),
    UMAP_1   = emb[, 1],
    UMAP_2   = emb[, 2],
    value    = as.numeric(mat[feat, ]),
    sample   = as.character(seu$sample_name),
    celltype = ct
  ) %>%
    filter(!is.na(sample), sample != "")

  rm(seu, mat, emb); gc(verbose = FALSE)
  out
}

umap_data <- purrr::pmap_dfr(
  list(run_tbl$run, run_tbl$label),
  biotin_umap_table
)

if (nrow(umap_data)) {

  # Clip within a run at the 5th/95th percentile, so one bright cell cannot
  # flatten the panel, and so every patient in that run shares one scale and can
  # actually be compared against the others.
  umap_data <- umap_data %>%
    group_by(run) %>%
    mutate(
      lo = quantile(value, 0.05, na.rm = TRUE),
      hi = quantile(value, 0.95, na.rm = TRUE),
      value_clip = pmin(pmax(value, lo), hi)
    ) %>%
    ungroup()

  # One figure per run, faceted by patient.
  for (lab in unique(umap_data$label)) {

    d <- umap_data %>% filter(label == lab)

    p <- ggplot(d, aes(UMAP_1, UMAP_2, colour = value_clip)) +
      geom_point(size = 0.15) +
      facet_wrap(~ sample, nrow = 1) +
      scale_colour_gradientn(colours = c("grey90", "#FDB863", "#E66101", "#B2182B")) +
      theme_bw(base_size = 11) +
      theme(panel.grid = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank()) +
      labs(title = paste0(lab, ": ", MARKER, " on the projected UMAP"),
           subtitle = "one colour scale across patients within the run; clipped at the 5th/95th percentile",
           colour = ASSAY, x = "Projected UMAP 1", y = "Projected UMAP 2")

    n_panels <- length(unique(d$sample))
    ggsave(file.path(umap_dir, paste0(lab, "_biotin_umap_per_patient.pdf")),
           p, width = max(6, 3.6 * n_panels), height = 4.2, limitsize = FALSE)

    message("wrote ", lab, "_biotin_umap_per_patient.pdf (", n_panels, " patients)")
  }

  # Per-patient medians, which is the number that says whether the labelling
  # worked in this run compared with the previous ones.
  biotin_by_patient <- umap_data %>%
    group_by(run, label, sample) %>%
    summarise(n_cells = n(),
              median_biotin = round(median(value, na.rm = TRUE), 3),
              pct_above_zero = round(100 * mean(value > 0, na.rm = TRUE), 1),
              .groups = "drop") %>%
    arrange(label, desc(median_biotin))

  write_csv(biotin_by_patient, file.path(umap_dir, "biotin_median_by_patient.csv"))

  # ----------------------------------------------------------
  # Biotin by broad cell type, per sample
  # ----------------------------------------------------------
  # Cell type order comes from the project's shared palette definition, so the
  # y axis reads the same way as every other cell type figure in the project.
  source("../lab_archives/7.Benchmarking-cell_type_annotation/00.celltype_palette.R")

  MIN_CELLS <- 10

  biotin_by_celltype <- umap_data %>%
    filter(!is.na(celltype), celltype != "") %>%
    group_by(run, label, sample, celltype) %>%
    summarise(n_cells = n(),
              mean_biotin = mean(value, na.rm = TRUE),
              median_biotin = median(value, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(across(c(mean_biotin, median_biotin), ~ round(.x, 3)))

  write_csv(biotin_by_celltype,
            file.path(umap_dir, "biotin_by_celltype_per_sample.csv"))

  # A mean over a handful of cells is noise, not a measurement - mask those
  # rather than colouring them as if they were comparable.
  plot_df <- biotin_by_celltype %>%
    mutate(mean_plot = ifelse(n_cells >= MIN_CELLS, mean_biotin, NA_real_))

  present <- unique(plot_df$celltype)
  ct_levels <- c(intersect(celltype_order, present), setdiff(present, celltype_order))
  plot_df$celltype <- factor(plot_df$celltype, levels = ct_levels)

  lim <- max(abs(plot_df$mean_plot), na.rm = TRUE)

  # Diverging scale centred on zero: DSB puts the background at zero, so the
  # sign says whether a population is above or below background.
  p_ct <- ggplot(plot_df, aes(sample, celltype, fill = mean_plot)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(. ~ label, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim),
                         na.value = "grey85") +
    theme_bw(base_size = 11) +
    labs(title = paste0("Mean ", MARKER, " by broad cell type, per sample"),
         subtitle = paste0("DSB values, background at zero. Grey = fewer than ",
                           MIN_CELLS, " cells in that sample."),
         x = NULL, y = NULL, fill = paste0("mean\n", MARKER)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())

  ggsave(file.path(umap_dir, "biotin_by_celltype_per_sample_heatmap.pdf"),
         p_ct, width = 12, height = 7)

  # The same numbers as points, which reads better for spotting a cell type
  # that behaves consistently across every sample.
  p_ct_dot <- plot_df %>%
    filter(!is.na(mean_plot)) %>%
    ggplot(aes(mean_plot, celltype, colour = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_point(size = 2, alpha = 0.8) +
    scale_colour_brewer(palette = "Set2") +
    theme_bw(base_size = 11) +
    labs(title = paste0("Mean ", MARKER, " by broad cell type"),
         subtitle = "one point per sample; dashed line is DSB background",
         x = paste0("Mean ", MARKER, " (", ASSAY, ")"), y = NULL, colour = NULL) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())

  ggsave(file.path(umap_dir, "biotin_by_celltype_dotplot.pdf"),
         p_ct_dot, width = 9, height = 7)

  cat("\nBiotin by cell type - top and bottom, pooled across samples:\n")
  print(as.data.frame(
    biotin_by_celltype %>%
      filter(n_cells >= MIN_CELLS) %>%
      group_by(celltype) %>%
      summarise(n_samples = n(),
                mean_biotin = round(mean(mean_biotin), 3),
                .groups = "drop") %>%
      arrange(desc(mean_biotin))
  ))

  p_med <- ggplot(biotin_by_patient,
                  aes(reorder(sample, median_biotin), median_biotin, fill = label)) +
    geom_col(width = 0.75) +
    coord_flip() +
    facet_grid(label ~ ., scales = "free_y", space = "free_y") +
    theme_bw(base_size = 11) +
    labs(title = paste0("Median ", MARKER, " per patient, all runs"),
         x = NULL, y = paste0("Median ", MARKER, " (", ASSAY, ")"), fill = NULL) +
    theme(legend.position = "none")

  ggsave(file.path(umap_dir, "biotin_median_by_patient_all_runs.pdf"),
         p_med, width = 9, height = 7)

  cat("\nBiotin per patient:\n")
  print(as.data.frame(biotin_by_patient))

} else {
  message("No runs yielded biotin + UMAP data.")
}

cat("\nDone.\n")
cat("Read-rank outputs:", out_dir, "\n")
cat("UMAP outputs:     ", umap_dir, "\n")
