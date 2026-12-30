#!/usr/bin/env Rscript

# Shared helpers for the COMPOSITE doublet reports (28a, 28b).
#
# Extracted so the non-trivial logic - the ADT co-expression assay in
# particular - exists once rather than being copied per report and drifting.
# Sourced with a path relative to this script's folder, so both reports must
# be rendered from there.
#
# NOTE: 28a still carries its own copies of these; it predates this file and
# was left alone rather than refactored late. Folding it over is a pending
# tidy-up, not a behaviour change - the definitions here are lifted verbatim.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(Matrix)
})

# ---------------------------------------------------------------
# Shared cell-type palette. Sourced, never re-declared: a local copy without a
# "Stromal" entry silently drops stromal cells at the drawing step, because
# factor(levels = names(celltype_cols)) sets them to NA.
# ---------------------------------------------------------------
.palette_file <- file.path("..", "lab_archives", "7.Benchmarking-cell_type_annotation",
                           "00.celltype_palette.R")
if (file.exists(.palette_file)) {
  source(.palette_file)
} else {
  stop("Shared palette not found at ", .palette_file,
       " - render from this script's folder; do not re-declare colours.")
}

# ---------------------------------------------------------------
# Defensive reads - a missing file returns NULL rather than erroring, so a
# partially-run pipeline still renders. Same convention as 21.run_qc_report.Rmd.
# ---------------------------------------------------------------
safe_read_csv <- function(path, ...) {
  if (!file.exists(path)) return(NULL)
  suppressWarnings(read_csv(path, show_col_types = FALSE, ...))
}

count_lines <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  length(readLines(path))
}

# Tables written by R keep the barcode in an unnamed rowname column.
name_barcode_col <- function(df) {
  if (is.null(df)) return(NULL)
  if (!"barcode" %in% names(df) && names(df)[1] %in% c("", "...1", "X1")) {
    names(df)[1] <- "barcode"
  }
  df
}

composite_mode_dir <- function(composite_dir, run_id, sample, rna_source, adt_mode) {
  file.path(composite_dir, run_id, sample,
            paste0("rna_", rna_source), paste0("adt_", adt_mode))
}

# ---------------------------------------------------------------
# Load one (run, sample) worth of COMPOSITE calls plus the metadata joined in
# by script 28, and add the fine cell type from 08_annotate where it exists.
#
# COVERAGE NOTE: 08_annotate and the vireo/HTO demux both run on
# SCDBLFINDER.out.filtered_rds, so any cell scDblFinder called a doublet has
# NO fine cell type and NO genotype call. That is structural - those columns
# are NA for those cells by construction, not by accident.
# ---------------------------------------------------------------
load_composite_calls <- function(run_dir, sample, mode_dir, sample_id, run_id) {
  d <- name_barcode_col(safe_read_csv(
    file.path(mode_dir, "tables", "00_composite_calls_with_metadata.csv")))
  if (is.null(d) || nrow(d) == 0) return(NULL)

  annot <- name_barcode_col(safe_read_csv(
    file.path(run_dir, "08_annotate", sample, "tables",
              "cell_metadata_demux_ADT_BoneMarrowMap.csv")))
  if (!is.null(annot) && "predicted_CellType" %in% names(annot)) {
    d <- left_join(
      d,
      annot %>% select(barcode, predicted_CellType,
                       any_of(c("predicted_CellType_prob", "mapping_error_score"))),
      by = "barcode")
  }

  for (col in c("vireo_class", "hto_class", "predicted_CellType_Broad",
                "predicted_CellType", "predicted_CellType_prob",
                "mapping_error_score", "percent.mt", "scDblFinder.score",
                "sample_name")) {
    if (!col %in% names(d)) d[[col]] <- NA
  }
  if (!"scDblFinder.class" %in% names(d)) {
    warning(sample_id, ": scDblFinder.class missing - skipping")
    return(NULL)
  }

  d %>%
    mutate(
      sample_id = sample_id,
      run_id = run_id,
      scDblFinder_call = factor(tolower(as.character(scDblFinder.class)),
                                levels = c("singlet", "doublet")),
      COMPOSITE_ADT_call = factor(ifelse(composite_adt_class == 1, "doublet", "singlet"),
                                  levels = c("singlet", "doublet")),
      COMPOSITE_RNA_call = factor(ifelse(composite_rna_class == 1, "doublet", "singlet"),
                                  levels = c("singlet", "doublet")),
      COMPOSITE_joint_call = factor(ifelse(composite_class == 1, "doublet", "singlet"),
                                    levels = c("singlet", "doublet")),
      lineage = lineage_of(predicted_CellType_Broad),
      vireo_call = factor(ifelse(tolower(vireo_class) %in% c("singlet", "doublet"),
                                 tolower(vireo_class), NA),
                          levels = c("singlet", "doublet"))
    )
}

# ---------------------------------------------------------------
# "Impossible" surface-marker combinations: pairs that cannot coexist on one
# cell, so a droplet positive for both is physically a multiplet.
#
# Anchored on CD3/TCR_ab because AML blasts show lineage infidelity - aberrant
# CD7, CD56 and sometimes CD19 on myeloid blasts is well described, but CD3 is
# not part of that pattern. Read the per-pair breakdown rather than the pooled
# number when a pair involves CD19.
#
# CIRCULARITY WARNING: this assay is computed FROM the ADT matrix, and
# COMPOSITE's ADT modality makes its calls from that same matrix. It is
# therefore NOT independent evidence for an ADT-based caller - it is
# independent for RNA-based callers (scDblFinder, COMPOSITE RNA) only. Library
# size is the metric that stays independent for everyone.
# ---------------------------------------------------------------
EXCL_PAIRS <- list(
  c("CD3", "CD14"), c("CD3", "CD33"), c("CD3", "CD19"), c("CD3", "CD235ab"),
  c("TCR_ab", "CD14"), c("TCR_ab", "CD33"), c("TCR_ab", "CD19"),
  c("CD19", "CD14"), c("CD20", "CD14"), c("CD19", "CD33"),
  c("CD235ab", "CD19"), c("CD235ab", "CD33")
)

read_citeseq_counts <- function(dir) {
  mtx <- file.path(dir, "matrix.mtx.gz")
  if (!file.exists(mtx)) return(NULL)
  m <- Matrix::readMM(mtx)
  feats <- readLines(gzfile(file.path(dir, "features.tsv.gz")))
  bcs   <- readLines(gzfile(file.path(dir, "barcodes.tsv.gz")))
  rownames(m) <- sub("-[ACGT]+$", "", feats)
  colnames(m) <- ifelse(grepl("-1$", bcs), bcs, paste0(bcs, "-1"))
  m
}

# Per-cell impossible-pair flags for one sample. Positivity threshold is
# CLR > median + 2*MAD per marker, matching cite_qc.R's primary convention.
coexpression_for <- function(run_dir, sample, sample_short, sample_id, barcodes) {
  adt_dir <- file.path(run_dir, "04_cite_seq_count", sample,
                       paste0("adt_counts_", sample_short, "_raw"), "umi_count")
  adt_raw <- tryCatch(read_citeseq_counts(adt_dir), error = function(e) NULL)
  if (is.null(adt_raw)) return(NULL)

  pairs <- Filter(function(p) all(p %in% rownames(adt_raw)), EXCL_PAIRS)
  shared <- intersect(barcodes, colnames(adt_raw))
  if (length(pairs) == 0 || length(shared) == 0) return(NULL)

  adt <- as.matrix(adt_raw[, shared, drop = FALSE])
  adt <- adt[!rownames(adt) %in% "unmapped", , drop = FALSE]

  # Seurat's CLR, margin = 2 (across markers within each cell)
  clr <- apply(adt, 2, function(x) log1p(x / exp(sum(log1p(x[x > 0])) / length(x))))
  pos <- clr > apply(clr, 1, function(x) median(x, na.rm = TRUE) + 2 * mad(x, na.rm = TRUE))

  dp <- vapply(pairs, function(p) pos[p[1], ] & pos[p[2], ], logical(ncol(pos)))
  colnames(dp) <- vapply(pairs, paste, character(1), collapse = " + ")

  tibble::as_tibble(dp) %>%
    mutate(barcode = shared, sample_id = sample_id,
           n_impossible = rowSums(dp), any_impossible = rowSums(dp) > 0)
}

# ---------------------------------------------------------------
# Score one caller on the three signatures a real doublet set must show:
# roughly double the RNA, enrichment for impossible marker pairs, and
# confirmation by an orthogonal genotype call.
# ---------------------------------------------------------------
score_caller <- function(df, call_col, label) {
  d <- df %>% filter(!is.na(.data[[call_col]]))
  dbl <- d %>% filter(.data[[call_col]] == "doublet")
  sng <- d %>% filter(.data[[call_col]] == "singlet")
  if (nrow(dbl) == 0 || nrow(sng) == 0) return(NULL)
  tibble(
    Caller = label,
    n_doublets = nrow(dbl),
    Rate = nrow(dbl) / nrow(d),
    nCount_ratio = median(dbl$nCount_RNA, na.rm = TRUE) /
                   median(sng$nCount_RNA, na.rm = TRUE),
    imp_doublet = mean(dbl$any_impossible, na.rm = TRUE),
    imp_singlet = mean(sng$any_impossible, na.rm = TRUE),
    vireo_doublet = mean(dbl$vireo_call == "doublet", na.rm = TRUE),
    vireo_base = mean(d$vireo_call == "doublet", na.rm = TRUE)
  )
}
