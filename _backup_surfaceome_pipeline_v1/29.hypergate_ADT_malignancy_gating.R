#!/usr/bin/env Rscript

# Data-driven flow-cytometry gating scheme design, applied to our own
# CITE-seq ADT data - directly inspired by Triana, Vonficht, Jopp-Saile et
# al. 2021 (Nat Immunol), "Single-cell proteo-genomic reference maps of the
# hematopoietic system enable the purification and massive profiling of
# precisely defined cell states". That paper used the hypergate algorithm
# (Becht et al. 2019, Bioinformatics) to automatically reverse-engineer
# minimal marker+threshold gating rules from single-cell proteo-genomic
# ground-truth labels, rather than relying on manually-curated panels.
#
# Unlike everything else in this pipeline (which works on the RNA layer),
# this uses the CITE_DSB assay - the actual measured surface protein data -
# together with per-cell malignancy labels we've already computed
# (numbat+copykat consensus, same derivation as
# 25.de_within_sample_cancer_normal.R) as the ground truth. For each AML
# patient, hypergate finds the minimal ADT marker combination and
# thresholds that best separate malignant from normal cells - a genuinely
# actionable answer to "what antibody panel would sort this patient's
# blasts", not just a differential expression list.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(tidyverse)
  library(data.table)
})

if (!requireNamespace("hypergate", quietly = TRUE)) {
  stop(
    "hypergate is required. Install it in r_env: install.packages('hypergate') ",
    "(CRAN package by Etienne Becht, https://github.com/ebecht/hypergate)."
  )
}

# ----------------------------
# Paths / settings
# ----------------------------

proj <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"
run  <- "260528_VH01624_464_222K7VKNX"
sample_short <- "LK2"

annotation_dir <- file.path(proj, "results/seurat_annotated", run)
seurat_rds     <- file.path(annotation_dir, "demux_singlets_annotated_seurat.rds")

out_dir <- file.path(proj, "results/adt_gating")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

aml_donors <- c("HBDN498-TP53", "APOP576-TP53", "HBDN376-TP53")
adt_assay  <- "CITE_DSB"

# ----------------------------
# Helpers (same malignancy-call derivation as 25.de_within_sample_cancer_normal.R,
# reused rather than re-derived, so the "cancer" ground truth is identical
# across the RNA-based DE pipeline and this ADT-based gating analysis)
# ----------------------------

derive_malignancy <- function(clone_or_call, source = c("numbat", "copykat")) {
  source <- match.arg(source)
  if (source == "numbat") {
    dplyr::case_when(
      clone_or_call %in% c("normal", "diploid", "neutral", "0") ~ "CNV_neutral",
      is.na(clone_or_call) | clone_or_call == "Unknown" ~ "Not_called",
      TRUE ~ "CNV_aberrant"
    )
  } else {
    dplyr::case_when(
      clone_or_call == "aneuploid" ~ "CNV_aberrant",
      clone_or_call == "diploid" ~ "CNV_neutral",
      is.na(clone_or_call) ~ "Not_called",
      TRUE ~ as.character(clone_or_call)
    )
  }
}

find_latest_clone_post <- function(numbat_dir) {
  if (!dir.exists(numbat_dir)) return(NA_character_)
  files <- list.files(numbat_dir, pattern = "^clone_post_\\d+\\.tsv$", full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) return(NA_character_)
  iterations <- as.integer(str_extract(basename(files), "\\d+"))
  files[which.max(iterations)]
}

# ----------------------------
# Load Seurat object once
# ----------------------------

stopifnot(file.exists(seurat_rds))
seu <- readRDS(seurat_rds)

if (!adt_assay %in% Assays(seu)) {
  stop(adt_assay, " assay not found in Seurat object. Available assays: ", paste(Assays(seu), collapse = ", "))
}

adt_data <- GetAssayData(seu, assay = adt_assay, layer = "data")
message("ADT markers available (", adt_assay, "): ", nrow(adt_data))
message(paste(rownames(adt_data), collapse = ", "))

all_gate_results <- list()
all_gate_info <- list()

for (donor in aml_donors) {

  message("\n=== ", donor, " ===")

  # numbat's own output directories are prefixed with sample_short (e.g.
  # "LK2_HBDN498-TP53"), not the bare donor name - confirmed directly
  # against results/seurat_annotated/<run>/numbat/ on disk.
  numbat_dir <- file.path(annotation_dir, "numbat", paste0(sample_short, "_", donor), "numbat_final")
  clone_file <- find_latest_clone_post(numbat_dir)

  # copykat_annotated/ under the old results/seurat_annotated/ tree only
  # exists for the LK1 run - for LK2, copykat was actually run through the
  # newer Nextflow pipeline (results_nf/<run>/09_copykat/<donor>/tables/) and
  # its output there is real and complete (confirmed directly). The merged
  # final Seurat object's own copykat_malignancy column is broken (only
  # "not.defined"/NA, a bug in the pipeline's merge step, not in copykat
  # itself) - reading the raw per-donor table directly sidesteps that.
  copykat_file <- file.path(
    proj, "results_nf", run, "09_copykat", donor, "tables", "copykat_prediction_with_metadata.csv"
  )

  if (is.na(clone_file) || !file.exists(copykat_file)) {
    message("  Missing numbat or copykat output for ", donor, " - skipping.")
    next
  }

  numbat_meta <- fread(clone_file) %>%
    mutate(
      cell = sub("-1$", "", cell),
      numbat_malignancy = derive_malignancy(clone_opt, "numbat")
    ) %>%
    select(cell, numbat_malignancy) %>%
    distinct(cell, .keep_all = TRUE)

  copykat_meta <- fread(copykat_file) %>%
    mutate(
      cell = sub("-1$", "", cell),
      copykat_malignancy = derive_malignancy(copykat_call, "copykat")
    ) %>%
    select(cell, copykat_malignancy) %>%
    distinct(cell, .keep_all = TRUE)

  donor_cells <- colnames(seu)[seu$sample_name == donor]
  donor_cells_stripped <- sub("-1$", "", donor_cells)

  meta <- tibble(seurat_cell = donor_cells, cell = donor_cells_stripped) %>%
    left_join(numbat_meta, by = "cell") %>%
    left_join(copykat_meta, by = "cell") %>%
    mutate(
      group = case_when(
        numbat_malignancy == "CNV_aberrant" & copykat_malignancy == "CNV_aberrant" ~ "cancer",
        numbat_malignancy == "CNV_neutral"  & copykat_malignancy == "CNV_neutral"  ~ "normal",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(group))

  group_counts <- meta %>% count(group, name = "n_cells")
  print(group_counts)

  if (sum(meta$group == "cancer") < 20 || sum(meta$group == "normal") < 20) {
    message("  Too few confidently-called cells in one group (need >=20 each) - skipping ", donor, ".")
    next
  }

  # ----------------------------
  # Build the ADT expression matrix (cells x markers) for this donor's
  # confidently-called cells, and the target gate_vector hypergate optimizes
  # a gate for.
  # ----------------------------

  xp <- t(as.matrix(adt_data[, meta$seurat_cell, drop = FALSE]))
  gate_vector <- meta$group
  names(gate_vector) <- meta$seurat_cell

  stopifnot(identical(rownames(xp), names(gate_vector)))

  message("  Running hypergate (target = cancer, n markers = ", ncol(xp), ")...")

  hg_out <- hypergate::hypergate(
    xp = xp,
    gate_vector = gate_vector,
    level = "cancer",
    verbose = FALSE
  )

  pheno_str <- hypergate::hgate_pheno(hg_out)
  rule_str  <- hypergate::hgate_rule(hg_out)
  info_tbl  <- hypergate::hgate_info(hg_out) %>% as_tibble() %>% mutate(donor = donor)

  cat("  Discovered gate (phenotype):", pheno_str, "\n")
  cat("  Discovered gate (thresholds):", rule_str, "\n")

  # ----------------------------
  # Evaluate purity/recall of the discovered gate against the actual
  # malignancy consensus labels (same evaluation logic the paper itself
  # uses - purity = fraction of gated cells that are truly cancer, recall
  # = fraction of true cancer cells captured by the gate)
  # ----------------------------

  predicted_in_gate <- hypergate::subset_matrix_hg(hg_out, xp)

  eval_df <- tibble(
    seurat_cell = rownames(xp),
    true_group = gate_vector,
    predicted_in_gate = predicted_in_gate
  )

  purity <- mean(eval_df$true_group[eval_df$predicted_in_gate] == "cancer")
  recall <- sum(eval_df$predicted_in_gate & eval_df$true_group == "cancer") / sum(eval_df$true_group == "cancer")

  cat("  Purity:", round(purity, 3), " | Recall:", round(recall, 3), "\n")

  result_row <- tibble(
    donor = donor,
    n_cancer_cells = sum(gate_vector == "cancer"),
    n_normal_cells = sum(gate_vector == "normal"),
    gate_phenotype = pheno_str,
    gate_rule = rule_str,
    purity = purity,
    recall = recall
  )

  all_gate_results[[donor]] <- result_row
  all_gate_info[[donor]] <- info_tbl

  write_csv(info_tbl, file.path(out_dir, paste0(donor, "_hypergate_info.csv")))
}

if (length(all_gate_results) > 0) {
  summary_tbl <- bind_rows(all_gate_results)
  write_csv(summary_tbl, file.path(out_dir, "hypergate_malignancy_gates_summary.csv"))

  cat("\n=== Summary: discovered ADT gates per patient ===\n")
  print(summary_tbl %>% select(donor, gate_phenotype, purity, recall))
}

if (length(all_gate_info) > 0) {
  write_csv(bind_rows(all_gate_info), file.path(out_dir, "hypergate_all_donors_info.csv"))
}

cat("\nDone. Output directory:", out_dir, "\n")
