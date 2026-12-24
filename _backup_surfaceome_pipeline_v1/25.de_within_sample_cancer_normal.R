#!/usr/bin/env Rscript

# Within-sample cancer-vs-normal pseudobulk DE, per AML patient (donor),
# RESTRICTED to that patient's candidate surface-gene list from
# 24.leucegene_reference_and_candidate_genes.R - not genome-wide. See that
# script's header comment for why: testing genome-wide then post-hoc
# filtering by surface evidence doesn't control the false-positive rate in
# the space that matters, given how heterogeneous AML samples are.
# Pre-restricting to a smaller, Leucegene-motivated candidate list before
# testing is the fix.
#
# Reuses established project patterns:
#   - numbat_malignancy / copykat_malignancy derivation (CNV_aberrant /
#     CNV_neutral / Not_called) exactly as in 12c.compare_numbat_copykat.R
#   - make_pseudobulk_from_cells() + fixed-dispersion edgeR exactTest
#     (BCV = 0.4) exactly as in 17.differential_expression.rmd - still
#     appropriate here since we only ever have one pseudobulk sample per
#     group for our own data (unlike Leucegene's cluster DE, which has
#     real replicates and uses proper dispersion estimation instead).
#
# Only cells where numbat AND copykat AGREE are used for the cancer/normal
# grouping (i.e. only "Both_CNV_aberrant" vs "Both_CNV_neutral") - cells the
# two callers disagree on, or that either caller didn't confidently call,
# are dropped rather than guessed at.
#
# normal-01 is excluded (it's already all-normal, there's no cancer/normal
# split to make within it).

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(tidyverse)
  library(data.table)
  library(edgeR)
})

# ----------------------------
# Paths / settings
# ----------------------------

proj <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"
run  <- "260528_VH01624_464_222K7VKNX"
sample_short <- "LK2"

annotation_dir <- file.path(proj, "results/seurat_annotated", run)
seurat_rds     <- file.path(annotation_dir, "demux_singlets_annotated_seurat.rds")
candidate_dir  <- file.path(proj, "results/leucegene_reference/candidate_genes_by_patient")

out_dir <- file.path(proj, "results/differential_expression/within_sample")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

aml_donors <- c("HBDN498-TP53", "APOP576-TP53", "HBDN376-TP53")

bcv <- 0.4

# ----------------------------
# Helpers (same as 17.differential_expression.rmd)
# ----------------------------

make_pseudobulk_from_cells <- function(count_mat, cells) {
  cells <- intersect(cells, colnames(count_mat))
  if (length(cells) == 0) return(NULL)
  Matrix::rowSums(count_mat[, cells, drop = FALSE])
}

run_edgeR_exact <- function(count_mat, group_vec, bcv = 0.4) {
  group_vec <- factor(group_vec, levels = c("normal", "cancer"))

  dge <- edgeR::DGEList(counts = count_mat, group = group_vec)
  keep <- edgeR::filterByExpr(dge, group = group_vec)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)

  et <- edgeR::exactTest(dge, pair = c("normal", "cancer"), dispersion = bcv^2)

  edgeR::topTags(et, n = Inf)$table %>%
    rownames_to_column("gene") %>%
    as_tibble()
}

# Same case_when derivation as 12c.compare_numbat_copykat.R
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
DefaultAssay(seu) <- "RNA"

if (inherits(seu[["RNA"]], "Assay5")) {
  seu <- JoinLayers(seu, assay = "RNA")
}

counts <- GetAssayData(seu, assay = "RNA", layer = "counts")

all_de_results <- list()
group_summary <- list()

for (donor in aml_donors) {

  message("\n=== ", donor, " ===")

  # ----------------------------
  # Candidate surface-gene list from 24.leucegene_reference_and_candidate_genes.R
  # (naming matches that script's patient_pb_list keys: <run>__<sample_name>)
  # ----------------------------

  candidate_file <- file.path(candidate_dir, paste0(run, "__", donor, "_candidate_surface_genes.csv"))

  if (!file.exists(candidate_file)) {
    message(
      "  No candidate gene list found for ", donor, " at ", candidate_file, " - ",
      "run 24.leucegene_reference_and_candidate_genes.R first. Skipping."
    )
    next
  }

  candidate_genes <- read_csv(candidate_file, show_col_types = FALSE) %>% pull(gene) %>% unique()

  if (length(candidate_genes) == 0) {
    message("  Candidate gene list for ", donor, " is empty - nothing to test. Skipping.")
    next
  }

  message("  Candidate surface genes to test: ", length(candidate_genes))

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
    )

  group_counts <- meta %>% count(group, name = "n_cells")
  print(group_counts)

  group_summary[[donor]] <- group_counts %>% mutate(donor = donor)

  cancer_cells <- meta %>% filter(group == "cancer") %>% pull(seurat_cell)
  normal_cells <- meta %>% filter(group == "normal") %>% pull(seurat_cell)

  if (length(cancer_cells) < 20 || length(normal_cells) < 20) {
    message("  Too few confidently-called cells in one group (need >=20 each) - skipping DE for ", donor, ".")
    next
  }

  pb_cancer <- make_pseudobulk_from_cells(counts, cancer_cells)
  pb_normal <- make_pseudobulk_from_cells(counts, normal_cells)

  pb_counts <- cbind(cancer = pb_cancer, normal = pb_normal)
  rownames(pb_counts) <- rownames(counts)

  # Restrict to the candidate surface-gene list before testing
  genes_present <- intersect(candidate_genes, rownames(pb_counts))
  message("  Candidate genes present in RNA assay: ", length(genes_present), " / ", length(candidate_genes))

  if (length(genes_present) < 3) {
    message("  Too few candidate genes present in the RNA assay - skipping DE for ", donor, ".")
    next
  }

  pb_counts_restricted <- pb_counts[genes_present, , drop = FALSE]

  de_res <- run_edgeR_exact(pb_counts_restricted, group_vec = c("cancer", "normal"), bcv = bcv) %>%
    mutate(
      donor = donor,
      direction = case_when(
        FDR < 0.05 & logFC >= 1  ~ "Up in cancer",
        FDR < 0.05 & logFC <= -1 ~ "Down in cancer",
        TRUE ~ "Not significant"
      )
    )

  write_csv(
    de_res,
    file.path(out_dir, paste0(donor, "_cancer_vs_normal_DE.csv"))
  )

  all_de_results[[donor]] <- de_res

  cat("  Up in cancer:", sum(de_res$direction == "Up in cancer"),
      " | Down in cancer:", sum(de_res$direction == "Down in cancer"), "\n")
}

write_csv(
  bind_rows(group_summary),
  file.path(out_dir, "cancer_normal_group_sizes_by_donor.csv")
)

if (length(all_de_results) > 0) {
  write_csv(
    bind_rows(all_de_results),
    file.path(out_dir, "all_donors_cancer_vs_normal_DE_combined.csv")
  )
}

cat("\nDone. Output directory:", out_dir, "\n")
