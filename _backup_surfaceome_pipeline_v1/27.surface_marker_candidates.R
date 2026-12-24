#!/usr/bin/env Rscript

# Final combine/rank step. Unlike the first version of this pipeline, the
# candidate gene restriction already happened upstream in
# 24.leucegene_reference_and_candidate_genes.R (each patient/comparison was
# only ever tested against their Leucegene-cluster-derived, surface-evidence
# candidate list, not the whole transcriptome) - so this script doesn't
# need to filter anything further. It just combines the two DE outputs
# (25.de_within_sample_cancer_normal.R, 26.de_AML_vs_normal01.R), attaches
# surfaceome evidence-tier metadata for display, and ranks.

suppressPackageStartupMessages({
  library(tidyverse)
})

proj <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"

sig_file           <- file.path(proj, "results/surfaceome_signature/surfaceome_signature_gene_level.csv")
within_sample_file <- file.path(proj, "results/differential_expression/within_sample/all_donors_cancer_vs_normal_DE_combined.csv")
aml_normal_file    <- file.path(proj, "results/differential_expression/AML_vs_normal01/all_celltypes_AML_vs_normal01_DE_combined.csv")

out_dir <- file.path(proj, "results/differential_expression")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.05

# ----------------------------
# Load inputs
# ----------------------------

for (f in c(sig_file, within_sample_file, aml_normal_file)) {
  if (!file.exists(f)) {
    stop(
      "Missing required input: ", f, "\n",
      "Run 23.surfaceome_signature.R, 24.leucegene_reference_and_candidate_genes.R, ",
      "25.de_within_sample_cancer_normal.R, and 26.de_AML_vs_normal01.R first, in that order."
    )
  }
}

sig <- read_csv(sig_file, show_col_types = FALSE) %>%
  select(gene, evidence_tier, in_Knorr, in_Bordeleau, in_CSPA, CSPA_category, CD_name)

within_sample_de <- read_csv(within_sample_file, show_col_types = FALSE) %>%
  transmute(
    comparison_type = "within_sample_cancer_vs_normal",
    comparison_group = donor,
    gene, logFC, FDR, direction
  )

aml_normal_de <- read_csv(aml_normal_file, show_col_types = FALSE) %>%
  transmute(
    comparison_type = "AML_vs_normal01",
    comparison_group = celltype,
    gene, logFC, FDR, direction
  )

all_de <- bind_rows(within_sample_de, aml_normal_de)

# ----------------------------
# Attach surfaceome evidence-tier metadata and rank
# (every gene here was already pre-restricted to a candidate surface-gene
# list upstream, so this join is for display context, not filtering)
# ----------------------------

candidates <- all_de %>%
  filter(FDR < fdr_cutoff, !str_detect(direction, "^Not")) %>%
  left_join(sig, by = "gene") %>%
  mutate(
    evidence_tier = factor(
      evidence_tier,
      levels = c("High confidence", "MS-only", "CSPA-only")
    )
  ) %>%
  arrange(evidence_tier, FDR, desc(abs(logFC)))

write_csv(
  candidates,
  file.path(out_dir, "surface_marker_candidates.csv")
)

cat("Surface marker candidates by comparison type and evidence tier:\n")
print(
  candidates %>%
    count(comparison_type, evidence_tier, name = "n_genes") %>%
    arrange(comparison_type, evidence_tier)
)

cat("\nTop 20 candidates overall:\n")
print(
  candidates %>%
    select(comparison_type, comparison_group, gene, logFC, FDR, direction, evidence_tier, CD_name) %>%
    head(20)
)

# ----------------------------
# Per-gene summary (which candidates recur across multiple donors/celltypes)
# ----------------------------

recurring_candidates <- candidates %>%
  group_by(gene, comparison_type, evidence_tier) %>%
  summarise(
    n_comparison_groups = n_distinct(comparison_group),
    comparison_groups = paste(sort(unique(comparison_group)), collapse = ";"),
    best_FDR = min(FDR),
    max_abs_logFC = max(abs(logFC)),
    .groups = "drop"
  ) %>%
  arrange(desc(n_comparison_groups), best_FDR)

write_csv(
  recurring_candidates,
  file.path(out_dir, "surface_marker_candidates_recurring.csv")
)

cat("\nDone. Output directory:", out_dir, "\n")
