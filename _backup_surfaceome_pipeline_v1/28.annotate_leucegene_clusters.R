#!/usr/bin/env Rscript

# Gives the unlabeled Leucegene clusters (0-9, from
# 24.leucegene_reference_and_candidate_genes.R's unsupervised clustering) a
# candidate biological interpretation, using data already computed rather
# than needing anything new: leucegene_cluster_DE_all_genes.csv (full-
# transcriptome marker genes per cluster vs rest) checked against
# well-established AML-subtype marker gene sets from the literature.
#
# This is a heuristic annotation aid, not a diagnosis - it flags which
# known AML-subtype signatures a cluster's top markers overlap with, so you
# have a starting hypothesis for what each cluster represents. The GEO
# public metadata (see 24's header) is too coarse (every sample is just
# "AML, Bone marrow") to do this instead.

suppressPackageStartupMessages({
  library(tidyverse)
})

proj <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"

cluster_de_file <- file.path(proj, "results/leucegene_reference/leucegene_cluster_DE_all_genes.csv")
out_dir <- file.path(proj, "results/leucegene_reference")

stopifnot(file.exists(cluster_de_file))

fdr_cutoff   <- 0.05
logfc_cutoff <- 1
top_n_markers <- 30

# ----------------------------
# Well-established AML-subtype marker gene sets (standard textbook/
# literature markers, not something that needs a data lookup - these are
# canonical driver/target genes for each subtype)
# ----------------------------

subtype_signatures <- list(
  "KMT2A-rearranged / NPM1-mutant (HOX-driven)" = c("HOXA9", "HOXA10", "MEIS1", "PBX3", "FLT3"),
  "CBF-AML t(8;21) RUNX1-RUNX1T1"                = c("RUNX1T1", "POU4F1", "KIT"),
  "CBF-AML inv(16) CBFB-MYH11"                   = c("MYH11", "CLEC5A"),
  "APL t(15;17) PML-RARA"                        = c("PML", "RARA", "ANXA1"),
  "EVI1/MECOM-rearranged"                        = c("MECOM", "GATA2"),
  "Monocytic (FAB M4/M5)"                        = c("LYZ", "CD14", "ITGAM", "CSF1R", "MAFB"),
  "Erythroid/megakaryocytic (FAB M6/M7)"         = c("GATA1", "GYPA", "HBB", "ITGA2B", "PF4"),
  "CEBPA-mutant / myeloid differentiation"       = c("CEBPA", "ELANE", "MPO")
)

# ----------------------------
# Load per-cluster markers
# ----------------------------

message("Loading cluster DE table: ", cluster_de_file)
cluster_de <- read_csv(cluster_de_file, show_col_types = FALSE)

top_markers_per_cluster <- cluster_de %>%
  filter(FDR < fdr_cutoff, logFC >= logfc_cutoff) %>%
  arrange(cluster, FDR) %>%
  group_by(cluster) %>%
  slice_head(n = top_n_markers) %>%
  ungroup()

write_csv(
  top_markers_per_cluster,
  file.path(out_dir, "leucegene_cluster_top_markers.csv")
)

# ----------------------------
# Score each cluster against each subtype signature: how many of that
# signature's genes appear among the cluster's top markers
# ----------------------------

cluster_ids <- sort(unique(top_markers_per_cluster$cluster))

signature_hits <- map_dfr(cluster_ids, function(cl) {
  cluster_markers <- top_markers_per_cluster %>% filter(cluster == cl) %>% pull(gene)

  map_dfr(names(subtype_signatures), function(sig_name) {
    sig_genes <- subtype_signatures[[sig_name]]
    hits <- intersect(sig_genes, cluster_markers)
    tibble(
      cluster = cl,
      signature = sig_name,
      n_signature_genes = length(sig_genes),
      n_hits = length(hits),
      hit_genes = paste(hits, collapse = ";"),
      hit_fraction = length(hits) / length(sig_genes)
    )
  })
}) %>%
  arrange(cluster, desc(hit_fraction))

write_csv(
  signature_hits,
  file.path(out_dir, "leucegene_cluster_subtype_signature_hits.csv")
)

# ----------------------------
# Candidate label per cluster: best-matching signature, if any real overlap
# ----------------------------

cluster_candidate_labels <- signature_hits %>%
  filter(n_hits > 0) %>%
  group_by(cluster) %>%
  slice_max(hit_fraction, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(cluster, best_matching_signature = signature, n_hits, hit_genes, hit_fraction)

no_match_clusters <- setdiff(cluster_ids, cluster_candidate_labels$cluster)
if (length(no_match_clusters) > 0) {
  cluster_candidate_labels <- bind_rows(
    cluster_candidate_labels,
    tibble(
      cluster = no_match_clusters,
      best_matching_signature = "No signature match (top markers don't overlap the curated list)",
      n_hits = 0, hit_genes = "", hit_fraction = 0
    )
  )
}

cluster_candidate_labels <- cluster_candidate_labels %>% arrange(cluster)

write_csv(
  cluster_candidate_labels,
  file.path(out_dir, "leucegene_cluster_candidate_labels.csv")
)

cat("Candidate biological label per Leucegene cluster:\n")
print(cluster_candidate_labels)

cat(
  "\nCaveat: this is a heuristic based on a curated list of well-known AML-",
  "subtype driver/target genes, not a formal classifier - treat these as ",
  "hypotheses to check against the actual patient's known clinical/molecular ",
  "features, not as a diagnosis.\n"
)

cat("\nDone. Output directory:", out_dir, "\n")
