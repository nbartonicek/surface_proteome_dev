#!/usr/bin/env Rscript

# Builds an unsupervised expression reference map from the Leucegene AML
# cohort (714 samples, RNA-seq read counts already downloaded to
# proteome/leucegene_transcriptome_readcounts.tsv - no re-download needed),
# clusters it, projects each of our own patients onto it, and - critically -
# uses Leucegene's own much larger sample size to run a real DE test
# (cluster vs rest, proper edgeR dispersion estimation) per expression
# neighborhood, filtered to genes with surface-proteome evidence. Each
# patient inherits their nearest neighborhood's candidate gene list.
#
# This exists specifically to fix a design flaw in the first version of
# this pipeline: testing DE genome-wide on our own (small, heterogeneous)
# AML samples and then post-hoc filtering by "is this anywhere in a large
# surface gene list" doesn't control the false-positive rate in the space
# that actually matters (surface genes) - the FDR correction was computed
# over the wrong hypothesis universe. Pre-restricting to a smaller,
# biologically-motivated candidate list *before* testing our own samples
# (in 25.de_within_sample_cancer_normal.R / 26.de_AML_vs_normal01.R) is the
# fix, and Leucegene's cluster-level DE (with real replicates, unlike our
# own single-pseudobulk-sample-per-group comparisons) is what generates
# that candidate list.
#
# Per explicit user direction: this does NOT require Leucegene's
# ethics-gated clinical/subtype metadata - plain unsupervised clustering of
# expression is enough. GEO's freely-public sample-characteristics fields
# (if available) are pulled as a light, best-effort annotation only and
# must not block the core deliverable if that lookup fails.

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(uwot)
})

# ----------------------------
# Paths
# ----------------------------

proj <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"

leucegene_file <- file.path(proj, "proteome/leucegene_transcriptome_readcounts.tsv")
sig_file       <- file.path(proj, "results/surfaceome_signature/surfaceome_signature_gene_level.csv")

runs <- c(
  "260423_VH01624_453_222HWMYNX",
  "260528_VH01624_464_222K7VKNX"
)

out_dir <- file.path(proj, "results/leucegene_reference")
candidate_dir <- file.path(out_dir, "candidate_genes_by_patient")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(candidate_dir, recursive = TRUE, showWarnings = FALSE)

n_hvg          <- 2000
n_pcs          <- 30
k_neighbors    <- 10
cluster_res    <- 0.8
fdr_cutoff     <- 0.05
logfc_cutoff   <- 1

# The Leucegene reference build (loading + PCA + clustering + within-cluster
# DE across 714 samples x ~57.7k genes) is by far the slowest part of this
# script - minutes, not seconds - and doesn't depend on anything
# patient-specific. Cache it and skip straight to the (cheap) patient
# projection step if nothing upstream has actually changed. Set
# FORCE_REBUILD_REFERENCE <- TRUE to force a fresh build regardless (e.g.
# after changing cluster_res, n_hvg, or n_pcs above - those aren't reflected
# in file mtimes, so the cache can't detect that kind of change on its own).
cache_file <- file.path(out_dir, "leucegene_reference_cache.rds")
FORCE_REBUILD_REFERENCE <- FALSE

# ----------------------------
# Helpers
# ----------------------------

make_pseudobulk_from_cells <- function(count_mat, cells) {
  cells <- intersect(cells, colnames(count_mat))
  if (length(cells) == 0) return(NULL)
  Matrix::rowSums(count_mat[, cells, drop = FALSE])
}

log2cpm <- function(count_mat) {
  cpm_mat <- edgeR::cpm(count_mat)
  log2(cpm_mat + 1)
}

# ----------------------------
# 0. Surfaceome signature (must exist - run 23.surfaceome_signature.R first)
# ----------------------------

stopifnot(file.exists(sig_file))
surfaceome_genes <- read_csv(sig_file, show_col_types = FALSE) %>% pull(gene) %>% unique()
message("Surfaceome signature genes available for filtering: ", length(surfaceome_genes))

# ----------------------------
# Decide whether the expensive Leucegene reference build actually needs to
# rerun, or whether the cached result from a previous run is still valid.
# ----------------------------

needs_rebuild <- FORCE_REBUILD_REFERENCE || !file.exists(cache_file)

if (!needs_rebuild) {
  cache_mtime <- file.info(cache_file)$mtime
  input_mtimes <- file.info(c(leucegene_file, sig_file))$mtime
  if (any(input_mtimes > cache_mtime, na.rm = TRUE)) {
    message("Leucegene input or surfaceome signature is newer than the cache - rebuilding.")
    needs_rebuild <- TRUE
  }
}

if (!needs_rebuild) {

  message("Loading cached Leucegene reference build from: ", cache_file)
  message("(delete this file, or set FORCE_REBUILD_REFERENCE <- TRUE above, to force a fresh build)")

  cached <- readRDS(cache_file)
  hvg                   <- cached$hvg
  pca_fit               <- cached$pca_fit
  umap_fit              <- cached$umap_fit
  leucegene_cluster_id  <- cached$leucegene_cluster_id
  leucegene_umap_df     <- cached$leucegene_umap_df
  cluster_de_all        <- cached$cluster_de_all
  cluster_candidate_genes <- cached$cluster_candidate_genes
  rm(cached)

  cat("Leucegene cluster sizes (cached):\n")
  print(table(leucegene_cluster_id))

  cat("\nCandidate surface genes per Leucegene cluster (cached):\n")
  print(cluster_candidate_genes %>% count(cluster, name = "n_candidate_genes"))

} else {

# ----------------------------
# 1. Load Leucegene readcounts, map Ensembl IDs -> gene symbols
# ----------------------------

stopifnot(file.exists(leucegene_file))
message("Loading Leucegene readcounts: ", leucegene_file)

leucegene_raw <- read_tsv(leucegene_file, show_col_types = FALSE)

if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  stop(
    "org.Hs.eg.db is required to map Leucegene's Ensembl gene IDs to gene ",
    "symbols (needed to match against our own Seurat object's gene symbols ",
    "and the surfaceome signature table). Install it in r_env: ",
    "BiocManager::install('org.Hs.eg.db')"
  )
}

ensembl_ids <- sub("\\..*$", "", leucegene_raw$ID)  # strip Ensembl version suffix

gene_symbols <- suppressMessages(
  AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = ensembl_ids,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
)

leucegene_counts_full <- leucegene_raw %>% select(-ID) %>% as.matrix()
rownames(leucegene_counts_full) <- gene_symbols
leucegene_counts_full <- leucegene_counts_full[!is.na(rownames(leucegene_counts_full)), , drop = FALSE]
# collapse duplicate symbols (multiple Ensembl IDs mapping to the same symbol) by summing
leucegene_counts_full <- rowsum(leucegene_counts_full, group = rownames(leucegene_counts_full))

message(
  "Leucegene matrix: ", nrow(leucegene_counts_full), " genes (symbol-mapped) x ",
  ncol(leucegene_counts_full), " samples"
)

# ----------------------------
# 2. Normalize + select highly variable genes (for PCA/clustering/UMAP only -
# the within-cluster DE below uses the FULL gene set, not just these HVGs,
# to avoid circularity between what defined the clusters and what gets
# tested for differential expression between them)
# ----------------------------

leucegene_log2cpm_full <- log2cpm(leucegene_counts_full)

gene_vars <- apply(leucegene_log2cpm_full, 1, var)
hvg <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_vars)))]

leucegene_hvg_mat <- leucegene_log2cpm_full[hvg, , drop = FALSE]

# ----------------------------
# 3. PCA, then unsupervised clustering (Seurat's own graph-based clustering
# applied directly to the PCA embedding, consistent with how clustering is
# done everywhere else in this project) + UMAP
# ----------------------------

message("Running PCA...")
pca_fit <- prcomp(t(leucegene_hvg_mat), center = TRUE, scale. = TRUE, rank. = n_pcs)

message("Clustering Leucegene samples (graph-based, on PCA embedding)...")
leucegene_neighbors <- Seurat::FindNeighbors(pca_fit$x, dims = seq_len(n_pcs), verbose = FALSE)
leucegene_clusters_raw <- Seurat::FindClusters(leucegene_neighbors$snn, resolution = cluster_res, verbose = FALSE)
leucegene_cluster_id <- setNames(as.character(leucegene_clusters_raw[, 1]), rownames(leucegene_clusters_raw))

cat("Leucegene cluster sizes:\n")
print(table(leucegene_cluster_id))

message("Running UMAP (with model retained for projection)...")
set.seed(1)
umap_fit <- uwot::umap(
  pca_fit$x,
  n_neighbors = 15,
  min_dist = 0.3,
  ret_model = TRUE
)

leucegene_umap_df <- tibble(
  sample = rownames(pca_fit$x),
  UMAP1 = umap_fit$embedding[, 1],
  UMAP2 = umap_fit$embedding[, 2],
  cluster = leucegene_cluster_id[rownames(pca_fit$x)]
)

write_csv(leucegene_umap_df, file.path(out_dir, "leucegene_umap_coordinates.csv"))

# ----------------------------
# 4. Best-effort GEO sample-characteristics pull (non-blocking)
#
# GSE232130 (not GSE49642, which is the old 2013 "part 1" series with only
# ~152 samples) is the correct accession - confirmed directly: its sample
# titles (e.g. "04H141") match our local sample-ID naming convention, and
# it has 691 samples, much closer to our 714 than GSE49642's 152.
#
# Set expectations though: GSE232130's public per-sample characteristics
# are minimal (checked directly - just "tissue: Bone marrow" and
# "cell type: Acute myeloid leukemia" for every sample), since the
# detailed subtype/karyotype/mutation data is the same ethics-gated
# clinical dataset flagged earlier - this pull mainly confirms sample
# identity/linkage, it won't meaningfully differentiate the clusters.
# GSE232130 is a SuperSeries (composed of sub-series, possibly split by
# platform), so gse may come back as a list with more than one element -
# combine pData across all of them rather than assuming gse[[1]] alone.
# ----------------------------

geo_meta <- NULL
if (requireNamespace("GEOquery", quietly = TRUE)) {
  geo_meta <- tryCatch({
    gse <- GEOquery::getGEO("GSE232130", GSEMatrix = TRUE, getGPL = FALSE)
    pdata_list <- lapply(gse, Biobase::pData)
    bind_rows(lapply(pdata_list, as_tibble, rownames = "geo_sample"))
  }, error = function(e) {
    message("GEO sample-characteristics lookup failed (non-blocking): ", conditionMessage(e))
    NULL
  })
} else {
  message("GEOquery not installed - skipping optional GEO sample-characteristics annotation.")
}

if (!is.null(geo_meta)) {
  write_csv(geo_meta, file.path(out_dir, "leucegene_GSE232130_sample_characteristics.csv"))
  message("Wrote GEO sample characteristics (", nrow(geo_meta), " rows) - note this series may not cover all 714 local samples.")
} else {
  message("No GEO metadata available - proceeding with unlabeled expression clusters only, as planned.")
}

# ----------------------------
# 5. Within-Leucegene DE per cluster (cluster vs rest), on the FULL gene
# set, using edgeR's standard dispersion estimation - unlike our own
# fixed-BCV=0.4 comparisons elsewhere in this project, Leucegene clusters
# have real replicates (many samples per group), so proper empirical-Bayes
# dispersion estimation applies here.
# ----------------------------

message("\nRunning within-Leucegene DE per cluster...")

cluster_levels <- sort(unique(leucegene_cluster_id))
cluster_de_list <- list()

for (cl in cluster_levels) {

  group_vec <- if_else(leucegene_cluster_id[colnames(leucegene_counts_full)] == cl, "in_cluster", "rest")
  n_in <- sum(group_vec == "in_cluster")

  if (n_in < 5 || n_in > (length(group_vec) - 5)) {
    message("  Cluster ", cl, ": skipping (n=", n_in, ", need >=5 in each group).")
    next
  }

  group_vec <- factor(group_vec, levels = c("rest", "in_cluster"))

  dge <- edgeR::DGEList(counts = leucegene_counts_full, group = group_vec)
  keep <- edgeR::filterByExpr(dge, group = group_vec)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  dge <- edgeR::estimateDisp(dge, design = model.matrix(~group_vec))

  et <- edgeR::exactTest(dge, pair = c("rest", "in_cluster"))

  de_res <- edgeR::topTags(et, n = Inf)$table %>%
    rownames_to_column("gene") %>%
    as_tibble() %>%
    mutate(cluster = cl)

  cluster_de_list[[cl]] <- de_res

  message("  Cluster ", cl, ": n=", n_in, ", significant markers=",
          sum(de_res$FDR < fdr_cutoff & abs(de_res$logFC) >= logfc_cutoff))
}

cluster_de_all <- bind_rows(cluster_de_list)
write_csv(cluster_de_all, file.path(out_dir, "leucegene_cluster_DE_all_genes.csv"))

# ----------------------------
# 6. Restrict each cluster's markers to surface-evidence genes -> candidate
# gene list per cluster
# ----------------------------

cluster_candidate_genes <- cluster_de_all %>%
  filter(FDR < fdr_cutoff, abs(logFC) >= logfc_cutoff, logFC > 0, gene %in% surfaceome_genes) %>%
  arrange(cluster, FDR)

write_csv(
  cluster_candidate_genes,
  file.path(out_dir, "leucegene_cluster_candidate_surface_genes.csv")
)

cat("\nCandidate surface genes per Leucegene cluster:\n")
print(cluster_candidate_genes %>% count(cluster, name = "n_candidate_genes"))

# ----------------------------
# Cache the expensive part so a rerun with unchanged inputs can skip
# straight past all of the above next time.
# ----------------------------

saveRDS(
  list(
    hvg = hvg,
    pca_fit = pca_fit,
    umap_fit = umap_fit,
    leucegene_cluster_id = leucegene_cluster_id,
    leucegene_umap_df = leucegene_umap_df,
    cluster_de_all = cluster_de_all,
    cluster_candidate_genes = cluster_candidate_genes
  ),
  cache_file
)
message("Cached Leucegene reference build to: ", cache_file)

} # end needs_rebuild

# ----------------------------
# 7. Patient pseudobulk from our own annotated Seurat objects
# ----------------------------

message("\nBuilding patient pseudobulk profiles...")

patient_pb_list <- list()

for (run in runs) {
  seurat_file <- file.path(proj, "results/seurat_annotated", run, "demux_singlets_annotated_seurat.rds")
  if (!file.exists(seurat_file)) {
    message("  Missing annotated object for ", run, " - skipping.")
    next
  }

  seu <- readRDS(seurat_file)
  DefaultAssay(seu) <- "RNA"
  if (inherits(seu[["RNA"]], "Assay5")) {
    seu <- JoinLayers(seu, assay = "RNA")
  }

  counts <- GetAssayData(seu, assay = "RNA", layer = "counts")

  for (sample_id in unique(seu$sample_name)) {
    cells_i <- colnames(seu)[seu$sample_name == sample_id]
    pb <- make_pseudobulk_from_cells(counts, cells_i)
    if (is.null(pb)) next
    names(pb) <- rownames(counts)
    patient_pb_list[[paste0(run, "__", sample_id)]] <- pb
  }

  rm(seu, counts)
}

if (length(patient_pb_list) == 0) {
  stop("No patient pseudobulk profiles could be built - check that the annotated Seurat objects exist.")
}

# ----------------------------
# 8. Project patient pseudobulk onto the Leucegene PCA/UMAP space
# ----------------------------

patient_counts_mat <- matrix(
  0, nrow = length(hvg), ncol = length(patient_pb_list),
  dimnames = list(hvg, names(patient_pb_list))
)
for (nm in names(patient_pb_list)) {
  pb <- patient_pb_list[[nm]]
  shared <- intersect(names(pb), hvg)
  patient_counts_mat[shared, nm] <- pb[shared]
}

patient_log2cpm <- log2cpm(patient_counts_mat)

# Center/scale using the Leucegene training data's own gene means/sds
# (not re-derived from the patients), matching how prcomp's own scaling
# would be applied to new data via predict().
patient_scores <- predict(pca_fit, newdata = t(patient_log2cpm))

patient_umap_coords <- uwot::umap_transform(patient_scores, umap_fit)

patient_umap_df <- tibble(
  sample = names(patient_pb_list),
  UMAP1 = patient_umap_coords[, 1],
  UMAP2 = patient_umap_coords[, 2]
)

# ----------------------------
# 9. Nearest-neighbor Leucegene samples per patient, and cluster assignment
# by majority vote among the k nearest neighbors (Euclidean distance in
# PCA space)
# ----------------------------

leucegene_pca_scores <- pca_fit$x

nearest_neighbors <- map_dfr(names(patient_pb_list), function(nm) {
  dists <- sqrt(rowSums(sweep(leucegene_pca_scores, 2, patient_scores[nm, ], "-")^2))
  ordered <- sort(dists)[seq_len(min(k_neighbors, length(dists)))]
  tibble(
    patient_sample = nm,
    leucegene_neighbor = names(ordered),
    rank = seq_along(ordered),
    distance = as.numeric(ordered),
    neighbor_cluster = leucegene_cluster_id[names(ordered)]
  )
})

write_csv(
  nearest_neighbors,
  file.path(out_dir, "patient_nearest_leucegene_neighbors.csv")
)

patient_cluster_assignment <- nearest_neighbors %>%
  count(patient_sample, neighbor_cluster, name = "n_votes") %>%
  group_by(patient_sample) %>%
  slice_max(n_votes, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(patient_sample, assigned_cluster = neighbor_cluster, n_votes, of_k = k_neighbors)

write_csv(
  patient_cluster_assignment,
  file.path(out_dir, "patient_leucegene_cluster_assignment.csv")
)

cat("\nPatient -> Leucegene cluster assignment:\n")
print(patient_cluster_assignment)

# ----------------------------
# 10. Export each patient's candidate surface-gene list (their assigned
# cluster's candidate genes) - this is what 25.de_within_sample_cancer_normal.R
# and 26.de_AML_vs_normal01.R test against, instead of the whole transcriptome.
# ----------------------------

for (i in seq_len(nrow(patient_cluster_assignment))) {

  patient_sample <- patient_cluster_assignment$patient_sample[i]
  assigned_cluster <- patient_cluster_assignment$assigned_cluster[i]

  candidates_i <- cluster_candidate_genes %>% filter(cluster == assigned_cluster)

  if (nrow(candidates_i) == 0) {
    message("Patient ", patient_sample, " (cluster ", assigned_cluster, "): no candidate surface genes found - DE steps will have nothing to test.")
  }

  write_csv(
    candidates_i,
    file.path(candidate_dir, paste0(patient_sample, "_candidate_surface_genes.csv"))
  )
}

# ----------------------------
# 11. Plot
# ----------------------------

p_umap <- ggplot() +
  geom_point(data = leucegene_umap_df, aes(x = UMAP1, y = UMAP2, color = cluster), size = 0.8, alpha = 0.6) +
  geom_point(data = patient_umap_df, aes(x = UMAP1, y = UMAP2), color = "black", size = 3, shape = 21, fill = "white") +
  ggrepel::geom_text_repel(data = patient_umap_df, aes(x = UMAP1, y = UMAP2, label = sample), size = 3) +
  theme_bw(base_size = 12) +
  labs(
    title = "Leucegene reference UMAP (colored by cluster) with patient pseudobulk projected (white circles)",
    x = "UMAP1", y = "UMAP2", color = "Leucegene\ncluster"
  )

ggsave(file.path(out_dir, "leucegene_umap_with_patients_and_clusters.pdf"), p_umap, width = 10, height = 7)
print(p_umap)

cat("\nDone. Output directory:", out_dir, "\n")
cat("Per-patient candidate gene lists:", candidate_dir, "\n")
