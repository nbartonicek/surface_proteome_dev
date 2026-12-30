#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 05.finalise.R - put everything into ONE object and write the small tables
# the report reads.
#
# integrated_<TAG>.rds holds:
#   RNA              counts and log-normalised data
#   CITE_DSB_joint   protein, joint DSB, background = droplets not called a cell (main)
#   CITE_DSB_run     protein, the pipeline's per-run DSB (for reference)
#   umap / harmony   map of all cells
#   metadata         donor, run, genotype, cell type, CNV calls, stem_cluster
#                    and stem-map coordinates (NA for other cells)
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages(library(SeuratObject))

# Load the three branches; each must come from the same donor list.
obj  <- readRDS(file.path(CACHE_DIR, "rna_all_cells.rds"));   check_signature(obj@misc$integration$signature, "The all-cell map (step 02)")
stem <- readRDS(file.path(CACHE_DIR, "stem_progenitor.rds")); check_signature(stem@misc$integration$signature, "The stem map (step 04)")
dsb  <- lapply(c(empty = "empty", report53 = "report53"), function(v) {
  d <- readRDS(file.path(CACHE_DIR, paste0("joint_dsb_", v, ".rds"))); check_signature(d$signature, paste("Joint DSB", v, "(step 03)")); d })

# Protein layers. Cells without antibody counts are flagged, not filled in.
prot_cells <- intersect(colnames(obj), colnames(dsb$empty$dsb))
obj$has_protein <- colnames(obj) %in% prot_cells
message(sum(!obj$has_protein), " cells without protein data")
dsb_run <- do.call(cbind, lapply(RUNS, function(r) load_run(r)$dsb_run))
# A sparse container for dense values: Seurat's v5 assay requires it here.
obj[["CITE_DSB_joint"]] <- CreateAssay5Object(data = as(dsb$empty$dsb[, prot_cells], "CsparseMatrix"))
obj[["CITE_DSB_run"]]   <- CreateAssay5Object(data = as(dsb_run[, colnames(obj)], "CsparseMatrix"))

# Stem map: cluster and coordinates by cell name.
su <- Embeddings(stem, "umap"); m <- match(colnames(obj), colnames(stem))
stopifnot(all(colnames(stem) %in% colnames(obj)))
# unname(): Seurat fails on the NA names that non-stem cells would get here.
obj$stem_cluster <- unname(as.character(stem$stem_cluster)[m]); obj$stem_umap_1 <- unname(su[m, 1]); obj$stem_umap_2 <- unname(su[m, 2])
stopifnot(sum(!is.na(obj$stem_cluster)) == ncol(stem))

obj@misc$integration <- list(tag = TAG, signature = SIGNATURE, settings = CFG, donors = donors, made = format(Sys.time()),
  protein = "CITE_DSB_joint = one DSB over all runs, background from droplets not called a cell, no clipping. DSB 3 is not a valid cut-off on this scale.",
  dsb_background = lapply(dsb, `[[`, "background"), isotypes = dsb$empty$isotypes)
save_rds(obj, file.path(OUT_DIR, paste0("integrated_", TAG, ".rds")))

# --- Small tables for the report ------------------------------------------
um <- Embeddings(obj, "umap")
cells <- as_tibble(obj@meta.data) %>% mutate(cell = colnames(obj), umap_1 = um[, 1], umap_2 = um[, 2])

# Summed RNA counts: per donor over all stem/progenitor cells.
sum_counts <- function(counts, group) {
  g <- factor(group); s <- counts %*% sparse.model.matrix(~ 0 + g); colnames(s) <- levels(g); as.matrix(s)
}
is_stem <- which(cells$celltype %in% STEM_TYPES)
counts  <- LayerData(obj, assay = "RNA", layer = "counts")
pb_stem <- sum_counts(counts[, is_stem], cells$donor[is_stem])

# Protein: median per donor x cell type, for groups with enough cells.
pc <- cells %>% filter(has_protein) %>% group_by(donor, run, category, genotype_group, celltype) %>% filter(n() >= CFG$min_cells_protein) %>%
  summarise(n_cells = n(), cell = list(cell), .groups = "drop") %>% mutate(id = paste(donor, celltype, sep = "|"))
med <- vapply(pc$cell, function(k) apply(dsb$empty$dsb[, k], 1, median), numeric(nrow(dsb$empty$dsb))); colnames(med) <- pc$id
ct_mean <- sapply(split(cells$cell[cells$has_protein], cells$celltype[cells$has_protein]), function(k) rowMeans(dsb$empty$dsb[, k, drop = FALSE]))

# How well each lineage marker separates its own cell types from the rest
# (AUROC: 0.5 = no better than chance, 1 = perfect), for each DSB version.
# Marker-to-cell-type pairs are those of report 44.
map44 <- read.csv(file.path(PROJ, "results", "joint_dsb_qc", "tables", "marker_specificity_auroc.csv")) %>% distinct(marker, population)
auroc <- function(v, pos) { n1 <- sum(pos); n0 <- sum(!pos); (sum(rank(v)[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
vers <- list(`Joint, uncalled droplets` = dsb$empty$dsb, `Joint, report 53 background` = dsb$report53$dsb, `Per run (pipeline)` = dsb_run)
ctv  <- setNames(cells$celltype, cells$cell); rnv <- setNames(cells$run, cells$cell)
marker_check <- imap_dfr(vers, function(mat, nm) pmap_dfr(map44, function(marker, population) {
  if (!marker %in% rownames(mat)) return(NULL)
  map_dfr(RUNS, function(r) {
    k <- prot_cells[rnv[prot_cells] == r]; pos <- ctv[k] %in% strsplit(population, " / ")[[1]]
    if (sum(pos) < 20 || sum(!pos) < 20) return(NULL)
    v <- mat[marker, k]
    tibble(version = nm, marker, population, run = r, n_pos = sum(pos), auroc = auroc(v, pos), gap = median(v[pos]) - median(v[!pos]), background = median(v[!pos]))
  })
}))

# Run mixing among the 30 nearest neighbours of 20,000 random cells, before
# and after Harmony: effective number of runs (1 = own run only).
set.seed(CFG$seed); s <- sample(ncol(obj), min(20000, ncol(obj)))
eff_runs <- function(red) {
  nn <- RANN::nn2(Embeddings(obj, red)[s, 1:CFG$n_dims], k = 31)$nn.idx[, -1]
  lab <- matrix(cells$run[s][nn], nrow(nn)); 1 / rowSums(sapply(RUNS, function(r) rowMeans(lab == r)^2))
}
mixing <- tibble(celltype = cells$celltype[s], before = eff_runs("pca"), after = eff_runs("harmony"))

save_rds(list(signature = SIGNATURE, cells = cells, pb_stem = pb_stem, protein_groups = select(pc, -cell), protein_median = med,
              protein_celltype = ct_mean, isotypes = dsb$empty$isotypes, marker_check = marker_check, mixing = mixing,
              dsb_background = lapply(dsb, `[[`, "background"),
              biotin = if ("biotin" %in% rownames(dsb$empty$dsb)) tibble(cell = prot_cells, biotin = dsb$empty$dsb["biotin", prot_cells])),
         file.path(CACHE_DIR, "report_data.rds"))
message("Done: ", TAG)
