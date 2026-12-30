#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# tune_maps.R <all|stem> - compare ways of making the cell map and score each
# one, instead of choosing by eye. Run by hand when runs are added; it is not
# part of submit_integration.sh. Reads the objects of steps 02 and 04.
#
# Compared: variable genes (Seurat's default, or genes variable in several
# runs without nuisance genes), Harmony (none, run, run + donor at two
# strengths), number of dimensions and cluster resolution.
#
# Scores, all in the corrected PCA space because UMAP distances mislead:
#   silhouette   how close a cell is to its own cluster vs the next (-1 to 1)
#   purity       share of a cell's neighbours in its own cluster
#   stability    same clusters again after dropping 20% of cells (adjusted Rand)
#   type_purity  share of the 30 nearest neighbours with the same cell type
#   ari_type     agreement of clusters with cell types
#   runs/donors  effective number of runs/donors among 30 neighbours
#   one_donor    clusters with more than 90% of cells from one donor
#   elongation   long / short axis of a cluster on the UMAP (1 = round)
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
for (p in c("uwot", "bluster", "mclust")) if (!requireNamespace(p, quietly = TRUE)) stop("Package needed only by tune_maps.R is missing: ", p)
what <- commandArgs(trailingOnly = TRUE)[1]; stopifnot(what %in% c("all", "stem"))
set.seed(CFG$seed); options(future.globals.maxSize = Inf)

# A donor-balanced subset, so large donors do not decide the scores.
obj  <- readRDS(file.path(CACHE_DIR, c(all = "rna_all_cells.rds", stem = "stem_progenitor.rds")[[what]]))
keep <- unlist(lapply(split(colnames(obj), obj$donor), function(x) sample(x, min(length(x), if (what == "stem") 1000 else 800))))
md   <- obj@meta.data[keep, c("run", "donor", "celltype")]; counts <- LayerData(obj, assay = "RNA", layer = "counts")[, keep]
rm(obj); invisible(gc())
obj  <- NormalizeData(CreateSeuratObject(counts, meta.data = md), verbose = FALSE); rm(counts)

# The two sets of variable genes.
genes <- list(default = VariableFeatures(FindVariableFeatures(obj, nfeatures = CFG$n_hvg, verbose = FALSE)),
              consensus = consensus_hvg(LayerData(obj, layer = "counts"), md$run))
message(sum(genes$default %in% nuisance_genes(rownames(obj))), " of ", CFG$n_hvg, " default variable genes are nuisance genes")
pcs <- lapply(genes, function(f) Embeddings(RunPCA(ScaleData(obj, features = f, verbose = FALSE), features = f, npcs = CFG$n_pcs, verbose = FALSE), "pca"))

# Settings to compare: name, genes, Harmony variables, lambda, dimensions.
grid <- tribble(~genes, ~vars, ~lambda, ~dims,
  "default", "none", 0, 30,   "default", "run", 1, 30,   "default", "run+donor", 1, 30,
  "consensus", "none", 0, 30, "consensus", "run", 1, 30, "consensus", "run+donor", 1, 30, "consensus", "run+donor", 5, 30,
  "consensus", "run", 1, 20,  "consensus", "run+donor", 1, 20, "consensus", "run+donor", 5, 20)

eff_n <- function(nn, lab) 1 / rowSums(sapply(unique(lab), function(k) rowMeans(matrix(lab[nn] == k, nrow(nn)))^2))
# Elongation: spread along the long over the short axis, without the outer 10%.
elongation <- function(u, cl) median(vapply(split(seq_along(cl), cl), function(i) {
  if (length(i) < 50) return(NA_real_)
  d <- u[i, ]; r <- sqrt(rowSums(sweep(d, 2, apply(d, 2, median))^2)); e <- eigen(cov(d[r <= quantile(r, 0.9), ]))$values; sqrt(e[1] / e[2])
}, 0), na.rm = TRUE)

scores <- list(); maps <- list()
for (i in seq_len(nrow(grid))) {
  s <- grid[i, ]; v <- strsplit(s$vars, "+", fixed = TRUE)[[1]]
  e <- if (s$vars == "none") pcs[[s$genes]] else as.matrix(RunHarmony(pcs[[s$genes]], md, v, theta = rep(2, length(v)), lambda = rep(s$lambda, length(v)), verbose = FALSE))
  e <- e[, 1:s$dims]; rownames(e) <- rownames(md)
  nn <- RANN::nn2(e, k = 31)$nn.idx[, -1]; g <- FindNeighbors(e, verbose = FALSE)$snn
  u  <- uwot::umap(e, n_neighbors = 30, min_dist = 0.3, metric = "cosine", seed = CFG$seed)
  sub <- lapply(1:3, function(b) { set.seed(b); j <- sort(sample(nrow(e), 0.8 * nrow(e))); list(j = j, g = FindNeighbors(e[j, ], verbose = FALSE)$snn) })
  for (res in c(0.2, 0.4, 0.8)) {
    cl  <- FindClusters(g, resolution = res, verbose = FALSE)[, 1]
    top <- tapply(md$donor, cl, function(x) max(table(x)) / length(x))
    scores[[length(scores) + 1]] <- bind_cols(s, tibble(resolution = res, clusters = nlevels(cl), silhouette = mean(bluster::approxSilhouette(e, cl)$width),
      purity = mean(bluster::neighborPurity(e, cl)$purity),
      stability = mean(vapply(sub, function(x) mclust::adjustedRandIndex(FindClusters(x$g, resolution = res, verbose = FALSE)[, 1], cl[x$j]), 0)),
      type_purity = mean(matrix(md$celltype[nn] == md$celltype, nrow(nn))), ari_type = mclust::adjustedRandIndex(cl, md$celltype),
      runs = median(eff_n(nn, md$run)), donors = median(eff_n(nn, md$donor)), one_donor = sum(top > 0.9), elongation = elongation(u, cl)))
    if (res == 0.4) maps[[i]] <- tibble(genes = s$genes, vars = s$vars, lambda = s$lambda, dims = s$dims, cell = rownames(md), donor = md$donor, run = md$run, celltype = md$celltype, cluster = as.character(cl), umap_1 = u[, 1], umap_2 = u[, 2])
  }
  message(i, "/", nrow(grid), " done")
}
scores <- bind_rows(scores)
write.csv(scores, file.path(TAB_DIR, paste0("map_scores_", what, ".csv")), row.names = FALSE)
save_rds(maps, file.path(CACHE_DIR, paste0("map_tuning_", what, ".rds")))
print(as.data.frame(scores %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
