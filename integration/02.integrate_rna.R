#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 02.integrate_rna.R - merge the RNA of all runs into one object: normalise,
# 2,000 variable genes, PCA, Harmony on run, UMAP (recipe of script 32.1).
# Unused donors are removed first, so they cannot shape the map.
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
set.seed(CFG$seed)
options(future.globals.maxSize = Inf)

# Load each run and record how many cells each donor had before filtering.
x  <- lapply(RUNS, function(r) load_run(r)[c("md", "rna", "n_before")])
md <- bind_rows(lapply(x, `[[`, "md")); n_before <- bind_rows(lapply(x, `[[`, "n_before"))
write.csv(n_before, file.path(TAB_DIR, "cells_before_filtering.csv"), row.names = FALSE)

objs <- lapply(x, function(d) CreateSeuratObject(d$rna)); rm(x); invisible(gc())
obj  <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]
rm(objs); invisible(gc())
obj <- JoinLayers(obj)
stopifnot(identical(colnames(obj), md$cell))
obj <- AddMetaData(obj, md %>% select(-cell, -nCount_RNA, -nFeature_RNA) %>%
                     left_join(donors %>% select(donor, category, genotype_group, disease_state), by = "donor") %>%
                     mutate(genotype_group = as.character(genotype_group)) %>% `rownames<-`(md$cell))
stopifnot(!anyNA(obj$category), setequal(unique(obj$donor), DONORS))

# Embedding. scale.data is dropped after PCA: it is the largest object in
# memory and nothing later needs it (hence project.dim = FALSE).
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = CFG$n_hvg, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = CFG$n_pcs, verbose = FALSE)
obj[["RNA"]]$scale.data <- NULL; invisible(gc())
if (length(RUNS) > 1) {
  obj <- RunHarmony(obj, group.by.vars = "run", reduction.use = "pca", reduction.save = "harmony", project.dim = FALSE, verbose = FALSE)
} else stop("Integration needs at least two runs")
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:CFG$n_dims, reduction.name = "umap", verbose = FALSE)
obj@misc$integration <- list(signature = SIGNATURE, made = format(Sys.time()))
message(ncol(obj), " cells, ", length(DONORS), " donors, ", length(RUNS), " runs")
save_rds(obj, file.path(CACHE_DIR, "rna_all_cells.rds"))
