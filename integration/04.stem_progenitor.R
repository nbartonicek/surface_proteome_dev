#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 04.stem_progenitor.R - separate map of the stem/progenitor cells, with
# clusters and their marker genes (recipe of script 44.1). Variable genes are
# chosen within these cells, so differences between them are not drowned out
# by T cells and monocytes.
# Cluster numbers belong to this object only. Never reuse numbers from
# scripts 44 or 50.
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
set.seed(CFG$seed)
options(future.globals.maxSize = Inf)

# Stem/progenitor cells of every run.
x <- lapply(RUNS, function(r) { d <- load_run(r); k <- d$md$celltype %in% STEM_TYPES; list(md = d$md[k, ], rna = d$rna[, k, drop = FALSE]) })
x <- x[vapply(x, function(d) nrow(d$md) > 0, TRUE)]
md <- bind_rows(lapply(x, `[[`, "md")); objs <- lapply(x, function(d) CreateSeuratObject(d$rna)); rm(x)
obj <- JoinLayers(merge(objs[[1]], objs[-1])); rm(objs); invisible(gc())
stopifnot(identical(colnames(obj), md$cell))
obj$run <- md$run; obj$donor <- md$donor; obj$celltype <- md$celltype

# Map and clusters (recipe in 00.config.R).
obj <- make_map(obj, "stem_cluster", CFG$stem_resolution)
write.csv(cluster_quality(obj, "stem_cluster"), file.path(TAB_DIR, "map_cluster_quality_stem.csv"), row.names = FALSE)

# Markers per cluster, one at a time: FindAllMarkers turns errors into
# warnings and once left an empty table behind. At most 500 cells per side.
Idents(obj) <- "stem_cluster"
markers <- map_dfr(levels(obj$stem_cluster), function(k) {
  if (sum(obj$stem_cluster == k) < 20) return(NULL)
  FindMarkers(obj, ident.1 = k, only.pos = TRUE, logfc.threshold = 0.5, min.pct = 0.25, max.cells.per.ident = 500, verbose = FALSE) %>%
    rownames_to_column("gene") %>% mutate(cluster = k)
})
if (nrow(markers) == 0) stop("No cluster markers found")
write.csv(markers, file.path(TAB_DIR, "stem_cluster_markers.csv"), row.names = FALSE)
obj@misc$integration <- list(signature = SIGNATURE, made = format(Sys.time()))
message(ncol(obj), " stem/progenitor cells, ", nlevels(obj$stem_cluster), " clusters")
save_rds(obj, file.path(CACHE_DIR, "stem_progenitor.rds"))
