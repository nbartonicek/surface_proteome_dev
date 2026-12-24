#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 2.build_app.R
#
# Seurat object -> ShinyCellModular app directory.
#
#   prepShinyCellModular()  writes sc1conf.rds, sc1meta.rds, sc1gene.rds,
#                           sc1counts.h5, markergenes_lists.parquet
#   useShinyCellModular()   writes app.R and copies modules/ into APP_DIR
#
# Those prep artifacts are what 3.build_duckdb.R summarises, so the chat layer
# never has to open the Seurat object.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  # Seurat must be ATTACHED, not just installed: prepShinyCellModular() calls
  # Embeddings() unqualified, and Seurat is only in the package's Suggests.
  library(Seurat)
  library(ShinyCellModular)
})

DATASET <- Sys.getenv("SCM_DATASET", "pbmc5k")
OBJ_RDS <- file.path("data", sprintf("%s_seurat.rds", DATASET))
APP_DIR <- Sys.getenv("SCM_APP_DIR", "app")

stopifnot("Run 1.prepare_data.R first" = file.exists(OBJ_RDS))

# ----------------------------- prep -----------------------------------------
# do_markers   : per-resolution marker tables -> markergenes_lists.parquet
# do_umap3d    : needed by the cellinfo3D_* tabs
# do_counts_h5 : needed by the pseudobulk tab (and by our chat gene lookups)
#
# NOTE for LK1 (748k cells): do_markers across every resolution is the
# expensive step here. Run this once on a compute node, not interactively.
prepShinyCellModular(
  seurat_rds      = OBJ_RDS,
  out_dir         = APP_DIR,
  shiny_title     = sprintf("%s explorer", DATASET),
  assays_selected = "RNA",
  do_markers      = TRUE,
  do_umap3d       = TRUE,
  do_counts_h5    = TRUE,
  verbose         = TRUE
)

# ----------------------------- app ------------------------------------------
useShinyCellModular(
  out_dir           = APP_DIR,
  data_type         = "RNA",
  overwrite_modules = TRUE,
  app_title         = sprintf("%s explorer", DATASET)
)

message("\n--- app dir ---")
print(list.files(APP_DIR, recursive = FALSE))
message("\nLaunch with:  shiny::runApp('", APP_DIR, "')")
