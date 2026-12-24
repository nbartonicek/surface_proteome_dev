#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 3.build_duckdb.R
#
# Precompute the summaries the chat layer answers from, so that a question like
# "which cell type expresses CD19 most?" is a millisecond SQL scan instead of a
# pass over the expression matrix.
#
# The key scaling property: every summary table below is sized by
# (genes x cell types), NOT by number of cells. Going from 5k to 748k cells
# makes this script slower to BUILD (once, on a compute node) but does not make
# the resulting database bigger or the queries slower.
#
# Tables written:
#   cells             per-cell metadata + embedding coords   (cells x columns)
#   expr_summary      mean expr + pct expressing per group   (genes x groups)
#   adt_summary       same for the ADT/CITE assay            (proteins x groups)
#   proportions       cell counts per grouping x split       (small)
#   markers           marker gene tables from prep           (moderate)
#   dataset_info      schema description, for the LLM prompt (tiny)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(arrow)
  library(duckdb)
  library(DBI)
})

# base R only exports %||% from 4.4.0
if (!exists("%||%")) `%||%` <- function(x, y) if (is.null(x)) y else x

DATASET <- Sys.getenv("SCM_DATASET", "pbmc5k")
APP_DIR <- Sys.getenv("SCM_APP_DIR", "app")
OBJ_RDS <- file.path("data", sprintf("%s_seurat.rds", DATASET))
# (no persistent .duckdb - see the write section below)
PQ_DIR  <- file.path(APP_DIR, "parquet")

# Columns to summarise expression across. Add any grouping the chat should be
# able to reason over.
GROUPINGS <- strsplit(Sys.getenv("SCM_GROUPINGS", "cell_type,donor"), ",")[[1]]

stopifnot("Run 1.prepare_data.R first" = file.exists(OBJ_RDS))
dir.create(PQ_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

#' Mean expression and percent-expressing per group, via sparse matrix algebra.
#' Cost is O(nnz), so this stays practical at 748k cells.
group_summary <- function(mat, grp) {
  grp <- factor(grp)
  # cells x groups indicator
  G <- sparse.model.matrix(~ 0 + grp)
  colnames(G) <- levels(grp)
  n <- Matrix::colSums(G)

  sum_expr <- mat %*% G                      # genes x groups
  n_pos    <- (mat > 0) %*% G                # genes x groups

  mean_expr <- sweep(as.matrix(sum_expr), 2, n, "/")
  pct_expr  <- 100 * sweep(as.matrix(n_pos), 2, n, "/")

  data.table(
    feature   = rep(rownames(mat), times = ncol(mean_expr)),
    group     = rep(colnames(mean_expr), each = nrow(mean_expr)),
    mean_expr = as.vector(mean_expr),
    pct_expr  = as.vector(pct_expr)
  )
}

summarise_assay <- function(obj, assay, groupings) {
  if (!assay %in% Assays(obj)) return(NULL)
  mat <- GetAssayData(obj, assay = assay, layer = "data")
  if (!nrow(mat)) return(NULL)

  rbindlist(lapply(groupings, function(g) {
    if (!g %in% colnames(obj[[]])) {
      message("  skipping grouping '", g, "' (not in metadata)")
      return(NULL)
    }
    message("  ", assay, " x ", g, " ...")
    out <- group_summary(mat, obj[[]][[g]])
    out[, grouping := g]
    out[]
  }))
}

# ---------------------------------------------------------------------------
# load
# ---------------------------------------------------------------------------
message("Loading ", OBJ_RDS)
obj <- readRDS(OBJ_RDS)
meta <- as.data.table(obj[[]], keep.rownames = "cell_id")

GROUPINGS <- intersect(GROUPINGS, colnames(meta))
stopifnot("None of SCM_GROUPINGS are metadata columns" = length(GROUPINGS) > 0)
message("Groupings: ", paste(GROUPINGS, collapse = ", "))

# ---------------------------------------------------------------------------
# cells: metadata + embeddings
# ---------------------------------------------------------------------------
for (rd in Reductions(obj)) {
  emb <- Embeddings(obj, rd)
  k <- min(3L, ncol(emb))
  cn <- sprintf("%s_%d", rd, seq_len(k))
  meta[, (cn) := as.data.table(emb[cell_id, seq_len(k), drop = FALSE])]
}
message("cells: ", nrow(meta), " x ", ncol(meta))

# ---------------------------------------------------------------------------
# expression summaries
# ---------------------------------------------------------------------------
message("Summarising RNA ...")
expr_summary <- summarise_assay(obj, "RNA", GROUPINGS)

# Which assay holds the normalised antibody data. pbmc5k calls it "ADT"; the nf
# pipeline emits ADT_raw / ADT_CLR / CITE_DSB, and only the normalised ones are
# meaningful to average. Pick the first that exists.
ADT_ASSAY <- Sys.getenv("SCM_ADT_ASSAY", "")
if (!nzchar(ADT_ASSAY)) {
  ADT_ASSAY <- intersect(c("ADT", "ADT_CLR", "CITE_DSB", "ADT_raw"), Assays(obj))[1]
}
# NB: intersect()[1] yields NA (not NULL) when nothing matches, so %||% would
# not catch it.
message("Summarising ADT (assay: ",
        if (length(ADT_ASSAY) == 0 || is.na(ADT_ASSAY)) "none" else ADT_ASSAY, ") ...")
adt_summary <- if (!is.na(ADT_ASSAY)) summarise_assay(obj, ADT_ASSAY, GROUPINGS) else NULL
if (is.null(adt_summary)) message("  no antibody assay - skipping")

# ---------------------------------------------------------------------------
# proportions: counts for every grouping x every other grouping
# ---------------------------------------------------------------------------
proportions <- rbindlist(lapply(GROUPINGS, function(g) {
  rbindlist(lapply(GROUPINGS, function(s) {
    if (g == s) return(NULL)
    d <- meta[, .(n_cells = .N), by = c(g, s)]
    setnames(d, c(g, s), c("group", "split"))
    d[, `:=`(grouping = g, split_by = s)]
    d[, pct := 100 * n_cells / sum(n_cells), by = split]
    d[]
  }))
}))

# ---------------------------------------------------------------------------
# markers, from what prep already wrote
# ---------------------------------------------------------------------------
mk_file <- file.path(APP_DIR, "RNA", "markergenes_lists.parquet")
markers <- if (file.exists(mk_file)) {
  as.data.table(read_parquet(mk_file))
} else {
  message("No markergenes_lists.parquet - run 2.build_app.R with do_markers=TRUE")
  data.table()
}

# ---------------------------------------------------------------------------
# dataset_info: what the LLM is told exists
# ---------------------------------------------------------------------------
# NB: the column is `field`, not `key` - data.table() swallows a `key=` argument
# as its own parameter, and KEY is a reserved word in SQL.
dataset_info <- data.table(
  field = c("dataset", "n_cells", "n_genes", "assays", "groupings",
            "reductions", "built"),
  value = c(DATASET, nrow(meta), nrow(obj),
            paste(Assays(obj), collapse = ", "),
            paste(GROUPINGS, collapse = ", "),
            paste(Reductions(obj), collapse = ", "),
            as.character(Sys.time()))
)

# ---------------------------------------------------------------------------
# write parquet + duckdb
# ---------------------------------------------------------------------------
tabs <- list(cells = meta, expr_summary = expr_summary,
             adt_summary = adt_summary, proportions = proportions,
             markers = markers, dataset_info = dataset_info)
tabs <- Filter(function(x) !is.null(x) && nrow(x) > 0, tabs)

# Parquet is the ONLY on-disk artifact, deliberately.
#
# A persistent .duckdb file cannot be created on this SMB share: DuckDB needs
# file locks and the mount does not support them ("File locks are not supported
# for this file system"). Rather than special-casing the filesystem, the app
# opens an in-memory DuckDB and creates views over these Parquet files. DuckDB
# pushes filters down into Parquet, so lookups stay fast, and the artifacts
# stay portable to any filesystem.
for (nm in names(tabs)) {
  pq <- file.path(PQ_DIR, paste0(nm, ".parquet"))
  write_parquet(tabs[[nm]], pq)
  message(sprintf("  %-14s %8d rows  ->  %s (%.1f MB)",
                  nm, nrow(tabs[[nm]]), basename(pq), file.size(pq) / 1e6))
}

# Prove the query path the app will actually use.
con <- dbConnect(duckdb::duckdb())          # in-memory, no lock file
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
for (nm in names(tabs)) {
  dbExecute(con, sprintf(
    "CREATE VIEW %s AS SELECT * FROM read_parquet('%s')",
    nm, normalizePath(file.path(PQ_DIR, paste0(nm, ".parquet")))))
}

message("\nParquet written to ", PQ_DIR)
message("Views: ", paste(dbListTables(con), collapse = ", "))

# smoke test: the query the chat's top_expressing_groups tool runs
probe <- dbGetQuery(con,
  "SELECT feature, \"group\", round(mean_expr,3) AS mean_expr,
          round(pct_expr,1) AS pct_expr
     FROM expr_summary
    WHERE grouping = 'cell_type' AND feature = 'MS4A1'
    ORDER BY mean_expr DESC LIMIT 5")
message("\nSmoke test - MS4A1 (B cell marker) by cell_type:")
print(probe)
