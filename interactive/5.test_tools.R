#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 5.test_tools.R
#
# Exercise the chat tab's query layer WITHOUT an LLM.
#
# The tools are just SQL over parquet, so they can be tested directly. This is
# the honest way to check the chat is grounded: if these return the right
# numbers, the LLM has correct facts to work with. If they don't, no amount of
# prompt tuning will save it.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(duckdb); library(DBI); library(hdf5r)
})

APP_DIR <- Sys.getenv("SCM_APP_DIR", "app")
PQ_DIR  <- file.path(APP_DIR, "parquet")
stopifnot("Run 3.build_duckdb.R first" = dir.exists(PQ_DIR))

con <- dbConnect(duckdb::duckdb())
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
for (f in list.files(PQ_DIR, pattern = "\\.parquet$", full.names = TRUE)) {
  dbExecute(con, sprintf("CREATE VIEW %s AS SELECT * FROM read_parquet('%s')",
                         tools::file_path_sans_ext(basename(f)), normalizePath(f)))
}

pass <- 0L; fail <- 0L
check <- function(label, ok, detail = "") {
  if (isTRUE(ok)) { pass <<- pass + 1L; cat(sprintf("  PASS  %s\n", label)) }
  else { fail <<- fail + 1L; cat(sprintf("  FAIL  %s  %s\n", label, detail)) }
}

top_groups <- function(feature, grouping = "cell_type", tbl = "expr_summary", n = 5) {
  dbGetQuery(con, sprintf(
    "SELECT \"group\", mean_expr, pct_expr FROM %s
      WHERE lower(feature)=lower(?) AND grouping=? ORDER BY mean_expr DESC LIMIT ?",
    tbl), list(feature, grouping, n))
}

cat("\n== dataset_info ==\n"); print(dbGetQuery(con, "SELECT * FROM dataset_info"))

# --- canonical marker sanity checks -----------------------------------------
# Each gene should top out in the cell type it actually marks.
cat("\n== marker -> expected cell type ==\n")
# PPBP/Platelet is deliberately absent: this dataset has no platelet cluster
# (PPBP is detected in <1% of cells everywhere), so asserting one would be
# testing a fiction. See the "absent lineage" check below.
expect <- list(MS4A1 = "B", CD8A = "CD8 T", LYZ = "CD14 Mono",
               GNLY = "NK", FCER1A = "DC")
for (g in names(expect)) {
  d <- top_groups(g)
  if (!nrow(d)) { check(g, FALSE, "feature not found"); next }
  hit <- grepl(expect[[g]], d$group[1], fixed = TRUE)
  # Rank alone is not enough: a gene expressed nowhere still has a top group.
  # Require the winner to actually express it.
  real <- d$pct_expr[1] >= 20
  check(sprintf("%-7s top = %-15s %5.1f%% cells (expect ~%s)",
                g, d$group[1], d$pct_expr[1], expect[[g]]),
        hit && real,
        if (!hit) sprintf("wrong group (got %s)", d$group[1])
        else sprintf("top group only %.1f%% expressing - not a real signal",
                     d$pct_expr[1]))
}

# --- absent lineage ----------------------------------------------------------
# A grounded chat must be able to say "not present". Confirm the platelet
# markers really are absent, so a claim to the contrary would be a hallucination.
cat("\n== absent lineage (platelets) ==\n")
plt <- dbGetQuery(con,
  "SELECT feature, max(pct_expr) AS max_pct FROM expr_summary
    WHERE grouping='cell_type' AND feature IN ('PPBP','PF4','ITGA2B','TUBB1')
    GROUP BY feature ORDER BY feature")
print(plt)
check("no platelet population in this dataset", all(plt$max_pct < 5),
      paste0("max pct = ", round(max(plt$max_pct), 1)))

# --- ADT / multimodal --------------------------------------------------------
cat("\n== ADT (surface protein) ==\n")
if ("adt_summary" %in% dbListTables(con)) {
  ab <- dbGetQuery(con, "SELECT DISTINCT feature FROM adt_summary ORDER BY feature")
  cat("  ", nrow(ab), " antibodies: ", paste(head(ab$feature, 12), collapse = ", "),
      " ...\n", sep = "")
  cd19 <- grep("CD19", ab$feature, value = TRUE)[1]
  if (!is.na(cd19)) {
    d <- top_groups(cd19, tbl = "adt_summary")
    print(d)
    check(sprintf("ADT %s tops in B cells", cd19), grepl("^B", d$group[1]),
          sprintf("got %s", d$group[1]))
  }
} else check("adt_summary present", FALSE, "no ADT table")

# --- RNA vs protein agreement -----------------------------------------------
# The multimodal question: does the protein agree with its transcript?
cat("\n== RNA vs ADT concordance ==\n")
# ADT features are named like "CD19-TotalSeqB", so match by prefix.
adt_top <- function(prefix) {
  dbGetQuery(con,
    "SELECT \"group\", mean_expr FROM adt_summary
      WHERE feature ILIKE ? AND grouping='cell_type'
      ORDER BY mean_expr DESC LIMIT 1", list(paste0(prefix, "-%")))
}
pairs <- list(c("MS4A1", "CD19"), c("CD8A", "CD8a"), c("CD14", "CD14"),
              c("FCGR3A", "CD16"), c("NCAM1", "CD56"))
for (p in pairs) {
  r <- top_groups(p[1]); a <- adt_top(p[2])
  if (!nrow(r) || !nrow(a)) next
  cat(sprintf("  RNA %-7s -> %-13s | ADT %-6s -> %-13s  %s\n",
              p[1], r$group[1], p[2], a$group[1],
              if (identical(r$group[1], a$group[1])) "agree" else "DIFFER"))
}

# --- diagnostic: is any label internally contradictory? ---------------------
# Two lineage-exclusive markers topping in the same group means the label is
# wrong, not that the biology is interesting.
cat("\n== label sanity: B vs Platelet markers ==\n")
print(dbGetQuery(con,
  "SELECT feature, \"group\", round(mean_expr,3) AS mean_expr,
          round(pct_expr,1) AS pct_expr
     FROM expr_summary
    WHERE grouping='cell_type' AND feature IN ('MS4A1','CD79A','PPBP','PF4')
      AND \"group\" IN ('B','Platelet')
    ORDER BY feature, \"group\""))

# --- proportions -------------------------------------------------------------
cat("\n== proportions (cell_type within donor) ==\n")
pr <- dbGetQuery(con, "SELECT * FROM proportions WHERE grouping='cell_type'
                        AND split_by='donor' ORDER BY split, pct DESC LIMIT 6")
print(pr)
tot <- dbGetQuery(con, "SELECT split, round(sum(pct),1) AS total FROM proportions
                         WHERE grouping='cell_type' AND split_by='donor' GROUP BY split")
check("proportions sum to 100% per split", all(abs(tot$total - 100) < 0.5),
      paste(capture.output(print(tot)), collapse = " "))

# --- markers -----------------------------------------------------------------
cat("\n== markers table ==\n")
cat("  columns:", paste(dbListFields(con, "markers"), collapse = ", "), "\n")
print(dbGetQuery(con, "SELECT * FROM markers LIMIT 3"))

# --- H5 single-gene read (the one non-DuckDB path) --------------------------
cat("\n== H5 expression read ==\n")
# NB: modules read sc1gexpr.h5 (layout grp/data), NOT sc1counts.h5, which is the
# sparse CSC file (counts/{i,p,x,dims,genes,cells}) used by the pseudobulk tab.
h5f  <- file.path(APP_DIR, "RNA", "sc1gexpr.h5")
gene_idx <- readRDS(file.path(APP_DIR, "RNA", "sc1gene.rds"))
if (file.exists(h5f)) {
  h5 <- H5File$new(h5f, mode = "r")
  v <- h5[["grp"]][["data"]]$read(args = list(gene_idx[["MS4A1"]], quote(expr = )))
  h5$close_all()
  check(sprintf("read MS4A1 from H5 (n=%d, mean=%.3f)", length(v), mean(v)),
        length(v) > 0 && is.numeric(v))
} else check("sc1counts.h5 present", FALSE)

# --- timing ------------------------------------------------------------------
cat("\n== query latency ==\n")
t <- system.time(for (i in 1:50) top_groups("MS4A1"))
cat(sprintf("  50 lookups in %.3fs  (%.1f ms each)\n",
            t[["elapsed"]], 1000 * t[["elapsed"]] / 50))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
quit(status = if (fail > 0) 1 else 0)
