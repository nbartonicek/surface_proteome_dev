#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 55.joint_dsb_noclip.R
#
# Re-runs joint DSB (one DSB call over all six runs' cells and empty droplets
# pooled) exactly as 43.joint_dsb_cluster.R did, with ONE change: no quantile
# clipping.
#
# Why: report 53 found that joint DSB tightens the run-to-run differences of
# positive populations (CD19 5.6x -> 2.2x, CD16 4.3x -> 1.7x on the same
# cells), but that 43's clipping at the 0.1st/99.9th percentile was applied to
# the POOLED data, which puts a hard ceiling on every run (CD19 stopped at 4.9,
# with 13% of B cells at the cap). Clipping across runs is a cross-run
# operation that per-run DSB never did, so it is removed here; any display
# capping is done later, per plot.
#
# Everything else - reader, cell set, background-droplet definition, low-signal
# tag filter, isotype controls, denoise.counts - is identical to script 43, so
# the only difference between the two outputs is the clipping.
#
# Run from anywhere; pass the project root (or set AMGEN_PROJ):
#
#   Rscript 55.joint_dsb_noclip.R /path/to/projects/amgen
#
# Writes results/joint_dsb_noclip/joint_dsb_noclip_matrix.rds. The DSB call
# takes about an hour.
# ---------------------------------------------------------------------------

# Packages, as in script 43.
suppressPackageStartupMessages({
  library(dsb); library(Matrix); library(data.table); library(dplyr); library(tibble)
})
set.seed(123)

# Project root from the argument or AMGEN_PROJ; stop rather than guess.
args <- commandArgs(trailingOnly = TRUE)
PROJ <- if (length(args) >= 1) args[1] else Sys.getenv("AMGEN_PROJ", unset = NA)
if (is.na(PROJ) || !nzchar(PROJ))
  stop("Project root not set. Pass it as the first argument or set AMGEN_PROJ.")
if (!dir.exists(PROJ)) stop("Project root does not exist: ", PROJ)
message("Project root: ", PROJ)

OUT_DIR    <- file.path(PROJ, "results", "joint_dsb_noclip")
DSB_CACHE  <- file.path(PROJ, "results", "DSB_normalisation", "cache")
RESULTS_NF <- file.path(PROJ, "results_nf")
for (d in c(DSB_CACHE, RESULTS_NF)) if (!dir.exists(d)) stop("Missing input directory: ", d)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()
# Same exclusions as script 43 and report 53.
EXCLUDE <- c("HBDN498-TP53", "normal-CD34-01", "MOLM13")

# The six runs and their pipeline output folders (as script 43).
manifest <- tribble(
  ~run,  ~folder,                        ~sample,
  "LK1", "260522_VH01624_461_222JLJVNX", "LK1-GEX",
  "LK2", "260528_VH01624_464_222K7VKNX", "LK2-GEX",
  "LK3", "260717_VH01624_477_222KG22NX", "LK3-GEX",
  "LK4", "260820_VH01624_484_222KYVGNX", "LK4-GEX",
  "LK5", "260825_VH01624_486_222LJKFNX", "LK5-GEX",
  "LK6", "260903_VH01624_488_222LJHVNX", "LK6-GEX")

# Retry wrapper for reads over the Mac network mount, which intermittently
# times out; on the cluster's local filesystem the first attempt succeeds.
retry <- function(expr, times = as.integer(Sys.getenv("AMGEN_READ_RETRIES", "2")), wait = 20) {
  for (i in seq_len(times)) {
    r <- tryCatch(force(expr), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    message("  read failed (attempt ", i, "/", times, "): ", conditionMessage(r))
    if (i < times) Sys.sleep(wait)
  }
  stop("Giving up after ", times, " attempts")
}

# The pipeline's reader (nextflow/bin/cite_qc.R): antibody barcode stripped
# from feature names, "-1" appended to barcodes, so names match per-run DSB.
read_citeseq <- function(dir, add_suffix = TRUE) {
  m <- readMM(file.path(dir, "matrix.mtx.gz"))
  barcodes <- data.table::fread(file.path(dir, "barcodes.tsv.gz"), header = FALSE)$V1
  features <- data.table::fread(file.path(dir, "features.tsv.gz"), header = FALSE)$V1
  features <- make.unique(gsub("-[ACGT]+$", "", features))
  if (add_suffix && !any(grepl("-1$", barcodes))) barcodes <- paste0(barcodes, "-1")
  rownames(m) <- features; colnames(m) <- barcodes
  m[!grepl("^unmapped$", rownames(m), ignore.case = TRUE), , drop = FALSE]
}

# Cells: the verified per-run caches (report 53), same filters as script 43.
md <- bind_rows(lapply(manifest$run, function(r) readRDS(file.path(DSB_CACHE, paste0("slim_", r, ".rds")))$md)) %>%
  filter(!sample_name %in% EXCLUDE, !is.na(predicted_CellType_Broad)) %>%
  transmute(cell, donor = sample_name, run, celltype = predicted_CellType_Broad)

# Raw ADT per run, split into cells and background droplets in one pass.
# Background = non-cell droplets with log10(ADT UMI + 1) in (1.5, 4.0), the
# definition script 43 used (the pipeline additionally requires low RNA; kept
# as in 43 so this run differs from 43 only in clipping).
message("Reading raw ADT matrices ...")
parts <- lapply(seq_len(nrow(manifest)), function(i) {
  r <- manifest$run[i]
  d <- file.path(RESULTS_NF, manifest$folder[i], "04_cite_seq_count", manifest$sample[i],
                 paste0("adt_counts_", r, "_raw"), "umi_count")
  if (!dir.exists(d)) stop("Raw ADT matrix not found: ", d)
  m <- retry(read_citeseq(d))
  colnames(m) <- paste0(r, "_", colnames(m))
  prot_size <- log10(Matrix::colSums(m) + 1)
  is_cell <- colnames(m) %in% md$cell
  bg <- !is_cell & prot_size > 1.5 & prot_size < 4.0
  message("  ", r, ": ", nrow(m), " tags, ", sum(is_cell), " cells, ", sum(bg), " background droplets")
  out <- list(cells = m[, is_cell, drop = FALSE], background = m[, bg, drop = FALSE])
  rm(m); gc(verbose = FALSE)
  out
})
tags <- Reduce(intersect, lapply(parts, function(p) rownames(p$cells)))
cells_raw  <- do.call(cbind, lapply(parts, function(p) p$cells[tags, , drop = FALSE]))
background <- do.call(cbind, lapply(parts, function(p) p$background[tags, , drop = FALSE]))
rm(parts); gc(verbose = FALSE)
cells_raw <- cells_raw[, intersect(md$cell, colnames(cells_raw)), drop = FALSE]
message("Cells: ", ncol(cells_raw), " | background droplets: ", ncol(background))

# Same tag filter and isotype controls as the pipeline and script 43.
protein_max <- apply(cells_raw, 1, max)
low <- names(protein_max)[protein_max <= 5]
if (length(low)) {
  message("Dropping low-signal tags: ", paste(low, collapse = ", "))
  cells_raw <- cells_raw[!rownames(cells_raw) %in% low, ]; background <- background[!rownames(background) %in% low, ]
}
isotypes <- grep("isotype|igg|control", rownames(cells_raw), ignore.case = TRUE, value = TRUE)
message("Isotype controls: ", length(isotypes))

# The joint DSB call (~1 h). THE ONE CHANGE from script 43:
# quantile.clipping = FALSE, so no ceiling is set from the pooled data.
OUT_PATH <- file.path(OUT_DIR, "joint_dsb_noclip_matrix.rds")
message("Running joint DSB without clipping ...")
joint <- DSBNormalizeProtein(
  cell_protein_matrix = as.matrix(cells_raw),
  empty_drop_matrix   = as.matrix(background),
  denoise.counts = TRUE,
  use.isotype.control = length(isotypes) > 0,
  isotype.control.name.vec = if (length(isotypes) > 0) isotypes else NULL,
  quantile.clipping = FALSE)
saveRDS(list(dsb_joint = joint, cells = md, isotypes = isotypes, background_n = ncol(background),
             clipping = FALSE, made_by = "55.joint_dsb_noclip.R", made = format(Sys.time())), OUT_PATH)
message("Done in ", round(difftime(Sys.time(), t_start, units = "mins"), 1), " min -> ", OUT_PATH)
print(sessionInfo())
