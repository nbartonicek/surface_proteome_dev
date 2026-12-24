#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 43.joint_dsb.R
#
# Re-runs DSB ONCE across all six runs - a single call with every run's cells
# and every run's background droplets pooled - and compares it with the
# pipeline's per-run DSB.
#
# Why: reports 36-38 showed that per-run DSB leaves a large, protein-specific
# difference in the POSITIVE peaks between runs (CD8 sits at ~24 in LK1 and
# ~2.6 in LK6) while the negative peaks are already pinned near zero. The dsb
# authors note that normalising all background droplets and cells together can
# be "highly concordant" with per-batch normalisation, and recommend trying
# both. This script settles which it is for this cohort.
#
# Mechanistic expectation, stated in advance so the test is honest: dsb step I
# subtracts per-protein AMBIENT BACKGROUND. Pooling background changes what is
# subtracted from every cell, which shifts the negative baseline; it does not
# obviously change a per-run staining GAIN. So the prediction is that joint
# DSB will NOT remove the positive-peak differences. The benchmark below is
# designed to show either way.
#
# Everything about the call matches nextflow/bin/cite_qc.R (denoise.counts,
# isotype controls, quantile clipping, background-droplet thresholds), so the
# only thing that differs is per-run versus joint.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dsb); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr)
})
set.seed(123)

# ---------------------------------------------------------------------------
# Project root. On the cluster this is the real /scratch path; on the Mac the
# same tree is the bioinf_scratch mount. Set it with the first argument or the
# AMGEN_PROJ environment variable, e.g.
#
#   sinteractive -c 4 --mem 64G -t 4:00:00
#   module load R                       # whichever R module the project uses
#   Rscript 43.joint_dsb_cluster.R /scratch/users/nbartonicek/projects/amgen
#
# The script stops immediately if the path or any input is missing rather than
# falling back to a guess.
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
PROJ <- if (length(args) >= 1) args[1] else Sys.getenv("AMGEN_PROJ", unset = NA)
#PROJ <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen"
if (is.na(PROJ) || !nzchar(PROJ))
  stop("Project root not set. Pass it as the first argument or set AMGEN_PROJ, e.g.\n",
       "  Rscript 43.joint_dsb_cluster.R /scratch/users/nbartonicek/projects/amgen")
if (!dir.exists(PROJ)) stop("Project root does not exist: ", PROJ)
message("Project root: ", PROJ)

OUT_DIR   <- file.path(PROJ, "results", "joint_dsb")
DSB_CACHE <- file.path(PROJ, "results", "DSB_normalisation", "cache")
RESULTS_NF <- file.path(PROJ, "results_nf")
for (d in c(DSB_CACHE, RESULTS_NF)) if (!dir.exists(d)) stop("Missing input directory: ", d)
dir.create(file.path(OUT_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()
EXCLUDE <- c("HBDN498-TP53", "normal-CD34-01", "MOLM13")

manifest <- tribble(
  ~run,  ~folder,                        ~sample,
  "LK1", "260522_VH01624_461_222JLJVNX", "LK1-GEX",
  "LK2", "260528_VH01624_464_222K7VKNX", "LK2-GEX",
  "LK3", "260717_VH01624_477_222KG22NX", "LK3-GEX",
  "LK4", "260820_VH01624_484_222KYVGNX", "LK4-GEX",
  "LK5", "260825_VH01624_486_222LJKFNX", "LK5-GEX",
  "LK6", "260903_VH01624_488_222LJHVNX", "LK6-GEX")

# Exactly the pipeline's reader (nextflow/bin/cite_qc.R): the antibody
# barcode sequence is stripped from each feature name and "-1" is appended to
# cell barcodes, so protein and cell names match the per-run DSB matrices and
# the two versions can be compared cell for cell.
# The project volume is a network mount that intermittently times out, so
# every read is retried before giving up.
# On the cluster the filesystem is local, so one attempt is enough; the retry
# is kept for the case where this is run against the Mac mount instead.
retry <- function(expr, times = as.integer(Sys.getenv("AMGEN_READ_RETRIES", "2")), wait = 20) {
  for (i in seq_len(times)) {
    r <- tryCatch(force(expr), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    message("  read failed (attempt ", i, "/", times, "): ", conditionMessage(r))
    if (i < times) Sys.sleep(wait)
  }
  stop("Giving up after ", times, " attempts")
}

read_citeseq <- function(dir, add_suffix = TRUE) {
  m <- readMM(file.path(dir, "matrix.mtx.gz"))
  barcodes <- data.table::fread(file.path(dir, "barcodes.tsv.gz"), header = FALSE)$V1
  features <- data.table::fread(file.path(dir, "features.tsv.gz"), header = FALSE)$V1
  features <- make.unique(gsub("-[ACGT]+$", "", features))
  if (add_suffix && !any(grepl("-1$", barcodes))) barcodes <- paste0(barcodes, "-1")
  rownames(m) <- features; colnames(m) <- barcodes
  m[!grepl("^unmapped$", rownames(m), ignore.case = TRUE), , drop = FALSE]
}

# Cells and metadata first, so each raw matrix can be split into cells and
# background in a single pass - the earlier version read every matrix twice,
# which doubled the traffic over the mount.
slim <- lapply(manifest$run, function(r) readRDS(file.path(DSB_CACHE, paste0("slim_", r, ".rds"))))
md <- bind_rows(lapply(slim, `[[`, "md"))
dsb_perrun <- do.call(cbind, lapply(slim, `[[`, "dsb")); colnames(dsb_perrun) <- md$cell
rm(slim); gc(verbose = FALSE)
md <- md %>% filter(!sample_name %in% EXCLUDE, !is.na(predicted_CellType_Broad)) %>%
  transmute(cell, donor = sample_name, run, celltype = predicted_CellType_Broad)
dsb_perrun <- dsb_perrun[, md$cell]

message("Reading raw ADT matrices (one pass per run) ...")
parts <- lapply(seq_len(nrow(manifest)), function(i) {
  r <- manifest$run[i]
  d <- file.path(RESULTS_NF, manifest$folder[i], "04_cite_seq_count", manifest$sample[i],
                 paste0("adt_counts_", r, "_raw"), "umi_count")
  if (!dir.exists(d)) stop("Raw ADT matrix not found: ", d)
  m <- retry(read_citeseq(d))
  colnames(m) <- paste0(r, "_", colnames(m))
  prot_size <- log10(Matrix::colSums(m) + 1)
  is_cell <- colnames(m) %in% md$cell
  # The pipeline's own background definition, applied within each run.
  bg <- !is_cell & prot_size > 1.5 & prot_size < 4.0
  message("  ", r, ": ", nrow(m), " tags, ", sum(is_cell), " cells, ", sum(bg), " background droplets")
  out <- list(cells = m[, is_cell, drop = FALSE], background = m[, bg, drop = FALSE])
  rm(m); gc(verbose = FALSE)
  out
})
tags <- Reduce(intersect, lapply(parts, function(p) rownames(p$cells)))
message("Tags shared by all runs: ", length(tags))
cells_raw  <- do.call(cbind, lapply(parts, function(p) p$cells[tags, , drop = FALSE]))
background <- do.call(cbind, lapply(parts, function(p) p$background[tags, , drop = FALSE]))
rm(parts); gc(verbose = FALSE)
cells_raw <- cells_raw[, intersect(md$cell, colnames(cells_raw)), drop = FALSE]

message("Cells for joint DSB: ", ncol(cells_raw), " | background droplets: ", ncol(background))

# Same exclusions and options as the pipeline.
protein_max <- apply(cells_raw, 1, max)
low <- names(protein_max)[protein_max <= 5]
if (length(low)) { message("Dropping low-signal tags: ", paste(low, collapse = ", "))
  cells_raw <- cells_raw[!rownames(cells_raw) %in% low, ]; background <- background[!rownames(background) %in% low, ] }
isotypes <- grep("isotype|igg|control", rownames(cells_raw), ignore.case = TRUE, value = TRUE)
message("Isotype controls: ", length(isotypes))

# The joint DSB call is the expensive step (~1 h). It is cached, and the
# cache is reused only if its protein names match the per-run matrices -
# an earlier version wrote a matrix whose features still carried the
# antibody barcode suffix, which silently produced an empty comparison.
JOINT_PATH <- file.path(OUT_DIR, "joint_dsb_matrix.rds")
cached <- if (file.exists(JOINT_PATH)) readRDS(JOINT_PATH) else NULL
if (!is.null(cached) && length(intersect(rownames(cached$dsb_joint), rownames(dsb_perrun))) >= 50) {
  message("Reusing cached joint DSB matrix")
  joint <- cached$dsb_joint
} else {
message("Running joint DSB across all six runs ...")
joint <- DSBNormalizeProtein(
  cell_protein_matrix = as.matrix(cells_raw),
  empty_drop_matrix   = as.matrix(background),
  denoise.counts = TRUE,
  use.isotype.control = length(isotypes) > 0,
  isotype.control.name.vec = if (length(isotypes) > 0) isotypes else NULL,
  quantile.clipping = TRUE, quantile.clip = c(0.001, 0.999))
saveRDS(list(dsb_joint = joint, cells = md, isotypes = isotypes, background_n = ncol(background)), JOINT_PATH)
}

# --- benchmark: does joint DSB change the positive peaks? -------------------
common <- intersect(rownames(joint), rownames(dsb_perrun))
cm <- intersect(colnames(joint), colnames(dsb_perrun))
if (length(common) < 50 || length(cm) < 1000)
  stop("Name mismatch between joint and per-run DSB: ", length(common), " proteins, ", length(cm),
       " cells in common. Check the feature/barcode naming in read_citeseq().")
message("Comparing on ", length(common), " proteins x ", length(cm), " cells")
mj <- joint[common, cm]; mp <- dsb_perrun[common, cm]; mdc <- md %>% filter(cell %in% cm)

landmarks <- function(M, lab) {
  map_dfr(unique(mdc$run), function(r) {
    cs <- mdc$cell[mdc$run == r]
    tibble(version = lab, run = r, protein = common,
           neg = matrixStats::rowQuantiles(M[, cs, drop = FALSE], probs = 0.05),
           pos = matrixStats::rowQuantiles(M[, cs, drop = FALSE], probs = 0.95))
  })
}
lm_all <- bind_rows(landmarks(mp, "per-run DSB"), landmarks(mj, "joint DSB"))
write.csv(lm_all, file.path(OUT_DIR, "tables", "landmarks_per_run_vs_joint.csv"), row.names = FALSE)
cat("\n== spread of the NEGATIVE and POSITIVE landmarks across runs (median over proteins) ==\n")
print(lm_all %>% group_by(version, protein) %>%
        summarise(neg_sd = sd(neg), pos_sd = sd(pos), .groups = "drop") %>%
        group_by(version) %>% summarise(median_neg_sd = round(median(neg_sd), 3),
                                        median_pos_sd = round(median(pos_sd), 3), .groups = "drop") %>% as.data.frame())

# Donor-level run effect in the reference populations, same test as report 36.
REF <- c("CD4 Memory T", "CD8 Memory T", "Naive T", "NK", "B", "Late Erythroid")
run_var <- function(M) {
  k <- mdc %>% filter(celltype %in% REF) %>% mutate(key = paste(donor, celltype, sep = "||")) %>%
    group_by(key, run, celltype) %>% filter(n() >= 20) %>% summarise(cells = list(cell), .groups = "drop")
  med <- vapply(k$cells, function(cs) matrixStats::rowMedians(M[, cs, drop = FALSE]), numeric(nrow(M)))
  v <- vapply(setdiff(common, isotypes), function(p) {
    d <- tibble(value = med[match(p, common), ], run = k$run, celltype = k$celltype)
    a <- anova(lm(value ~ celltype + run, data = d)); ss <- setNames(a[["Sum Sq"]], rownames(a))
    unname(ss["run"] / sum(ss))
  }, numeric(1))
  median(v, na.rm = TRUE)
}
bench <- tibble(version = c("per-run DSB", "joint DSB"), run_variance_fraction = c(run_var(mp), run_var(mj)))
print(as.data.frame(bench))
write.csv(bench, file.path(OUT_DIR, "tables", "run_effect_per_run_vs_joint.csv"), row.names = FALSE)

key <- intersect(c("CD3", "CD8", "CD19", "CD14", "CD34", "c-Kit", "CD33", "CD123"), common)
cat("\n== positive landmark (95th percentile) per run, key markers ==\n")
print(lm_all %>% filter(protein %in% key) %>% select(version, run, protein, pos) %>%
        pivot_wider(names_from = run, values_from = pos) %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
        arrange(protein, version) %>% as.data.frame())
message("Done in ", round(difftime(Sys.time(), t_start, units = "mins"), 1), " min -> ", normalizePath(OUT_DIR))
print(sessionInfo())
