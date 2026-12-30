#!/usr/bin/env Rscript

# 30b.numbat_alt_ref.R <ref_arm>
#
# Re-run numbat on HBDN557 with an alternative expression reference, keeping
# count_mat / df_allele / cell_annot byte-identical to what the pipeline used
# (loaded from the pipeline's own *_numbat_inputs_checked.rds). The reference
# is the ONLY variable.
#
#   ref_arm = pooled_lymphoid : T/NK/B cells pooled from all 4 LK4 donors,
#                               aggregated by cell type. Matches how the other
#                               three LK4 donors were run (internal lymphoid
#                               reference), so this is the consistency arm.
#   ref_arm = hbdn619_all     : every cell type from HBDN619, the confirmed
#                               normal in this run. Lineage-matched in-run
#                               reference - the strongest test.
#
# For the record, the pipeline run of HBDN557 used numbat::ref_hca (the HCA
# bone-marrow reference) because it fell below the 50-cell internal threshold.

suppressPackageStartupMessages({
  library(numbat)
  library(Matrix)
  library(data.table)
  library(dplyr)
})

args    <- commandArgs(trailingOnly = TRUE)
ref_arm <- args[1]
stopifnot(ref_arm %in% c("pooled_lymphoid", "hbdn619_all"))

# ---- Paths (cluster paths - runs inside the numbat container via 30b.sh) ----
NF_RESULTS  <- "/scratch/users/nbartonicek/projects/amgen/results_nf/260820_VH01624_484_222KYVGNX"
INPUTS_DIR  <- file.path(NF_RESULTS, "numbat/numbat_inputs_no_seurat/numbat_inputs")
CHECKED_RDS <- file.path(NF_RESULTS, "rds/09c_numbat_run/LK4_HBDN557/LK4_HBDN557_numbat_inputs_checked.rds")
OUT_DIR     <- file.path("/scratch/users/nbartonicek/projects/amgen/results/lk4_ref_test", paste0("numbat_", ref_arm))
LABEL       <- paste0("LK4_HBDN557_", ref_arm)
DONORS      <- c("HBDN557", "AWEI80", "HBDN619", "HBDN267")

normal_celltypes <- c("Naive T", "CD4 Memory T", "CD8 Memory T", "NK", "B")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_con <- file(file.path(OUT_DIR, paste0(LABEL, "_numbat_run.log")), open = "wt")
sink(log_con, type = "output"); sink(log_con, type = "message")

# ---- numbat internals patches, copied verbatim from nextflow/bin/numbat_run.R ----
# These guard check_contam / check_exp_noise / get_haplotype_post / logSumExp
# against NA and zero-length values on low-signal inputs. Kept here so this
# test runs the same patched numbat the pipeline does.
patch_numbat_if_guard <- function(fn_name, pattern, replacement) {
  fn <- get(fn_name, envir = asNamespace("numbat"))
  body_lines <- deparse(body(fn))
  if (!any(grepl(pattern, body_lines, fixed = TRUE))) {
    message("patch_numbat_if_guard: pattern not found for ", fn_name, " - skipping.")
    return(invisible(NULL))
  }
  body_lines <- gsub(pattern, replacement, body_lines, fixed = TRUE)
  body(fn) <- parse(text = body_lines)[[1]]
  environment(fn) <- asNamespace("numbat")
  assignInNamespace(fn_name, fn, ns = "numbat")
  message("patched numbat::", fn_name)
}

patch_hahmmr_logSumExp <- function() {
  fn <- get("logSumExp", envir = asNamespace("hahmmr"))
  body_lines <- deparse(body(fn))
  pattern <- '.Call("_hahmmr_logSumExp", PACKAGE = "hahmmr", x)'
  if (!any(grepl(pattern, body_lines, fixed = TRUE))) {
    message("patch_hahmmr_logSumExp: pattern not found - skipping.")
    return(invisible(NULL))
  }
  body_lines <- gsub(pattern, 'if (length(x) == 0) return(-Inf); .Call("_hahmmr_logSumExp", PACKAGE = "hahmmr", x)', body_lines, fixed = TRUE)
  body(fn) <- parse(text = body_lines)[[1]]
  environment(fn) <- asNamespace("hahmmr")
  assignInNamespace("logSumExp", fn, ns = "hahmmr")
  numbat_imports_env <- parent.env(asNamespace("numbat"))
  if (exists("logSumExp", envir = numbat_imports_env, inherits = FALSE)) {
    if (bindingIsLocked("logSumExp", numbat_imports_env)) unlockBinding("logSumExp", numbat_imports_env)
    assign("logSumExp", fn, envir = numbat_imports_env)
    lockBinding("logSumExp", numbat_imports_env)
  }
  message("patched hahmmr::logSumExp (and numbat's imported copy)")
}

patch_numbat_if_guard("check_contam", "if (bulk$gamma > 1) {",
  "if (length(bulk$gamma) > 0 && !is.na(bulk$gamma) && is.finite(bulk$gamma) && bulk$gamma > 1) {")
patch_numbat_if_guard("check_contam", "if (hom_rate > 0.4) {",
  "if (length(hom_rate) > 0 && !is.na(hom_rate) && is.finite(hom_rate) && hom_rate > 0.4) {")
patch_numbat_if_guard("check_exp_noise", "if (sig_noise > 0.5) {",
  "if (length(sig_noise) > 0 && !is.na(sig_noise) && is.finite(sig_noise) && sig_noise > 0.5) {")
patch_numbat_if_guard("check_exp_noise", "if (mse > 1.5) {",
  "if (length(mse) > 0 && !is.na(mse) && is.finite(mse) && mse > 1.5) {")
patch_numbat_if_guard("check_exp_noise", "else if (mse > 0.5) {",
  "else if (length(mse) > 0 && !is.na(mse) && is.finite(mse) && mse > 0.5) {")
patch_numbat_if_guard("get_haplotype_post", "if (naive) {",
  "if (naive || !\"haplo_post\" %in% colnames(bulks)) {")
patch_hahmmr_logSumExp()

# ---- Load HBDN557's exact pipeline inputs (query side is unchanged) ----
checked    <- readRDS(CHECKED_RDS)
count_mat  <- checked$count_mat
df_allele  <- checked$df_allele
cell_annot <- checked$cell_annot
message("Query: ", ncol(count_mat), " cells, ", nrow(count_mat), " genes, ",
        length(unique(df_allele$snp_id)), " SNPs (pipeline reference was: ", checked$ref_used, ")")

# ---- Helper: load one donor's raw numbat input matrix + annotation ----
load_donor <- function(donor) {
  lab <- paste0("LK4_", donor)
  d   <- file.path(INPUTS_DIR, lab)
  m   <- as(readMM(file.path(d, paste0(lab, "_counts.mtx"))), "CsparseMatrix")
  rownames(m) <- fread(file.path(d, paste0(lab, "_genes.tsv")), header = FALSE)$V1
  colnames(m) <- fread(file.path(d, paste0(lab, "_barcodes.tsv")), header = FALSE)$V1
  a <- fread(file.path(d, paste0(lab, "_cell_annot.tsv")))
  list(mat = m, annot = a)
}

# ---- Build the alternative reference for this arm ----
if (ref_arm == "pooled_lymphoid") {
  # Lymphoid cells from every donor, concatenated, then aggregated by cell type
  parts <- lapply(DONORS, function(dn) {
    x <- load_donor(dn)
    keep <- x$annot$cell[x$annot$cell_type %in% normal_celltypes]
    message("  ", dn, ": ", length(keep), " lymphoid reference cells")
    list(mat = x$mat[, keep, drop = FALSE], annot = x$annot[x$annot$cell %in% keep, ])
  })
  common_genes <- Reduce(intersect, lapply(parts, function(p) rownames(p$mat)))
  ref_mat   <- do.call(cbind, lapply(parts, function(p) p$mat[common_genes, , drop = FALSE]))
  ref_annot <- rbindlist(lapply(parts, function(p) p$annot))
} else {
  # Every cell type from the confirmed-normal donor HBDN619
  x <- load_donor("HBDN619")
  ref_mat   <- x$mat
  ref_annot <- x$annot
  message("  HBDN619: ", ncol(ref_mat), " cells across ", length(unique(ref_annot$cell_type)), " cell types")
}

# Restrict reference genes to those present in the query matrix
common_genes <- intersect(rownames(ref_mat), rownames(count_mat))
ref_mat <- ref_mat[common_genes, , drop = FALSE]
message("Reference: ", ncol(ref_mat), " cells, ", length(common_genes), " genes shared with query")
print(table(ref_annot$cell_type))

lambdas_ref <- numbat::aggregate_counts(
  ref_mat,
  ref_annot[, c("cell", "cell_type")] %>% rename(group = cell_type)
)
saveRDS(lambdas_ref, file.path(OUT_DIR, paste0(LABEL, "_ref_used.rds")))

# ---- Run numbat with pipeline-identical parameters ----
numbat_out_dir <- file.path(OUT_DIR, "numbat_final")
dir.create(numbat_out_dir, recursive = TRUE, showWarnings = FALSE)

out <- numbat::run_numbat(
  count_mat   = count_mat,
  lambdas_ref = lambdas_ref,
  df_allele   = df_allele,
  genome      = "hg38",
  t           = 1e-3,
  gamma       = 20,
  init_k      = 1,
  max_iter    = 1,
  min_cells   = 50,
  min_LLR     = 1,
  max_entropy = 1,
  ncores      = 16,
  call_clonal_loh = TRUE,
  plot        = FALSE,
  out_dir     = numbat_out_dir
)
saveRDS(out, file.path(OUT_DIR, paste0(LABEL, "_run_numbat_output.rds")))

# ---- Summarise against the pipeline result (11 segments, 98.1% tumor, 4 clones) ----
segs <- fread(file.path(numbat_out_dir, "segs_consensus_1.tsv"))
n_real_segs <- sum(segs$cnv_state != "neu")
clone_post <- fread(file.path(numbat_out_dir, "clone_post_1.tsv"))
n_clones   <- length(unique(clone_post$clone_opt))
pct_tumor  <- round(100 * mean(clone_post$p_cnv > 0.5, na.rm = TRUE), 1)

summary_tbl <- data.frame(
  ref_arm = ref_arm, n_cells = nrow(clone_post), n_real_segments = n_real_segs,
  n_clones = n_clones, pct_tumor = pct_tumor,
  pipeline_ref_hca = "11 segments / 4 clones / 98.1% tumor"
)
message("\n=== HBDN557 numbat with ", ref_arm, " reference ===")
print(summary_tbl)
fwrite(summary_tbl, file.path(OUT_DIR, paste0(LABEL, "_summary.csv")))

sink(type = "message"); sink(type = "output"); close(log_con)
cat("Done:", ref_arm, "- outputs in", OUT_DIR, "\n")
