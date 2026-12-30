#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 53b.attach_joint_dsb_v2.R
#
# Adds the adopted CITE normalisation - joint DSB without pooled clipping
# (script 55) - to the project objects, as versioned _CITE_v2 copies of the
# _CITE_v1 objects written by 53a. Decision and caveats: report 53
# (19 Oct 2026). Run from this script's folder:
#
#   Rscript 53b.attach_joint_dsb_v2.R
#
# Added to each object:
#   - assay CITE_DSB_joint (data layer): joint DSB for the cells it covers
#   - meta.data has_adt_joint: TRUE where the cell has joint DSB values
#     (script 55 left out MOLM13 and cells without a cell-type call, so this
#     can differ from has_adt)
#   - @misc$cite_normalisation: version CITE_v2, the v1 record kept under
#     $previous, source md5s, the per-run matched joint cutoffs for the
#     lineage markers, and the updated usage rules
# Kept unchanged: ADT, CITE_DSB (per-run reference), apca.dsb, harmony_cite,
# adt.umap.harmony. The v1 objects and the originals are never overwritten.
# ---------------------------------------------------------------------------

# Packages: SeuratObject 5 for assays over a subset of cells.
suppressPackageStartupMessages({
  library(SeuratObject); library(Matrix); library(dplyr); library(tibble); library(readr); library(purrr)
})

CITE_VERSION <- "CITE_v2"

# Inputs and outputs, relative to this script's folder. Stop if anything is missing.
JOINT      <- "../../results/joint_dsb_noclip/joint_dsb_noclip_matrix.rds"
DSB_CACHE  <- "../../results/DSB_normalisation/cache"
R44_MAP    <- "../../results/joint_dsb_qc/tables/marker_specificity_auroc.csv"
OUT_DIR    <- "../../results/CITE_normalisation_final"
TAB_DIR    <- file.path(OUT_DIR, "tables")
TARGETS <- tribble(
  ~object,           ~source,                                                                  ~dest,
  "joint_LK1-6",     "../../results/joint_umap/cache/joint_LK1-6_harmony_CITE_v1.rds",            "../../results/joint_umap/cache/joint_LK1-6_harmony_CITE_v2.rds",
  "stem_progenitor", "../../results/stem_progenitor_umap/cache/stem_progenitor_harmony_CITE_v1.rds", "../../results/stem_progenitor_umap/cache/stem_progenitor_harmony_CITE_v2.rds"
)
RUNS <- paste0("LK", 1:6)
inputs <- c(JOINT, R44_MAP, TARGETS$source, file.path(DSB_CACHE, paste0("slim_", RUNS, ".rds")))
if (!all(file.exists(inputs))) stop("Missing inputs:\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# File record (size, mtime, md5) for provenance.
file_record <- function(paths) {
  tibble(path = normalizePath(paths), bytes = file.size(paths),
         mtime = format(file.mtime(paths), "%Y-%m-%d %H:%M:%S"), md5 = unname(tools::md5sum(paths)))
}

# Joint DSB matrix. Script 55 kept the reader's "_" in some tag names where
# the per-run matrices use "-"; names are aligned to the per-run CITE_DSB
# rows, and the run must have been made without clipping.
jx <- readRDS(JOINT)
if (!isFALSE(jx$clipping)) stop("Joint DSB matrix was not made without clipping: ", JOINT)
jd <- jx$dsb_joint
rownames(jd) <- gsub("_", "-", rownames(jd))
message("Joint DSB: ", nrow(jd), " proteins x ", ncol(jd), " cells (", jx$made_by, ", ", jx$made, ")")

# Per-run matched joint cutoffs for the lineage markers (report 53's gate
# section): for each marker and run, the joint-DSB value that lets in the
# same share of other cells as per-run DSB 3. The expected-positive
# populations are report 44's RNA cell types per marker.
lin <- read_csv(R44_MAP, show_col_types = FALSE) %>% distinct(marker, population) %>%
  mutate(celltype = strsplit(population, " / "))
stopifnot(all(lin$marker %in% rownames(jd)))
cutoffs <- map_dfr(RUNS, function(r) {
  x  <- readRDS(file.path(DSB_CACHE, paste0("slim_", r, ".rds")))
  md <- x$md %>% filter(cell %in% colnames(jd), !is.na(predicted_CellType_Broad))
  map_dfr(seq_len(nrow(lin)), function(i) {
    m <- lin$marker[i]; pos <- md$predicted_CellType_Broad %in% lin$celltype[[i]]
    pr <- x$dsb[m, md$cell]; jt <- jd[m, md$cell]
    fp <- mean(pr[!pos] > 3)
    tibble(marker = m, run = r, fp_perrun_dsb3 = fp, joint_cutoff = unname(quantile(jt[!pos], 1 - fp)),
           tp_perrun_dsb3 = mean(pr[pos] > 3), tp_joint_at_cutoff = mean(jt[pos] > quantile(jt[!pos], 1 - fp)))
  })
})
write_csv(cutoffs, file.path(TAB_DIR, "joint_matched_cutoffs.csv"))

# Usage rules for v2, carried inside every object.
usage <- c(
  values      = "CITE_DSB_joint 'data' layer = joint DSB (one DSB over LK1-LK6, no pooled clipping, script 55). This is the adopted normalisation.",
  testing     = "AML vs normal: donor x cell-type medians of CITE_DSB_joint, limma ~ run + category. Keep the run term: joint DSB corrects only part of the run gain.",
  embeddings  = "UMAP / clustering / WNN: harmony_cite (protein PCA of per-run DSB + Harmony on run, report 37). Embedding only.",
  gating      = "DSB 3 does not apply to joint DSB. Use the per-run matched cutoffs in @misc$cite_normalisation$joint_cutoffs, or call positives on per-run CITE_DSB at 3.",
  caveats     = "Joint DSB widens the run spread for CD33, CD34, c-Kit, CD123, HLA-DR, CD3, CD4, NCAM, CD235ab (report 53, Figure 2c): check run consistency before comparing their intensities across runs.",
  reference   = "CITE_DSB 'data' layer = per-run pipeline DSB, kept as the per-run reference.",
  rejected    = "Anchored DSB (36, 42), removeBatchEffect for testing (36), CLR (05, 36), ADTnorm (37, 38), RNA-anchored gain (54)."
)

# Attach to each v1 object and write the v2 copy.
written <- map_dfr(seq_len(nrow(TARGETS)), function(k) {
  tg <- TARGETS[k, ]
  message("Building ", tg$dest)
  obj <- readRDS(tg$source)
  prev <- obj@misc$cite_normalisation
  if (!identical(prev$version, "CITE_v1")) stop(tg$source, " is not a CITE_v1 object")
  if ("CITE_DSB_joint" %in% Assays(obj)) stop(tg$source, " already has CITE_DSB_joint")
  # Same proteins as the per-run layer, in the same order.
  prot <- rownames(obj[["CITE_DSB"]])
  if (!all(prot %in% rownames(jd))) stop("Joint DSB lacks proteins: ", paste(setdiff(prot, rownames(jd)), collapse = ", "))
  shared <- intersect(colnames(obj), colnames(jd))
  obj$has_adt_joint <- colnames(obj) %in% shared
  obj[["CITE_DSB_joint"]] <- CreateAssay5Object(data = as(jd[prot, shared, drop = FALSE], "dgCMatrix"))
  # Check: every cell with joint values also has per-run ADT.
  if (!all(shared %in% colnames(obj[["CITE_DSB"]]))) stop("Cells with joint DSB but no per-run DSB")
  obj@misc$cite_normalisation <- list(
    version = CITE_VERSION,
    decision = "Joint DSB (script 55) is the adopted CITE normalisation (report 53, 19 Oct 2026); per-run DSB kept as reference.",
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    created_by = "53b.attach_joint_dsb_v2.R",
    source_object = file_record(tg$source),
    joint_dsb = list(file = file_record(JOINT), made_by = jx$made_by, made = jx$made, clipping = FALSE,
                     background_droplets = jx$background_n, isotypes = jx$isotypes),
    joint_cutoffs = cutoffs,
    coverage = tibble(run = as.character(obj$run), has_adt = obj$has_adt, has_adt_joint = obj$has_adt_joint) %>%
      count(run, has_adt, has_adt_joint),
    usage = usage,
    previous = prev,
    session = list(R = R.version.string, SeuratObject = as.character(packageVersion("SeuratObject")))
  )
  saveRDS(obj, tg$dest)
  n_cells <- ncol(obj); n_joint <- sum(obj$has_adt_joint)
  rm(obj); gc(verbose = FALSE)
  tibble(object = tg$object, cells = n_cells, cells_with_joint = n_joint)
})
print(written)

# Reopen each copy and run the downstream guard.
source("../53_cite_assert.R")
for (d in TARGETS$dest) { assert_cite(readRDS(d)); message("assert_cite passed: ", d) }
write_csv(bind_cols(written, file_record(TARGETS$dest)), file.path(TAB_DIR, "written_objects_v2.csv"))
message("Done.")
