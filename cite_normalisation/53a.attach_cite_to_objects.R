#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 53a.attach_cite_to_objects.R
#
# Makes the final CITE-seq normalisation decision (report 53) a permanent part
# of the objects the project works from. Run from this script's folder:
#
#   Rscript 53a.attach_cite_to_objects.R
#
# The decision: the values are the pipeline's per-run DSB (CITE_DSB, made by
# nextflow/bin/cite_qc.R and stored in each run's 11_final object). Joint DSB,
# reference-anchored DSB, removeBatchEffect, CLR and ADTnorm were all tried
# and rejected (reports 36-38, 42-44). Harmony on run is used for protein
# embeddings only - it never changes the values.
#
# What it does:
#   1. Verifies that report 36's slim caches, which every CITE analysis since
#      reads, are cell-for-cell identical to the CITE_DSB and ADT_raw layers of
#      the current 11_final objects. Stops on any mismatch.
#   2. Adds to versioned copies of the joint and stem/progenitor objects:
#        - assay ADT       raw ADT UMI counts (counts layer)
#        - assay CITE_DSB  per-run DSB values (data layer)
#        - reductions apca.dsb (protein PCA), harmony_cite (Harmony on run),
#          adt.umap.harmony (protein UMAP on harmony_cite)
#        - meta.data has_adt
#        - @misc$cite_normalisation: the decision, DSB parameters, source files
#          with md5 sums, the verification table and the usage rules.
#   3. Writes the verification and coverage tables report 53 reads.
#
# The original objects are never overwritten; copies are written next to them
# with the suffix _CITE_v1. Downstream scripts check them with
# assert_cite() from 53_cite_assert.R.
# ---------------------------------------------------------------------------

# Packages. Seurat/SeuratObject 5 are needed because the CITE assays hold a
# subset of the object's cells (see step 4).
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(harmony); library(Matrix)
  library(dplyr); library(tibble); library(purrr)
})
set.seed(1234)

# Decision version; must match CITE_EXPECTED_VERSION in 53_cite_assert.R.
CITE_VERSION <- "CITE_v1"

# Paths, relative to this script's folder like every other report. The script stops if
# any input is missing rather than guessing an alternative location.
RESULTS_NF <- "../../results_nf"
DSB_CACHE  <- "../../results/DSB_normalisation/cache"
NEXTFLOW   <- "../../nextflow"
OUT_DIR    <- "../../results/CITE_normalisation_final"
TAB_DIR    <- file.path(OUT_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# The two objects the CITE values are attached to, and the versioned copies
# written. Originals are read only.
TARGETS <- tribble(
  ~object,            ~source,                                                         ~dest,
  "joint_LK1-6",      "../../results/joint_umap/cache/joint_LK1-6_harmony.rds",           "../../results/joint_umap/cache/joint_LK1-6_harmony_CITE_v1.rds",
  "stem_progenitor",  "../../results/stem_progenitor_umap/cache/stem_progenitor_harmony.rds", "../../results/stem_progenitor_umap/cache/stem_progenitor_harmony_CITE_v1.rds"
)

# The six runs and their final pipeline objects - the same manifest as report
# 36, which built the slim caches from exactly these files.
manifest <- tribble(
  ~run,  ~run_folder,                    ~sample_dir, ~file,
  "LK1", "260522_VH01624_461_222JLJVNX", "LK1-GEX",   "LK1_final.rds",
  "LK2", "260528_VH01624_464_222K7VKNX", "LK2-GEX",   "LK2_final.rds",
  "LK3", "260717_VH01624_477_222KG22NX", "LK3-GEX",   "LK3_final.rds",
  "LK4", "260820_VH01624_484_222KYVGNX", "LK4-GEX",   "LK4_final.rds",
  "LK5", "260825_VH01624_486_222LJKFNX", "LK5-GEX",   "LK5_final.rds",
  "LK6", "260903_VH01624_488_222LJHVNX", "LK6-GEX",   "LK6_final.rds"
) %>%
  mutate(final_path = file.path(RESULTS_NF, run_folder, "rds", "11_final", sample_dir, "rds", file),
         slim_path  = file.path(DSB_CACHE, paste0("slim_", run, ".rds")))

# Fail fast on any missing input.
inputs <- c(manifest$final_path, manifest$slim_path, TARGETS$source, file.path(NEXTFLOW, "bin", "cite_qc.R"))
if (!all(file.exists(inputs))) stop("Missing inputs:\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))

# Embedding parameters, identical to report 37 so the harmonised protein space
# here is the one that report benchmarked (30 protein PCs, 20 used).
N_CITE_PCS  <- 30
N_CITE_DIMS <- 20

# Record of every input file: size, modification time and md5, so a future
# reader can tell whether a source has changed since the objects were built.
file_record <- function(paths) {
  tibble(path = normalizePath(paths), bytes = file.size(paths),
         mtime = format(file.mtime(paths), "%Y-%m-%d %H:%M:%S"),
         md5 = unname(tools::md5sum(paths)))
}

# ---------------------------------------------------------------------------
# 1. Verify slim caches against the 11_final objects
# ---------------------------------------------------------------------------
# Each 11_final object is read on its own and dropped straight away (2-4 GB in
# memory each). Checked per run: same cells, same proteins, DSB values equal
# (max absolute difference; slim stores a dense copy of the same numbers, so
# it should be exactly 0) and raw counts identical.
# Each run's result is saved as it finishes and reused on a re-run, provided
# both the 11_final object and the slim cache are older than the saved check
# - so an interrupted run resumes instead of re-reading every object.
VERIFY_DIR <- file.path(OUT_DIR, "verify_per_run")
dir.create(VERIFY_DIR, showWarnings = FALSE)
verify <- map_dfr(seq_len(nrow(manifest)), function(i) {
  r <- manifest$run[i]
  vf <- file.path(VERIFY_DIR, paste0(r, ".csv"))
  if (file.exists(vf) && file.mtime(vf) > max(file.mtime(c(manifest$final_path[i], manifest$slim_path[i])))) {
    message("Verification for ", r, " already done - reusing ", vf)
    return(read.csv(vf, stringsAsFactors = FALSE))
  }
  message("Verifying ", r)
  o <- readRDS(manifest$final_path[i])
  dsb_f <- LayerData(o, assay = "CITE_DSB", layer = "data")
  adt_f <- LayerData(o, assay = "ADT_raw", layer = "counts")
  # Report 36 prefixed cell names with the run; do the same before comparing.
  colnames(dsb_f) <- paste0(r, "_", colnames(dsb_f))
  colnames(adt_f) <- paste0(r, "_", colnames(adt_f))
  rm(o); gc(verbose = FALSE)

  s <- readRDS(manifest$slim_path[i])
  same_cells <- identical(sort(colnames(dsb_f)), sort(colnames(s$dsb)))
  same_prot  <- identical(sort(rownames(dsb_f)), sort(rownames(s$dsb)))
  max_diff <- if (same_cells && same_prot)
    max(abs(as.matrix(dsb_f)[rownames(s$dsb), colnames(s$dsb)] - s$dsb)) else NA_real_
  adt_equal <- if (same_cells && identical(sort(rownames(adt_f)), sort(rownames(s$adt))))
    isTRUE(all(adt_f[rownames(s$adt), colnames(s$adt)] == s$adt)) else FALSE

  res <- tibble(run = r, n_cells = ncol(s$dsb), n_dsb_proteins = nrow(s$dsb), n_adt_tags = nrow(s$adt),
                same_cells = same_cells, same_proteins = same_prot,
                dsb_max_abs_diff = max_diff, adt_counts_identical = adt_equal)
  write.csv(res, vf, row.names = FALSE)
  rm(s, dsb_f, adt_f); gc(verbose = FALSE)
  res
})
write.csv(verify, file.path(TAB_DIR, "slim_vs_11final_verification.csv"), row.names = FALSE)
print(verify)

# Any mismatch means the slim caches - and everything built on them - are not
# the current pipeline output; stop before writing objects from them.
if (!all(verify$same_cells, verify$same_proteins, verify$adt_counts_identical) ||
    any(is.na(verify$dsb_max_abs_diff)) || any(verify$dsb_max_abs_diff > 1e-8))
  stop("Slim caches do not match the 11_final objects - rebuild them (report 36, rebuild = TRUE) first")

# ---------------------------------------------------------------------------
# 2. Pool the verified per-run matrices
# ---------------------------------------------------------------------------
# The pipeline drops tags with max raw UMI <= 5 in a run before DSB, so the
# DSB protein set could in principle differ between runs. cbind() would then
# misalign rows, so the sets are checked to be identical first.
slim <- lapply(manifest$slim_path, readRDS)
names(slim) <- manifest$run
dsb_rows <- lapply(slim, function(x) rownames(x$dsb))
adt_rows <- lapply(slim, function(x) rownames(x$adt))
if (length(unique(dsb_rows)) != 1) stop("DSB protein sets differ between runs")
if (length(unique(adt_rows)) != 1) stop("Raw ADT tag sets differ between runs")

adt_raw <- do.call(cbind, lapply(slim, `[[`, "adt"))
dsb_all <- do.call(cbind, lapply(slim, function(x) as(x$dsb, "dgCMatrix")))
md_adt  <- bind_rows(lapply(slim, `[[`, "md"))
rm(slim); gc(verbose = FALSE)
colnames(adt_raw) <- colnames(dsb_all) <- md_adt$cell

# Isotype controls (host-species names) and the biotin tag are technical and
# stay out of the protein PCA, as in report 37. Their values remain in the
# assays.
isotypes  <- grep("^(Mouse|Rat|Armenian-Hamster)-Ig", rownames(dsb_all), value = TRUE)
pca_features <- setdiff(rownames(dsb_all), c(isotypes, "biotin"))
if (length(isotypes) == 0) stop("No isotype controls matched - tag naming has changed")

# ---------------------------------------------------------------------------
# 3. DSB parameters and source provenance
# ---------------------------------------------------------------------------
# The DSB settings are those hard-coded in nextflow/bin/cite_qc.R; the commit
# and the last commit touching cite_qc.R are recorded so a later change to the
# pipeline is visible against this record.
git1 <- function(...) tryCatch(system2("git", c("-C", NEXTFLOW, ...), stdout = TRUE), error = function(e) NA_character_)
dsb_params <- list(
  implementation = "dsb::DSBNormalizeProtein, run separately per sequencing run (nextflow/bin/cite_qc.R)",
  denoise.counts = TRUE, use.isotype.control = TRUE, isotype.control.name.vec = isotypes,
  quantile.clipping = TRUE, quantile.clip = c(0.001, 0.999),
  background_droplets = "non-cell droplets with log10(ADT UMI + 1) in (1.5, 4.0) and log10(RNA UMI + 1) < 2.5",
  low_signal_filter = "tags with max raw UMI <= 5 in cells dropped before DSB",
  pipeline_head = git1("rev-parse", "HEAD"),
  # shQuote: system2 does not quote its args, so an unquoted format string
  # with spaces is split by the shell and git fails (status 128). The v1
  # objects were written before this fix, so their cite_qc_last_commit is
  # empty; pipeline_head and the md5 of cite_qc.R are recorded.
  cite_qc_last_commit = git1("log", "-1", shQuote("--format=%H %ad %s"), "--date=short", "--", "bin/cite_qc.R")
)

sources <- file_record(c(manifest$final_path, manifest$slim_path, file.path(NEXTFLOW, "bin", "cite_qc.R")))
write.csv(sources, file.path(TAB_DIR, "source_files.csv"), row.names = FALSE)

# Usage rules carried inside every object, so the decision travels with the data.
usage <- c(
  values      = "CITE_DSB 'data' layer = per-run DSB. Use as is; do not re-normalise.",
  testing     = "AML vs normal: donor x cell-type medians of CITE_DSB, limma ~ run + category (report 36).",
  embeddings  = "UMAP / clustering / WNN: harmony_cite (protein PCA + Harmony on run, report 37). Embedding only - values unchanged.",
  cross_run   = "Absolute DSB levels are not comparable between runs (per-run gain differences). Gate positives within run (3 SD = DSB 3).",
  rejected    = "Joint DSB (44), reference-anchored DSB (36, 42), removeBatchEffect on cells (36), CLR (05, 36), ADTnorm (37, 38)."
)

# ---------------------------------------------------------------------------
# 4. Attach to each target object and write the versioned copy
# ---------------------------------------------------------------------------
# For each object: assays for the cells that have ADT, protein PCA + Harmony
# computed on those cells only, reductions copied in, provenance written.
# Cells without ADT (e.g. LK6 cells the joint object took from 08_annotate
# that 11_final later filtered out) stay in the object with has_adt = FALSE;
# SeuratObject 5 allows assays and reductions over a subset of cells.
coverage <- map_dfr(seq_len(nrow(TARGETS)), function(k) {
  tg <- TARGETS[k, ]
  message("Attaching CITE to ", tg$object)
  obj <- readRDS(tg$source)
  if (!"run" %in% colnames(obj@meta.data)) stop(tg$object, ": no 'run' column in meta.data")
  if (any(c("ADT", "CITE_DSB") %in% Assays(obj))) stop(tg$object, ": already has ADT/CITE_DSB assays - use the original object")

  shared <- intersect(colnames(obj), colnames(dsb_all))
  obj$has_adt <- colnames(obj) %in% shared

  # Assays over the shared cells only.
  obj[["ADT"]]      <- CreateAssay5Object(counts = adt_raw[, shared])
  obj[["CITE_DSB"]] <- CreateAssay5Object(data = dsb_all[, shared])

  # Protein space on a temporary object holding only the shared cells, so
  # ScaleData/PCA/Harmony never see cells without ADT. Same recipe as report
  # 37: scale DSB -> PCA (30 PCs) -> Harmony on run -> UMAP on 20 dims.
  tmp <- CreateSeuratObject(counts = adt_raw[, shared], assay = "CITE_DSB")
  tmp <- SetAssayData(tmp, assay = "CITE_DSB", layer = "data", new.data = dsb_all[, shared])
  tmp$run <- obj$run[shared]
  tmp <- ScaleData(tmp, features = pca_features, verbose = FALSE)
  tmp <- RunPCA(tmp, features = pca_features, npcs = N_CITE_PCS,
                reduction.name = "apca.dsb", reduction.key = "apcadsb_", verbose = FALSE)
  # project.dim = FALSE: projecting loadings needs scale.data for all
  # features and is not used downstream.
  tmp <- RunHarmony(tmp, group.by.vars = "run", reduction.use = "apca.dsb", reduction.save = "harmony_cite",
                    project.dim = FALSE, verbose = FALSE)
  tmp <- RunUMAP(tmp, reduction = "harmony_cite", dims = 1:N_CITE_DIMS,
                 reduction.name = "adt.umap.harmony", reduction.key = "adtumaph_", verbose = FALSE)
  for (red in c("apca.dsb", "harmony_cite", "adt.umap.harmony")) obj[[red]] <- tmp[[red]]
  rm(tmp); gc(verbose = FALSE)

  # Coverage by run for the report: how many object cells carry ADT.
  cov <- tibble(object = tg$object, run = as.character(obj$run), has_adt = obj$has_adt) %>%
    count(object, run, has_adt) %>%
    tidyr::pivot_wider(names_from = has_adt, values_from = n, values_fill = 0, names_prefix = "has_adt_")

  obj@misc$cite_normalisation <- list(
    version = CITE_VERSION,
    decision = "Per-run pipeline DSB is the final CITE normalisation (report 53.CITE_normalisation_final).",
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    created_by = "53a.attach_cite_to_objects.R",
    source_object = file_record(tg$source),
    dsb = dsb_params,
    embedding = list(features_excluded = c(isotypes, "biotin"), n_pcs = N_CITE_PCS, n_dims = N_CITE_DIMS,
                     harmony_on = "run", recipe = "report 37"),
    verification = verify,
    sources = sources,
    coverage = cov,
    usage = usage,
    session = list(R = R.version.string,
                   packages = sapply(c("Seurat", "SeuratObject", "harmony", "dsb"),
                                     function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA)))
  )

  saveRDS(obj, tg$dest)
  rm(obj); gc(verbose = FALSE)
  cov
})
write.csv(coverage, file.path(TAB_DIR, "object_adt_coverage.csv"), row.names = FALSE)

# Final check: reopen each written copy and run the same guard downstream
# scripts will use.
source("../53_cite_assert.R")
for (d in TARGETS$dest) { assert_cite(readRDS(d)); message("assert_cite passed: ", d) }
write.csv(file_record(TARGETS$dest), file.path(TAB_DIR, "written_objects.csv"), row.names = FALSE)
message("Done.")
