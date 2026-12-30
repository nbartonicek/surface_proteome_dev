# ---------------------------------------------------------------------------
# 00.config.R - shared settings for the integration of all runs.
# Sourced by every step and by the report. Run everything from
# scripts/integration/.
#
# Which runs go in:   annotation/integration_runs.csv   (include = yes/no)
# Which donors go in: annotation/integration_donors.csv (use = yes/no)
#
# Results go to results/integration/<TAG>/, where TAG names the runs (for
# example LK1-8_LK10-11). Adding LK9 gives a new TAG, so the earlier object
# is never overwritten.
#
# Optional environment variables, for tests or a subset of runs:
#   INTEGRATION_RUNS       e.g. "LK7,LK10" - use only these runs
#   INTEGRATION_MAX_CELLS  random cells kept per run
#   INTEGRATION_RESULTS    write somewhere other than results/integration
# ---------------------------------------------------------------------------

# Every package used by any step is checked here, so a missing one stops the
# first job within seconds instead of the last one after hours. dplyr and
# purrr are attached last because other packages mask their functions.
NEEDED <- c("Seurat", "SeuratObject", "harmony", "dsb", "Matrix", "data.table", "edgeR", "limma", "RANN", "bluster",
            "scattermore", "ComplexHeatmap", "circlize", "DT", "patchwork", "ggrepel", "RColorBrewer", "scales",
            "rmarkdown", "knitr", "htmltools", "ggplot2", "tibble", "tidyr", "stringr", "purrr", "dplyr")
absent <- NEEDED[!vapply(NEEDED, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) stop("R packages missing from this environment: ", paste(absent, collapse = ", "))
suppressPackageStartupMessages({
  library(Matrix); library(ggplot2); library(tibble); library(tidyr); library(stringr); library(purrr); library(dplyr)
})

# Analysis settings. The map settings were chosen with tune_maps.R (scores in
# tables/map_scores_*.csv): Harmony on run and donor with lambda 5, the
# strength script 44b recommended, 20 dimensions, resolution 0.4.
CFG <- list(
  seed = 1234, n_hvg = 2000, n_pcs = 50, n_dims = 20, harmony_vars = c("run", "donor"), harmony_theta = 2, harmony_lambda = 5,
  map_resolution = 0.4, stem_resolution = 0.4,
  min_cells_pseudobulk = 50,          # stem cells a donor needs for RNA testing (script 45)
  min_cells_protein = 20,             # cells per donor x cell type for a protein median (script 36.1)
  fdr = 0.05, logfc = 1,
  biotin_failed_runs = c("LK1", "LK2"))

# Folders, relative to scripts/integration/.
if (!file.exists("00.config.R")) stop("Run this from scripts/integration/")
PROJ       <- normalizePath("../..")
RESULTS_NF <- file.path(PROJ, "results_nf")
BASE_DIR   <- Sys.getenv("INTEGRATION_RESULTS", file.path(PROJ, "results", "integration"))
RUN_CACHE  <- file.path(BASE_DIR, "runs")
MAX_CELLS  <- as.integer(Sys.getenv("INTEGRATION_MAX_CELLS", "0"))

# Run list: only runs marked include = yes, each with its final object.
runs_all <- read.csv(file.path(PROJ, "annotation", "integration_runs.csv"), colClasses = "character")
stopifnot(!anyDuplicated(runs_all$run), all(runs_all$include %in% c("yes", "no")))
only <- Sys.getenv("INTEGRATION_RUNS")
if (nzchar(only)) {
  only <- strsplit(only, ",")[[1]]
  if (!all(only %in% runs_all$run)) stop("Unknown run in INTEGRATION_RUNS: ", paste(setdiff(only, runs_all$run), collapse = ", "))
  runs_all$include <- ifelse(runs_all$run %in% only, "yes", "no")
}
runs <- runs_all %>% filter(include == "yes") %>%
  mutate(sample = paste0(run, "-GEX"),
         final_rds = file.path(RESULTS_NF, run_folder, "rds", "11_final", sample, "rds", paste0(run, "_final.rds")),
         adt_dir   = file.path(RESULTS_NF, run_folder, "04_cite_seq_count", sample, paste0("adt_counts_", run, "_raw"), "umi_count"),
         droplets  = file.path(RESULTS_NF, run_folder, "07_cite_qc", sample, "tables", "11_raw_droplet_QC_metadata.csv"))
if (any(runs$run_folder == "")) stop("No run_folder for: ", paste(runs$run[runs$run_folder == ""], collapse = ", "))
RUNS <- runs$run

# Short name for a set of runs: LK1,2,...,8,10,11 -> "LK1-8_LK10-11".
run_tag <- function(r) {
  n <- sort(as.integer(sub("^LK", "", r)))
  parts <- split(n, cumsum(c(1, diff(n) != 1)))
  paste(vapply(parts, function(p) if (length(p) == 1) paste0("LK", p) else sprintf("LK%d-%d", p[1], p[length(p)]), ""), collapse = "_")
}
TAG       <- run_tag(RUNS)
OUT_DIR   <- file.path(BASE_DIR, TAG)
CACHE_DIR <- file.path(OUT_DIR, "cache"); TAB_DIR <- file.path(OUT_DIR, "tables"); FIG_DIR <- file.path(OUT_DIR, "figures")
for (d in c(RUN_CACHE, CACHE_DIR, TAB_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Donor list: one row per donor and run. A donor may be used in one run only.
MUT_COLS   <- c("TP53", "FLT3", "KRAS_NRAS", "NPM1", "DNMT3A", "Spliceosome", "KMT2A_translocation", "Complex_karyotype")
GENO_ORDER <- c("Normal", "TP53", "FLT3", "KRAS/NRAS", "Other")
donors_all <- read.csv(file.path(PROJ, "annotation", "integration_donors.csv"), colClasses = "character", na.strings = "") %>%
  mutate(blast_pct = as.numeric(blast_pct), across(all_of(MUT_COLS), ~ .x %in% "yes"))
stopifnot(all(donors_all$use %in% c("yes", "no")), !anyDuplicated(donors_all[c("run", "donor")]),
          !any(is.na(donors_all$reason_not_used) & donors_all$use == "no"))
# Genotype group: the first group that applies, Normal > TP53 > FLT3 > KRAS/NRAS > Other.
donors <- donors_all %>% filter(run %in% RUNS, use == "yes") %>%
  mutate(genotype_group = factor(case_when(category == "Normal" ~ "Normal", TP53 ~ "TP53", FLT3 ~ "FLT3", KRAS_NRAS ~ "KRAS/NRAS", TRUE ~ "Other"), GENO_ORDER),
         run = factor(run, RUNS)) %>% arrange(genotype_group, run, donor)
stopifnot(all(donors$category %in% c("Normal", "AML")))
if (anyDuplicated(donors$donor)) stop("Donor used in more than one run: ", paste(unique(donors$donor[duplicated(donors$donor)]), collapse = ", "))
DONORS <- donors$donor

# Fingerprint of runs, donors and settings. Each step stores it and the next
# step checks it, so results from different donor lists cannot be mixed.
SIGNATURE <- list(runs = RUNS, donors = sort(paste(donors$run, donors$donor)), max_cells = MAX_CELLS,
                  embedding = CFG[c("seed", "n_hvg", "n_pcs", "n_dims", "harmony_vars", "harmony_theta", "harmony_lambda", "map_resolution", "stem_resolution")])
check_signature <- function(x, what) {
  if (!identical(x, SIGNATURE)) stop(what, " was made with other runs, donors or settings. Re-run that step.")
}

# Write to a temporary name first, so an interrupted job never leaves a
# half-written file under the real name.
save_rds <- function(x, path) {
  tmp <- paste0(path, ".partial"); saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Could not write ", path)
  message("Wrote ", path, " (", round(file.size(path) / 1e6), " MB)")
}

# One run's extracted data, reduced to the donors in use and to cells with a
# cell type. Cell names carry the run (LK7_<barcode>), since the same
# barcode can occur in several runs.
load_run <- function(r) {
  path <- file.path(RUN_CACHE, paste0(r, ".rds"))
  if (!file.exists(path)) stop("Not extracted yet: ", r, " (step 01)")
  x <- readRDS(path)
  now <- file.info(runs$final_rds[runs$run == r])
  if (!identical(as.numeric(now$size), x$source$size)) stop(r, "'s final object changed since step 01. Re-run step 01 for it.")
  listed <- donors_all$donor[donors_all$run == r]
  found  <- unique(as.character(x$md$donor))
  if (length(setdiff(found, listed))) stop(r, " holds donors missing from integration_donors.csv: ", paste(setdiff(found, listed), collapse = ", "))
  use <- donors$donor[donors$run == r]
  if (length(setdiff(use, found))) stop(r, " has no cells for: ", paste(setdiff(use, found), collapse = ", "))
  x$n_before <- x$md %>% count(donor, name = "cells_in_final") %>% mutate(run = r)
  keep <- which(x$md$donor %in% use & !is.na(x$md$celltype))
  x$kept_cells <- x$md$cell[keep]   # before any test subsampling
  if (MAX_CELLS > 0 && length(keep) > MAX_CELLS) { set.seed(CFG$seed); keep <- sort(sample(keep, MAX_CELLS)) }
  x$md <- x$md[keep, ]; x$rna <- x$rna[, keep]; x$dsb_run <- x$dsb_run[, keep]
  x
}

# The map recipe shared by steps 02 and 04: consensus genes, PCA, Harmony,
# UMAP, clusters. scale.data is dropped after PCA: it is the largest object in
# memory and nothing later needs it (hence project.dim = FALSE).
make_map <- function(obj, cluster_name, resolution) {
  k <- length(CFG$harmony_vars)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  SeuratObject::VariableFeatures(obj) <- consensus_hvg(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"), obj$run)
  obj <- Seurat::ScaleData(obj, features = SeuratObject::VariableFeatures(obj), verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = CFG$n_pcs, verbose = FALSE)
  obj[["RNA"]]$scale.data <- NULL; invisible(gc())
  obj <- harmony::RunHarmony(obj, group.by.vars = CFG$harmony_vars, theta = rep(CFG$harmony_theta, k), lambda = rep(CFG$harmony_lambda, k),
                             reduction.use = "pca", reduction.save = "harmony", project.dim = FALSE, verbose = FALSE)
  obj <- Seurat::RunUMAP(obj, reduction = "harmony", dims = 1:CFG$n_dims, reduction.name = "umap", verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, reduction = "harmony", dims = 1:CFG$n_dims, verbose = FALSE)
  Seurat::FindClusters(obj, resolution = resolution, cluster.name = cluster_name, verbose = FALSE)
}
# How well each cluster holds together, in the Harmony space (UMAP distances
# mislead): silhouette (-1 to 1) and the share of neighbours in the cluster.
cluster_quality <- function(obj, cluster_name) {
  e <- SeuratObject::Embeddings(obj, "harmony")[, 1:CFG$n_dims]; cl <- factor(obj[[cluster_name]][, 1])
  tibble(cluster = as.character(cl), donor = obj$donor, silhouette = bluster::approxSilhouette(e, cl)$width, purity = bluster::neighborPurity(e, cl)$purity) %>%
    group_by(cluster) %>% summarise(cells = n(), silhouette = mean(silhouette), purity = mean(purity), largest_donor = names(which.max(table(donor))), pct_largest_donor = 100 * max(table(donor)) / n(), .groups = "drop") %>% arrange(as.integer(cluster))
}

# Genes that vary for reasons other than cell identity: ribosomal and
# mitochondrial, antibody and T-cell receptor segments, haemoglobin (leaks
# between droplets), sex, stress from handling, cell cycle, unnamed loci.
nuisance_genes <- function(g) unique(c(
  grep("^MT-|^RP[SL][0-9]|^IG[HKL][VDJCGAM]|^TR[ABGD][VDJ]|^HB[ABDEGMQZ]|^HSP|^DNAJ|^FOS|^JUN|^ENSG|^A[CLFPJ][0-9]{5,}|^LINC", g, value = TRUE),
  intersect(g, c("XIST", "TSIX", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "TTTY14", "NLGN4Y", "PRKY", "TXLNGY", "MALAT1", "NEAT1", "MKI67",
                 unlist(Seurat::cc.genes.updated.2019)))))
# Variable genes chosen per run and kept if variable in most runs, so one run
# or one patient cannot supply them. Nuisance genes are left out.
consensus_hvg <- function(counts, run, n = CFG$n_hvg) {
  g  <- rownames(counts)
  rk <- vapply(split(seq_along(run), run), function(i) {
    f <- Seurat::VariableFeatures(Seurat::FindVariableFeatures(SeuratObject::CreateSeuratObject(counts[, i]), nfeatures = 3000, verbose = FALSE))
    r <- rep(3001, length(g)); r[match(f, g)] <- seq_along(f); r }, numeric(length(g)))
  ok <- which(!g %in% nuisance_genes(g))
  g[ok[order(-rowSums(rk[ok, ] <= 3000), apply(rk[ok, ], 1, median))][seq_len(n)]]
}

# Shared cell-type palette and lineage grouping (Stromal present and grey).
source("../lab_archives/7.Benchmarking-cell_type_annotation/00.celltype_palette.R")
STEM_TYPES <- names(celltype_cols)[lineage_of(names(celltype_cols)) == "Stem / progenitor"]

# Fixed colours. The run palette covers LK1-LK12 so a run keeps its colour.
run_cols  <- setNames(c(RColorBrewer::brewer.pal(8, "Dark2"), "#1F78B4", "#FB9A99", "#6A3D9A", "#B15928"), paste0("LK", 1:12))
geno_cols <- c(Normal = "#2171B5", TP53 = "#B2182B", FLT3 = "#E08214", `KRAS/NRAS` = "#7B3294", Other = "grey50")
cat_cols  <- c(AML = "#E31A1C", Normal = "#2171B5")
if (!all(RUNS %in% names(run_cols))) stop("Add a colour to run_cols for: ", paste(setdiff(RUNS, names(run_cols)), collapse = ", "))
