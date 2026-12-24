#!/usr/bin/env Rscript

# 30a.copykat_pooled_ref.R
#
# Test whether HBDN557's copykat CNV calls are an artefact of its thin diploid
# baseline. The pipeline (nextflow/bin/copykat.R) uses each donor's OWN
# lymphoid cells as norm.cell.names; HBDN557 has only ~68 such cells against
# ~6,000 HSC/MPP. Here the baseline is instead the lymphoid cells pooled from
# ALL four LK4 donors, with copykat parameters otherwise identical to the
# pipeline so the reference is the only variable.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(readr)
  library(copykat)
})

# ---- Paths and constants (cluster paths - runs via 30a.copykat_pooled_ref.sh) ----
NF_RESULTS   <- "/scratch/users/nbartonicek/projects/amgen/results_nf/260820_VH01624_484_222KYVGNX"
ANNOT_RDS    <- file.path(NF_RESULTS, "rds/08_annotate/LK4-GEX/rds/demux_singlets_annotated_seurat.rds")
OUT_DIR      <- "/scratch/users/nbartonicek/projects/amgen/results/lk4_ref_test/copykat_pooled_lymphoid"
QUERY_DONOR  <- "HBDN557"
LABEL        <- "LK4_HBDN557_pooledref_copykat"

# Same lymphoid set the pipeline treats as diploid baseline
normal_celltypes <- c("Naive T", "CD4 Memory T", "CD8 Memory T", "NK", "B")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
setwd(OUT_DIR)   # copykat writes its outputs into the working directory

# ---- Load the annotated object (all 4 donors) and apply the pipeline's QC filter ----
seu <- readRDS(ANNOT_RDS)
DefaultAssay(seu) <- "RNA"
if ("mapping_error_QC" %in% colnames(seu@meta.data)) {
  seu <- subset(seu, subset = mapping_error_QC == "Pass")
}

# ---- Define query cells (HBDN557) and pooled reference (lymphoid from every donor) ----
query_cells <- colnames(seu)[seu$sample_name == QUERY_DONOR]
ref_cells   <- colnames(seu)[seu$predicted_CellType_Broad %in% normal_celltypes]

# Reference cells that are ALSO HBDN557 cells stay in the query set; the pooled
# reference is everything lymphoid regardless of donor, so those cells are
# counted in both - that is intended (they are diploid either way).
cat("Query donor:", QUERY_DONOR, "-", length(query_cells), "cells\n")
cat("Pooled lymphoid reference cells by donor:\n")
print(table(seu$sample_name[colnames(seu) %in% ref_cells]))
cat("Total reference cells:", length(ref_cells), "\n")

# ---- Build one matrix containing query + reference cells ----
keep_cells <- union(query_cells, ref_cells)
seu_sub    <- subset(seu, cells = keep_cells)
raw_counts <- as.matrix(GetAssayData(seu_sub, assay = "RNA", layer = "counts"))
cat("Matrix for copykat:", nrow(raw_counts), "genes x", ncol(raw_counts), "cells\n")

# ---- Run copykat with pipeline-identical parameters, pooled baseline ----
copykat_res <- copykat(
  rawmat          = raw_counts,
  id.type         = "S",
  ngene.chr       = 5,
  win.size        = 25,
  KS.cut          = 0.1,
  sam.name        = LABEL,
  distance        = "euclidean",
  norm.cell.names = ref_cells,
  output.seg      = "FALSE",
  plot.genes      = "FALSE",
  genome          = "hg20",
  n.cores         = 2
)

# ---- Summarise the query donor's calls only (reference cells are not of interest) ----
pred <- read.table(paste0(LABEL, "_copykat_prediction.txt"), header = TRUE, stringsAsFactors = FALSE)
pred_query <- pred %>% filter(cell.names %in% query_cells)

summary_tbl <- pred_query %>%
  count(copykat.pred, name = "n_cells") %>%
  mutate(pct = round(100 * n_cells / sum(n_cells), 1))

cat("\n=== HBDN557 copykat calls with pooled lymphoid baseline ===\n")
print(summary_tbl)
cat("\nPipeline result for comparison (own 68-cell baseline): 69.1% aneuploid\n")

write_csv(pred_query, file.path(OUT_DIR, "HBDN557_copykat_prediction_pooledref.csv"))
write_csv(summary_tbl, file.path(OUT_DIR, "HBDN557_copykat_summary_pooledref.csv"))

# ---- Save the CNA matrix restricted to query cells for the heatmap comparison ----
cna <- read.table(paste0(LABEL, "_copykat_CNA_results.txt"), header = TRUE, check.names = FALSE)
cna_query <- cna[, c(colnames(cna)[1:3], intersect(colnames(cna), query_cells))]
write.table(cna_query, file.path(OUT_DIR, "HBDN557_copykat_CNA_pooledref.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(copykat_res, file.path(OUT_DIR, paste0(LABEL, "_result.rds")))
cat("\nDone. Outputs in:", OUT_DIR, "\n")
