library(Seurat)
library(Matrix)
library(dplyr)
library(readr)

NF_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results/velocity"
SAMPLE      <- "LK2-GEX"
OUT_DIR     <- file.path(VEL_RESULTS, SAMPLE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Final metadata covers all 4 donors in the LK2 run
meta <- read_csv(file.path(NF_RESULTS, "11_final", SAMPLE, "tables", "LK2_final_metadata.csv"),
                 show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  filter(mapping_error_QC == "Pass")

message(sprintf("Donors: %s", paste(sort(unique(meta$sample_name)), collapse = ", ")))
message(sprintf("QC-passing cells: %d", nrow(meta)))

# Projected UMAP from BoneMarrowMap
umap <- read_csv(file.path(NF_RESULTS, "08_annotate", SAMPLE, "tables", "querydata_projected_labeled.csv"),
                 show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  select(barcode, UMAP1_projected, UMAP2_projected)

meta <- meta %>% left_join(umap, by = "barcode")

# Raw RNA counts from CellRanger
cr_mat_dir <- file.path(NF_RESULTS, "01_cellranger", SAMPLE, SAMPLE, "outs", "filtered_feature_bc_matrix")
seu <- CreateSeuratObject(counts = Read10X(cr_mat_dir))

keep <- intersect(colnames(seu), meta$barcode)
seu  <- seu[, keep]
meta_mat <- meta %>% filter(barcode %in% keep) %>% tibble::column_to_rownames("barcode")
seu  <- AddMetaData(seu, meta_mat)

message(sprintf("Cells after intersection: %d", ncol(seu)))

counts_mat <- GetAssayData(seu, assay = "RNA", layer = "counts")
writeMM(counts_mat, file.path(OUT_DIR, "counts.mtx"))
write_csv(seu@meta.data %>% tibble::rownames_to_column("barcode"), file.path(OUT_DIR, "metadata.csv"))
write_lines(rownames(counts_mat), file.path(OUT_DIR, "gene_names.csv"))

message("Done. Exported to: ", OUT_DIR)
