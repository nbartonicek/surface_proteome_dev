library(Seurat)
library(Matrix)
library(dplyr)
library(readr)

NF_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results/velocity"
SAMPLE      <- "LK2-GEX"

meta_all <- read_csv(file.path(NF_RESULTS, "11_final", SAMPLE, "tables", "LK2_final_metadata.csv"),
                     show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  filter(mapping_error_QC == "Pass")

message(sprintf("Donors: %s", paste(sort(unique(meta_all$sample_name)), collapse = ", ")))
message(sprintf("QC-passing cells total: %d", nrow(meta_all)))

umap <- read_csv(file.path(NF_RESULTS, "08_annotate", SAMPLE, "tables", "querydata_projected_labeled.csv"),
                 show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  select(barcode, UMAP1_projected, UMAP2_projected)

meta_all <- meta_all %>% left_join(umap, by = "barcode")

cr_mat_dir <- file.path(NF_RESULTS, "01_cellranger", SAMPLE, SAMPLE, "outs", "filtered_feature_bc_matrix")
seu_all <- CreateSeuratObject(counts = Read10X(cr_mat_dir))

donors <- sort(unique(meta_all$sample_name))

for (donor in donors) {
  message(sprintf("\n── Exporting donor: %s ──", donor))

  meta_d <- meta_all %>% filter(sample_name == donor)
  keep   <- intersect(colnames(seu_all), meta_d$barcode)
  seu_d  <- seu_all[, keep]
  meta_mat <- meta_d %>% filter(barcode %in% keep) %>% tibble::column_to_rownames("barcode")
  seu_d  <- AddMetaData(seu_d, meta_mat)

  message(sprintf("  Cells: %d", ncol(seu_d)))

  out_dir <- file.path(VEL_RESULTS, SAMPLE, donor)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  counts_mat <- GetAssayData(seu_d, assay = "RNA", layer = "counts")
  writeMM(counts_mat, file.path(out_dir, "counts.mtx"))
  write_csv(seu_d@meta.data %>% tibble::rownames_to_column("barcode"), file.path(out_dir, "metadata.csv"))
  write_lines(rownames(counts_mat), file.path(out_dir, "gene_names.csv"))

  message(sprintf("  Done. Exported to: %s", out_dir))
}

message("\nAll donors exported.")
