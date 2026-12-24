# 64. Pseudobulk export for Ericka: one Excel workbook with
#   cells_per_type     broad BoneMarrowMap cell type x patient, number of cells
#   pseudobulk_counts  gene x patient, raw RNA UMI counts summed over all of the patient's cells
#   README             patients (sample type, genotype group, run) and how the counts were made
# LK1-LK6, 19 patients (14 AML, 5 normal); the project's four never-used
# samples are excluded. Run from scripts/:  Rscript 64.pseudobulk_export.R
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr); library(readxl); library(openxlsx); library(data.table)
})

# Inputs and output (same sources as reports 44 and 62).
SLIM_DIR  <- "../results/joint_umap/cache"
ONCO_DIR  <- "../results/oncoprint"
REF_GTF   <- "../annotation/refdata-gex-GRCh38-2024-A/genes/genes.gtf.gz"
OUT_DIR   <- "../results/pseudobulk_export"
RUNS      <- paste0("LK", 1:6)
EXCLUDE   <- c("HBDN498-TP53", "AWEI486", "MOLM13", "normal-CD34-01")
NORMALS   <- c("normal-01", "normal-02", "HBDN557", "HBDN619", "HBDN601")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
out_file  <- file.path(OUT_DIR, sprintf("amgen_pseudobulk_per_patient_%s.xlsx", format(Sys.Date(), "%y%m%d")))

# Patient table from the newest oncoprint table: sample type and genotype
# group (TP53 > FLT3 > KRAS/NRAS > Other, as in reports 50 and 62).
onco_file <- tail(sort(list.files(ONCO_DIR, pattern = "^AML_cohort_oncoprint_table_.*\\.xlsx$", full.names = TRUE)), 1)
mut <- function(x) !is.na(x) & x %in% c("Mutant", "Yes")
patients <- as.data.frame(read_excel(onco_file, sheet = 1)) %>%
  filter(!Donor_ID %in% EXCLUDE) %>%
  transmute(patient = Donor_ID, sample_type = ifelse(Sample_category == "Normal", "Normal", "AML"),
            genotype_group = case_when(Sample_category == "Normal" ~ "Normal", mut(TP53) ~ "TP53", mut(FLT3) ~ "FLT3",
                                       mut(KRAS_NRAS) ~ "KRAS/NRAS", TRUE ~ "Other"))

# Gene symbol -> Ensembl ID, rebuilt the way Seurat named the features: GTF
# genes in file order, gene_name (gene_id when missing), made unique.
gtf <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' '$3==\"gene\"'", REF_GTF), sep = "\t", header = FALSE, quote = "")
attr_val <- function(a, key) sub(sprintf('.*%s "([^"]+)".*', key), "\\1", ifelse(grepl(sprintf('%s "', key), a), a, sprintf('%s "NA"', key)))
genes <- tibble(gene_id = attr_val(gtf$V9, "gene_id"), gene_name = attr_val(gtf$V9, "gene_name")) %>%
  mutate(gene_name = ifelse(gene_name == "NA", gene_id, gene_name), feature = make.unique(gene_name))

# Per run: keep the 19 patients' cells, count cells per broad type and sum
# raw counts per patient. Cells without a label are kept as "unannotated".
cells <- list(); pb <- list()
for (r in RUNS) {
  so <- readRDS(file.path(SLIM_DIR, paste0("slim_", r, ".rds")))
  md <- so@meta.data %>% mutate(cell = rownames(.)) %>% filter(sample_name %in% patients$patient)
  cells[[r]] <- md %>% transmute(patient = sample_name, cell_type = ifelse(is.na(predicted_CellType_Broad), "unannotated", predicted_CellType_Broad))
  cnt <- LayerData(so, assay = "RNA", layer = "counts")[, md$cell, drop = FALSE]
  pid <- factor(md$sample_name)
  pb[[r]] <- cnt %*% sparseMatrix(i = seq_along(pid), j = as.integer(pid), x = 1, dimnames = list(NULL, levels(pid)))
  rm(so, cnt); gc()
}

# Each run's object keeps its own gene list (genes seen in too few cells of
# that run were dropped when it was built): put every run on the union of
# genes, in GTF order; a gene missing from a run counts 0 for its patients.
all_genes <- unique(unlist(lapply(pb, rownames)))
stopifnot(all(all_genes %in% genes$feature))
all_genes <- genes$feature[genes$feature %in% all_genes]
n_missing <- vapply(pb, function(m) length(setdiff(all_genes, rownames(m))), integer(1))
pb <- lapply(pb, function(m) {
  full <- Matrix(0, nrow = length(all_genes), ncol = ncol(m), sparse = TRUE, dimnames = list(all_genes, colnames(m)))
  full[rownames(m), ] <- m
  full
})

# Hard checks: exactly the 19 patients, each in one run only, the five
# normals present.
pts_by_run <- unlist(lapply(pb, colnames))
stopifnot(!anyDuplicated(pts_by_run), setequal(pts_by_run, patients$patient), setequal(patients$patient[patients$sample_type == "Normal"], NORMALS))
run_of <- setNames(rep(names(pb), vapply(pb, ncol, integer(1))), pts_by_run)

# Patient order: normals, then AML by genotype group.
patients <- patients %>% mutate(run = run_of[patient],
                                genotype_group = factor(genotype_group, levels = c("Normal", "TP53", "FLT3", "KRAS/NRAS", "Other"))) %>%
  arrange(genotype_group, run, patient) %>% mutate(genotype_group = as.character(genotype_group))
ord <- patients$patient

# Sheet 2: gene x patient raw counts, symbol and Ensembl ID first.
pbm <- do.call(cbind, lapply(pb, as.matrix))[, ord]
storage.mode(pbm) <- "integer"
counts_tab <- genes %>% filter(feature %in% rownames(pbm)) %>% slice(match(rownames(pbm), feature)) %>%
  transmute(gene_symbol = feature, ensembl_id = gene_id) %>% bind_cols(as.data.frame(pbm, check.names = FALSE))

# Sheet 1: broad cell type x patient cell numbers, with a total row.
ct <- bind_rows(cells) %>% count(cell_type, patient) %>%
  pivot_wider(names_from = patient, values_from = n, values_fill = 0) %>% select(cell_type, all_of(ord)) %>%
  arrange(cell_type == "unannotated", desc(rowSums(across(all_of(ord)))))
ct <- bind_rows(ct, ct %>% summarise(across(all_of(ord), sum)) %>% mutate(cell_type = "TOTAL"))

# Check: the cells counted on sheet 1 are exactly the cells summed on sheet 2.
n_cells_pb <- unlist(lapply(RUNS, function(r) table(bind_rows(cells[r])$patient)))[ord]
stopifnot(identical(as.integer(unlist(ct[ct$cell_type == "TOTAL", ord])), as.integer(n_cells_pb)))

# README sheet: what the numbers are, then the patient table.
readme <- c(
  "AMGEN AML CITE-seq cohort: pseudobulk RNA counts per patient",
  sprintf("Created %s by scripts/64.pseudobulk_export.R", Sys.Date()),
  "",
  "cells_per_type: number of cells per broad cell type (BoneMarrowMap predicted_CellType_Broad, RNA projection) per patient.",
  "  'unannotated' = cells without a BoneMarrowMap label; TOTAL = all cells of the patient.",
  "pseudobulk_counts: raw RNA UMI counts (Cell Ranger, GRCh38-2024-A) summed over ALL cells of each patient (the TOTAL row of cells_per_type).",
  "  Not normalised. gene_symbol as in the Seurat objects (duplicated symbols carry a .1 suffix); ensembl_id from the Cell Ranger GTF.",
  sprintf("  Genes: union of the runs' gene lists (%s genes). Each run's object dropped genes seen in very few of its cells; such a gene is 0 for that run's patients (genes missing per run: %s).",
          format(length(all_genes), big.mark = ","), paste(sprintf("%s %s", names(n_missing), format(n_missing, big.mark = ",")), collapse = ", ")),
  sprintf("Cells: all cells of the per-run objects (results/joint_umap/cache, the cells used in the project's joint UMAP) of sequencing runs %s.", paste(RUNS, collapse = ", ")),
  sprintf("Patients: %d (%d AML, %d normal bone marrow). Excluded: HBDN498-TP53 (B-ALL), AWEI486 (removed from cohort), MOLM13 (cell line), normal-CD34-01 (CD34-depleted).",
          nrow(patients), sum(patients$sample_type == "AML"), sum(patients$sample_type == "Normal")),
  "Genotype group: TP53 > FLT3 > KRAS/NRAS > Other (oncoprint table).",
  "Run: patients from different runs differ by batch; include run in any model.",
  sprintf("Source of patient annotation: %s", basename(onco_file)),
  "")

# Write the workbook: README first, then the two data sheets.
wb <- createWorkbook()
addWorksheet(wb, "README"); writeData(wb, "README", data.frame(x = readme), colNames = FALSE)
writeData(wb, "README", patients %>% mutate(cells = as.integer(n_cells_pb[patient])), startRow = length(readme) + 2,
          headerStyle = createStyle(textDecoration = "bold"))
setColWidths(wb, "README", cols = 1:5, widths = c(20, 12, 15, 6, 8))
for (s in list(list("cells_per_type", ct), list("pseudobulk_counts", counts_tab))) {
  addWorksheet(wb, s[[1]])
  writeData(wb, s[[1]], s[[2]], headerStyle = createStyle(textDecoration = "bold"))
  freezePane(wb, s[[1]], firstRow = TRUE, firstCol = TRUE)
}
addStyle(wb, "cells_per_type", createStyle(textDecoration = "bold"), rows = nrow(ct) + 1, cols = seq_len(ncol(ct)), gridExpand = TRUE)
saveWorkbook(wb, out_file, overwrite = TRUE)
message(sprintf("Wrote %s: %d patients, %d genes, %s cells", out_file, length(ord), nrow(counts_tab), format(sum(n_cells_pb), big.mark = ",")))
