#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 01.extract_run.R <RUN> - take what the integration needs from one run's
# final pipeline object: RNA counts, per-run DSB protein values, cell
# annotation, and the raw antibody counts of all droplets with their QC table
# (needed for the joint protein normalisation). Runs are independent, so this
# step is submitted as one job per run.
# No donor is dropped here; that happens later, so changing the donor list
# does not require repeating this step.
# ---------------------------------------------------------------------------
source("00.config.R")
r <- commandArgs(trailingOnly = TRUE)[1]
i <- match(r, RUNS); if (is.na(i)) stop("Run not included: ", r)
for (f in c(runs$final_rds[i], runs$adt_dir[i], runs$droplets[i])) if (!file.exists(f)) stop("Missing: ", f)

# Skip if this exact final object was already extracted.
out <- file.path(RUN_CACHE, paste0(r, ".rds"))
size <- as.numeric(file.info(runs$final_rds[i])$size)
if (file.exists(out) && identical(readRDS(out)$source$size, size)) { message(r, " is up to date"); quit(save = "no") }

suppressPackageStartupMessages(library(SeuratObject))
o <- readRDS(runs$final_rds[i])

# Cell annotation. Columns are named explicitly; a missing one stops here.
need <- c("sample_name", "predicted_CellType_Broad", "predicted_CellType", "predicted_CellType_prob", "nCount_RNA",
          "nFeature_RNA", "percent.mt", "percent.ribo", "nCount_ADT_raw", "copykat_call", "numbat_status", "numbat_compartment")
gone <- setdiff(need, colnames(o@meta.data)); if (length(gone)) stop(r, " lacks columns: ", paste(gone, collapse = ", "))
md <- o@meta.data[need] %>% mutate(across(where(is.factor), as.character)) %>%
  rename(donor = sample_name, celltype = predicted_CellType_Broad, celltype_fine = predicted_CellType, celltype_prob = predicted_CellType_prob) %>%
  mutate(run = r, cell = paste0(r, "_", colnames(o)), .before = 1)
stopifnot(!anyNA(md$donor))
rownames(md) <- md$cell

rna <- LayerData(o, assay = "RNA", layer = "counts"); dsb_run <- as.matrix(LayerData(o, assay = "CITE_DSB", layer = "data"))
colnames(rna) <- colnames(dsb_run) <- md$cell
rm(o); invisible(gc())

# Raw antibody counts, read as the pipeline does (cite_qc.R): the antibody
# barcode is cut from the names and "-1" is added to cell barcodes. "_" is
# turned into "-" so names match the Seurat assay.
adt <- as(readMM(file.path(runs$adt_dir[i], "matrix.mtx.gz")), "CsparseMatrix")
bc  <- data.table::fread(file.path(runs$adt_dir[i], "barcodes.tsv.gz"), header = FALSE)$V1
ft  <- data.table::fread(file.path(runs$adt_dir[i], "features.tsv.gz"), header = FALSE)$V1
if (!any(grepl("-1$", bc))) bc <- paste0(bc, "-1")
dimnames(adt) <- list(gsub("_", "-", make.unique(gsub("-[ACGT]+$", "", ft))), paste0(r, "_", bc))
adt <- adt[!grepl("^unmapped$", rownames(adt), ignore.case = TRUE), ]

# Droplet QC table from the pipeline: size of each droplet and whether
# EmptyDrops called it a cell.
drops <- read.csv(runs$droplets[i]) %>%
  transmute(cell = paste0(r, "_", barcode), rna_log10 = rna.size, adt_log10 = prot.size, called_cell = drop.class == "cell")

# Checks: names must line up between the three sources.
stopifnot(all(rownames(dsb_run) %in% rownames(adt)), all(drops$cell %in% colnames(adt)), mean(md$cell %in% colnames(adt)) > 0.95)
message(r, ": ", ncol(rna), " cells, ", nrow(rna), " genes, ", nrow(dsb_run), " proteins, ", n_distinct(md$donor), " donors")
save_rds(list(run = r, md = md, rna = rna, dsb_run = dsb_run, adt_raw = adt, droplets = drops,
              source = list(path = runs$final_rds[i], size = size)), out)
