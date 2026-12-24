#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 1.prepare_data.R
#
# Build the Seurat object that feeds the ShinyCellModular app.
#
# Default is pbmc5k (downloaded on first run) so the whole stack can be proven
# end to end with no dependency on our data. To switch to LK1, set
#   DATASET <- "LK1"
# and point LK1_RDS at the object. Nothing downstream changes.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# ----------------------------- config --------------------------------------
# Any name other than "pbmc5k" means "load our own object from SCM_OBJ_RDS".
DATASET  <- Sys.getenv("SCM_DATASET", "pbmc5k")   # "pbmc5k" | "LK2" | ...
OBJ_RDS  <- Sys.getenv("SCM_OBJ_RDS",
                       Sys.getenv("SCM_LK1_RDS", ""))  # old name still honoured
OUT_DIR  <- "data"
SEED     <- 42

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

OBJ_OUT <- file.path(OUT_DIR, sprintf("%s_seurat.rds", DATASET))

# ----------------------------- load ----------------------------------------
if (DATASET != "pbmc5k") {

  stopifnot("Set SCM_OBJ_RDS to the .rds path" = nzchar(OBJ_RDS),
            "SCM_OBJ_RDS does not exist"       = file.exists(OBJ_RDS))
  message("Loading ", DATASET, " from ", OBJ_RDS)
  obj <- readRDS(OBJ_RDS)

  # This object comes from the nf pipeline already processed, so nothing is
  # recomputed here. Verify the things downstream steps depend on, and fail
  # with a specific message rather than deep inside prepShinyCellModular().
  if (!length(Reductions(obj))) {
    stop("No dimensional reductions. The app needs at least a UMAP.", call. = FALSE)
  }
  dat <- GetAssayData(obj, assay = DefaultAssay(obj), layer = "data")
  if (max(dat) > 50) {
    warning("The data layer of assay '", DefaultAssay(obj), "' looks like raw ",
            "counts (max ", round(max(dat)), "). Ranking and mean expression ",
            "will be wrong. Normalise before continuing.",
            call. = FALSE, immediate. = TRUE)
  }
  message("assays: ", paste(Assays(obj), collapse = ", "),
          " | reductions: ", paste(Reductions(obj), collapse = ", "),
          " | cells: ", ncol(obj))

  # --- cell_type ------------------------------------------------------------
  # Downstream code (and the chat's system prompt) expects a `cell_type` column.
  # Map it from whichever annotation column this object actually carries.
  CT_COL <- Sys.getenv("SCM_CELLTYPE_COL", "predicted_CellType_Broad")
  if (CT_COL %in% colnames(obj[[]])) {
    ct <- as.character(obj[[]][[CT_COL]])
    # Annotation transfer leaves unmapped cells as NA (or the string "NA").
    # Make that explicit rather than letting it become a silent group.
    n_na <- sum(is.na(ct) | ct == "NA")
    ct[is.na(ct) | ct == "NA"] <- "Unannotated"
    obj$cell_type <- factor(ct)
    message("cell_type <- ", CT_COL, " (", nlevels(obj$cell_type), " levels",
            if (n_na) paste0("; ", n_na, " unannotated cells") else "", ")")
  } else {
    warning("No '", CT_COL, "' column; set SCM_CELLTYPE_COL. Available: ",
            paste(colnames(obj[[]]), collapse = ", "),
            call. = FALSE, immediate. = TRUE)
  }

  # --- report composition, do NOT silently filter ---------------------------
  # This object still contains HTO doublets/negatives and cells that failed
  # mapping QC. Whether to drop them is an analysis decision, not something
  # this script should make for you.
  for (qc in c("HTO_classification.global", "mapping_error_QC", "hto_class")) {
    if (qc %in% colnames(obj[[]])) {
      tb <- table(obj[[]][[qc]], useNA = "ifany")
      message("  ", qc, ": ",
              paste(sprintf("%s=%d", names(tb), as.integer(tb)), collapse = "  "))
    }
  }
  if (nzchar(Sys.getenv("SCM_FILTER"))) {
    expr <- Sys.getenv("SCM_FILTER")
    keep <- with(obj[[]], eval(parse(text = expr)))
    message("SCM_FILTER [", expr, "] keeps ", sum(keep), "/", length(keep), " cells")
    obj <- obj[, which(keep)]
  } else {
    message("  (no SCM_FILTER set - using every cell as-is)")
  }

} else {

  # 5k PBMC v3 with TotalSeq-B antibodies: RNA + ADT in one file, so the app
  # exercises the multimodal path rather than RNA alone.
  h5 <- file.path(OUT_DIR, "5k_pbmc_protein_v3.h5")
  if (!file.exists(h5)) {
    url <- paste0("https://cf.10xgenomics.com/samples/cell-exp/3.0.2/",
                  "5k_pbmc_protein_v3/5k_pbmc_protein_v3_filtered_feature_bc_matrix.h5")
    message("Downloading pbmc5k CITE-seq (~16 MB) ...")
    # download.file() gets a 403 from the 10x CDN; curl works.
    if (system2("curl", c("-sL", "--max-time", "600", "-o", shQuote(h5),
                          shQuote(url))) != 0 || !file.exists(h5)) {
      stop("Download failed. Fetch the .h5 manually into ", OUT_DIR)
    }
  }

  raw <- Read10X_h5(h5)

  # Multimodal file -> named list; RNA-only file -> a single dgCMatrix
  if (is.list(raw)) {
    rna <- raw[["Gene Expression"]]
    adt <- raw[["Antibody Capture"]]
  } else {
    rna <- raw; adt <- NULL
  }

  obj <- CreateSeuratObject(rna, project = "pbmc5k",
                            min.cells = 3, min.features = 200)

  if (!is.null(adt)) {
    adt <- adt[, colnames(obj), drop = FALSE]
    obj[["ADT"]] <- CreateAssay5Object(counts = adt)
    message("Added ADT assay: ", nrow(adt), " antibodies")
  }

  # --- QC ---
  obj[["percent_mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_RNA > 200 &
                              nFeature_RNA < 5000 &
                              percent_mt   < 20)

  # --- ADT normalisation (CLR across cells, the standard for antibody counts) ---
  if ("ADT" %in% Assays(obj)) {
    DefaultAssay(obj) <- "ADT"
    obj <- NormalizeData(obj, normalization.method = "CLR", margin = 2,
                         verbose = FALSE)
    DefaultAssay(obj) <- "RNA"
  }

  # --- standard pipeline ---
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)

  # Multiple resolutions: prepShinyCellModular() can compute markers per
  # resolution, and it gives the chat layer more than one grouping to talk about.
  for (res in c(0.2, 0.5, 0.8)) {
    obj <- FindClusters(obj, resolution = res, verbose = FALSE)
  }
  Idents(obj) <- "RNA_snn_res.0.5"

  # --- heuristic cell type labels -----------------------------------------
  # Marker-score based, NOT a curated annotation. Good enough to make the chat
  # demo legible; replace with your own labels for anything real.
  markers <- list(
    "CD4 T"        = c("IL7R", "CCR7", "LTB", "CD3D", "CD3E"),
    "CD8 T"        = c("CD8A", "CD8B", "GZMK", "CD3D"),
    "NK"           = c("GNLY", "NKG7", "KLRD1", "TYROBP", "FCER1G"),
    "B"            = c("MS4A1", "CD79A", "CD79B", "TCL1A"),
    "CD14 Mono"    = c("CD14", "LYZ", "S100A8", "S100A9", "VCAN"),
    "FCGR3A Mono"  = c("FCGR3A", "MS4A7", "CDKN1C", "LST1"),
    "DC"           = c("FCER1A", "CST3", "CLEC10A", "CD1C"),
    "Platelet"     = c("PPBP", "PF4", "ITGA2B", "TUBB1")
  )

  avg <- AverageExpression(obj, assays = "RNA", layer = "data",
                           group.by = "RNA_snn_res.0.5", verbose = FALSE)$RNA
  avg <- as.matrix(avg)

  # Seurat prepends "g" to group names that start with a digit ("0" -> "g0").
  # Strip it so these match the cluster ids in obj$RNA_snn_res.0.5.
  colnames(avg) <- sub("^g(?=[0-9])", "", colnames(avg), perl = TRUE)

  # z-score each gene across clusters so highly expressed genes don't dominate
  z <- t(scale(t(avg)))
  z[!is.finite(z)] <- 0

  score <- vapply(markers, function(g) {
    g <- intersect(g, rownames(z))
    if (!length(g)) return(rep(-Inf, ncol(z)))
    colMeans(z[g, , drop = FALSE])
  }, numeric(ncol(z)))
  score <- matrix(score, nrow = ncol(z), ncol = length(markers),
                  dimnames = list(colnames(z), names(markers)))

  # A z-score always produces a winner, even when every gene in the winning set
  # is undetected — that silently mislabels clusters. So veto any call whose
  # marker set is not actually detected in that cluster.
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  clv <- factor(obj$RNA_snn_res.0.5)
  detect <- vapply(levels(clv), function(k)
    Matrix::rowMeans(dat[, clv == k, drop = FALSE] > 0),
    numeric(nrow(dat)))                                  # genes x clusters

  det_score <- vapply(markers, function(g) {
    g <- intersect(g, rownames(detect))
    if (!length(g)) return(rep(0, ncol(detect)))
    colMeans(detect[g, , drop = FALSE])
  }, numeric(ncol(detect)))
  det_score <- matrix(det_score, nrow = ncol(detect), ncol = length(markers),
                      dimnames = list(colnames(detect), names(markers)))

  win <- max.col(score, ties.method = "first")
  lab <- colnames(score)[win]
  names(lab) <- rownames(score)

  # detection rate of the winning marker set, per cluster
  det_win <- det_score[cbind(match(rownames(score), rownames(det_score)), win)]
  MIN_DETECT <- 0.10
  weak <- det_win < MIN_DETECT
  if (any(weak)) {
    message("Unclassified (winning marker set detected in <",
            100 * MIN_DETECT, "% of cells): cluster ",
            paste(sprintf("%s [%s, %.1f%%]", names(lab)[weak], lab[weak],
                          100 * det_win[weak]), collapse = "; "))
    lab[weak] <- paste0("Unclassified_", names(lab)[weak])
  }

  # de-duplicate: if two clusters win the same label, suffix them.
  # (ave() drops names, so index explicitly.)
  dup <- duplicated(lab) | duplicated(lab, fromLast = TRUE)
  if (any(dup)) {
    lab[dup] <- paste0(lab[dup], "_",
                       ave(seq_len(sum(dup)), lab[dup], FUN = seq_along))
  }

  ct <- unname(lab[as.character(obj$RNA_snn_res.0.5)])
  stopifnot("cluster -> cell_type lookup produced NAs" = !anyNA(ct))
  obj$cell_type <- factor(ct)

  # a fake donor/condition column so the proportions + pseudobulk tabs and the
  # chat's "compare groups" tools have something to group on
  obj$donor <- factor(sample(c("D1", "D2", "D3"), ncol(obj), replace = TRUE))
}

# ----------------------------- report + save --------------------------------
obj <- JoinLayers(obj)   # Seurat v5: single counts/data layer for downstream tools

message("\n--- object ---")
print(obj)
message("\ncell_type counts:")
print(table(obj$cell_type))
message("\nreductions: ", paste(Reductions(obj), collapse = ", "))

saveRDS(obj, OBJ_OUT)
message("\nWrote ", OBJ_OUT, " (",
        round(file.size(OBJ_OUT) / 1e6, 1), " MB)")
