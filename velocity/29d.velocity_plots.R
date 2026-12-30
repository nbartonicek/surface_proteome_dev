library(velocyto.R)
library(Seurat)
library(dplyr)
library(readr)
library(ggplot2)
library(patchwork)

NF_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS <- "/scratch/users/nbartonicek/projects/amgen/results/velocity"
SAMPLE      <- "LK2-GEX"
FIG_DIR     <- file.path(VEL_RESULTS, SAMPLE, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load loom ─────────────────────────────────────────────────────────────
loom_file <- list.files(file.path(VEL_RESULTS, SAMPLE), pattern = "\\.loom$", full.names = TRUE)
stopifnot(length(loom_file) == 1)
message("Loading loom: ", loom_file)
ldat <- read.loom.matrices(loom_file)

spliced   <- ldat$spliced
unspliced <- ldat$unspliced

# Velocyto barcodes: <sample>:<barcode>x — strip to match pipeline barcodes
fix_barcodes <- function(mat) {
  colnames(mat) <- sub("^.*:", "", colnames(mat))
  colnames(mat) <- sub("x$", "", colnames(mat))
  colnames(mat) <- paste0(colnames(mat), "-1")
  mat
}
spliced   <- fix_barcodes(spliced)
unspliced <- fix_barcodes(unspliced)

# ── 2. Load metadata + projected UMAP ────────────────────────────────────────
meta <- read_csv(file.path(NF_RESULTS, "11_final", SAMPLE, "tables", "LK2_final_metadata.csv"),
                 show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  filter(mapping_error_QC == "Pass")

umap <- read_csv(file.path(NF_RESULTS, "08_annotate", SAMPLE, "tables", "querydata_projected_labeled.csv"),
                 show_col_types = FALSE) %>%
  rename(barcode = 1) %>%
  select(barcode, UMAP1_projected, UMAP2_projected)

meta <- meta %>% left_join(umap, by = "barcode") %>%
  filter(!is.na(UMAP1_projected), barcode %in% colnames(spliced))

# Subset matrices to QC-passing cells with UMAP coords
keep <- meta$barcode
spliced   <- spliced[,   keep]
unspliced <- unspliced[, keep]

# UMAP embedding matrix (rows = cells)
emb <- meta %>% select(UMAP1_projected, UMAP2_projected) %>%
  as.matrix()
rownames(emb) <- meta$barcode

message(sprintf("Cells: %d, Genes: %d", ncol(spliced), nrow(spliced)))

# ── 3. Estimate velocity ──────────────────────────────────────────────────────
# Filter genes with low counts
spliced   <- filter.genes.by.cluster.expression(spliced,   meta$predicted_CellType_Broad, min.max.cluster.average = 0.5)
unspliced <- filter.genes.by.cluster.expression(unspliced, meta$predicted_CellType_Broad, min.max.cluster.average = 0.05)

genes_use <- intersect(rownames(spliced), rownames(unspliced))
message(sprintf("Genes used for velocity: %d", length(genes_use)))

rvel <- gene.relative.velocity.estimates(
  spliced[genes_use, ],
  unspliced[genes_use, ],
  deltaT        = 1,
  kCells        = 20,
  fit.quantile  = 0.02,
  n.cores       = 4
)

# ── 4. Colour palettes ────────────────────────────────────────────────────────
make_palette <- function(vals) {
  lvls <- sort(unique(na.omit(vals)))
  cols <- setNames(scales::hue_pal()(length(lvls)), lvls)
  cols
}

colour_vars <- list(
  cell_type  = list(col = meta$predicted_CellType_Broad,  label = "Cell type"),
  donor      = list(col = meta$sample_name,               label = "Donor"),
  copykat    = list(col = meta$copykat_call,              label = "CopyKAT"),
  numbat     = list(col = meta$numbat_compartment,        label = "Numbat compartment")
)

# ── 5. Velocity UMAP plots ────────────────────────────────────────────────────
for (var in names(colour_vars)) {
  cv    <- colour_vars[[var]]
  cells <- cv$col
  pal   <- make_palette(cells)
  cell_colours <- pal[as.character(cells)]
  cell_colours[is.na(cell_colours)] <- "grey80"

  pdf(file.path(FIG_DIR, sprintf("velocity_umap_%s.pdf", var)), width = 10, height = 8)
  show.velocity.on.embedding.cor(
    emb,
    rvel,
    n          = 200,
    scale      = "sqrt",
    cell.colors = ac(cell_colours, alpha = 0.8),
    cex        = 0.6,
    arrow.scale = 3,
    show.grid.flow = TRUE,
    min.grid.cell.mass = 0.5,
    grid.n     = 40,
    arrow.lwd  = 1.2,
    do.par     = FALSE,
    main       = paste0(SAMPLE, " — velocity by ", cv$label)
  )
  # Legend
  legend("bottomleft", legend = names(pal), fill = pal, cex = 0.7, bty = "n",
         title = cv$label)
  dev.off()
  message("Saved: velocity_umap_", var, ".pdf")
}

# ── 6. Phase portraits for key AML/HSC markers ───────────────────────────────
key_genes <- intersect(
  c("CD34", "MPO", "ELANE", "HBA1", "HBB", "CD3D", "CD79A", "GATA1", "GATA2",
    "SPI1", "CEBPA", "MYC", "BCL2", "TP53"),
  genes_use
)

if (length(key_genes) > 0) {
  pdf(file.path(FIG_DIR, "velocity_phase_portraits.pdf"), width = 12, height = 4 * ceiling(length(key_genes) / 3))
  par(mfrow = c(ceiling(length(key_genes) / 3), 3))
  for (g in key_genes) {
    gene.relative.velocity.estimates(
      spliced[g, , drop = FALSE],
      unspliced[g, , drop = FALSE],
      deltaT       = 1,
      kCells       = 20,
      fit.quantile = 0.02,
      show.gene    = g,
      old.fit      = rvel,
      do.par       = FALSE
    )
  }
  dev.off()
  message("Saved: velocity_phase_portraits.pdf")
}

message("Done. Figures in: ", FIG_DIR)
