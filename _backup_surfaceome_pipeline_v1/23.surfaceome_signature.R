#!/usr/bin/env Rscript

# Builds a gene-level surfaceome evidence table from Knorr (whole-proteome
# CD32A-KO vs control K562 comparison) and the Cell Surface Protein Atlas
# (CSPA, S2_File.csv), then overlays the resulting high-confidence gene set
# as a per-cell AddModuleScore signature on the existing annotated Seurat
# object, so it can be seen directly on both the native and
# BoneMarrowMap-projected UMAPs.
#
# Bordeleau (evidence.txt) is a CD32 MS-IP pulldown, not a surface-proteome
# survey - confirmed directly with the user, since the earlier assumption
# that both Knorr and Bordeleau were general surface-detection datasets was
# wrong. Co-precipitating with a CD32 bait says nothing about whether a
# protein is itself surface-localized (it could be a cytoplasmic signaling
# partner, a nonspecific bead binder, etc.), so Bordeleau detection is kept
# as a separate, clearly-labeled informational column (CD32_pulldown_hit)
# rather than folded into the surfaceome evidence_tier - real information,
# just not surface-localization evidence.
#
# Deliberately reuses 22.proteome.R's already-computed outputs
# (protein_summary_by_dataset.csv) rather than re-parsing the raw Knorr/
# Bordeleau proteomics files - 22.proteome.R itself is untouched, it's
# scoped to a separate SNRNP200-correlation hypothesis.

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
})

# ----------------------------
# Paths
# ----------------------------

proteome_results_dir <- "../results/cryptic_surfaceome"
cspa_file             <- "../proteome/S2_File.csv"

out_dir <- "../results/surfaceome_signature"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# The annotated LK2-GEX object already carries both the native "umap" and
# BoneMarrowMap-projected "umap_projected" reductions (established
# convention throughout this project, e.g. 20.compare_shortread_longread_numbat.R)
seurat_rds <- "../results/seurat_annotated/260528_VH01624_464_222K7VKNX/demux_singlets_annotated_seurat.rds"

# ----------------------------
# 1. Load Knorr/Bordeleau summary (already computed by 22.proteome.R)
# ----------------------------

protein_summary_file <- file.path(proteome_results_dir, "protein_summary_by_dataset.csv")
stopifnot(file.exists(protein_summary_file))

protein_summary <- read_csv(protein_summary_file, show_col_types = FALSE)

ms_wide <- protein_summary %>%
  select(dataset, gene_names, detection_score, n_samples_detected) %>%
  pivot_wider(
    id_cols = gene_names,
    names_from = dataset,
    values_from = c(detection_score, n_samples_detected),
    names_glue = "{dataset}_{.value}"
  ) %>%
  rename(gene = gene_names) %>%
  mutate(
    in_Knorr = !is.na(Knorr_detection_score),
    # CD32 IP-MS pulldown hit - kept for information, not treated as
    # surfaceome evidence (see header comment for why)
    CD32_pulldown_hit = !is.na(Bordeleau_detection_score)
  ) %>%
  rename(
    CD32_pulldown_detection_score = Bordeleau_detection_score,
    CD32_pulldown_n_samples_detected = Bordeleau_n_samples_detected
  )

# ----------------------------
# 2. Load CSPA (Cell Surface Protein Atlas) - curated reference, not
# experimentally re-detected here
# ----------------------------

stopifnot(file.exists(cspa_file))

cspa <- read_csv(cspa_file, show_col_types = FALSE) %>%
  filter(organism == "Human") %>%
  transmute(
    gene = `ENTREZ gene symbol`,
    CSPA_category = `CSPA category`,
    CD_name = CD,
    in_CSPA = TRUE
  ) %>%
  filter(!is.na(gene), gene != "") %>%
  distinct(gene, .keep_all = TRUE)

# ----------------------------
# 3. Combine into one gene-level evidence table
# ----------------------------

surfaceome_signature <- full_join(ms_wide, cspa, by = "gene") %>%
  mutate(
    in_Knorr          = coalesce(in_Knorr, FALSE),
    CD32_pulldown_hit = coalesce(CD32_pulldown_hit, FALSE),
    in_CSPA           = coalesce(in_CSPA, FALSE),
    # Surfaceome evidence tier is derived from Knorr + CSPA only -
    # CD32_pulldown_hit is real information but not surface-localization
    # evidence, see header comment.
    n_MS_datasets_detected = as.integer(in_Knorr),
    evidence_tier = case_when(
      in_CSPA & n_MS_datasets_detected > 0 ~ "High confidence",
      n_MS_datasets_detected > 0           ~ "MS-only",
      in_CSPA                              ~ "CSPA-only",
      TRUE                                 ~ NA_character_
    )
  ) %>%
  filter(!is.na(evidence_tier)) %>%
  arrange(desc(evidence_tier == "High confidence"), desc(n_MS_datasets_detected))

write_csv(
  surfaceome_signature,
  file.path(out_dir, "surfaceome_signature_gene_level.csv")
)

cat("Surfaceome signature gene-level table:\n")
print(table(surfaceome_signature$evidence_tier))

high_confidence_genes <- surfaceome_signature %>%
  filter(evidence_tier == "High confidence") %>%
  pull(gene)

cat("\nHigh-confidence surface gene count:", length(high_confidence_genes), "\n")

writeLines(
  high_confidence_genes,
  file.path(out_dir, "high_confidence_surface_genes.txt")
)

# ----------------------------
# 4. Overlay as a per-cell signature score on the annotated Seurat object
# ----------------------------

if (!file.exists(seurat_rds)) {
  message("Annotated Seurat object not found, skipping UMAP overlay: ", seurat_rds)
} else {

  seu <- readRDS(seurat_rds)
  DefaultAssay(seu) <- "RNA"

  genes_present <- intersect(high_confidence_genes, rownames(seu))
  cat(
    "\nHigh-confidence genes present in RNA assay:", length(genes_present),
    " / ", length(high_confidence_genes), "\n"
  )

  if (length(genes_present) < 5) {
    message("Too few high-confidence genes present in the RNA assay - skipping AddModuleScore.")
  } else {

    seu <- AddModuleScore(
      seu,
      features = list(genes_present),
      name = "SurfaceomeSignature"
    )
    # AddModuleScore appends a trailing "1" to the name
    seu$SurfaceomeSignature <- seu$SurfaceomeSignature1
    seu$SurfaceomeSignature1 <- NULL

    for (reduction_name in intersect(c("umap", "umap_projected"), Reductions(seu))) {

      p <- FeaturePlot(
        seu,
        reduction = reduction_name,
        features = "SurfaceomeSignature"
      ) +
        ggtitle(paste0("Surfaceome signature score (", reduction_name, ")"))

      ggsave(
        file.path(out_dir, paste0("surfaceome_signature_", reduction_name, ".pdf")),
        p, width = 8, height = 6
      )
      print(p)
    }

    write_csv(
      seu@meta.data %>% as_tibble(rownames = "cell") %>%
        select(cell, any_of(c("sample_name", "predicted_CellType_Broad")), SurfaceomeSignature),
      file.path(out_dir, "surfaceome_signature_per_cell_scores.csv")
    )

    saveRDS(
      seu,
      file.path(out_dir, "demux_singlets_annotated_seurat_with_surfaceome_signature.rds")
    )
  }
}

cat("\nDone. Output directory:", out_dir, "\n")
