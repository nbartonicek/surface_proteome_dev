#!/usr/bin/env Rscript

# ------------------------------------------------------------------
# Run report: LK-1 - step 01
#
# Assembles the run-level summary for LK1 from the pipeline's published output.
#
# This report is a RESULT, not a benchmark. Reports 01-09 asked how to do each
# step; this one says what the answer was for LK1. There are therefore no
# analysis scripts of mine to collate - the pipeline produced everything, and
# this step gathers its per-run summary tables into one place and draws the
# figures the report needs.
#
# SCOPE: run 260522 only. That is the re-sequenced LK1 library and it is what
# the pipeline processes. The 260423 pilot is a different, shallower sequencing
# of the same library and is NOT included - reports 01, 07 and 08 used it for
# method benchmarking, and its numbers should not be mixed with these. Nothing
# is merged across the two runs; Cell Ranger was pointed at the re-sequencing
# FASTQs alone.
#
# Run from the scripts/ directory - paths are relative to it.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
})

options(scipen = 999)

RUN     <- "260522_VH01624_461_222JLJVNX"
RES_NF  <- file.path("../results_nf", RUN)
out_dir <- "../results/benchmarking/run_report_LK1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(RES_NF)) stop("Cannot find pipeline output: ", RES_NF)

source("lab_archives/7.Benchmarking-cell_type_annotation/00.celltype_palette.R")

read_if <- function(name) {
  p <- file.path(RES_NF, paste0(RUN, "_", name, ".csv"))
  if (!file.exists(p)) { message("missing: ", basename(p)); return(NULL) }
  suppressMessages(read_csv(p, show_col_types = FALSE))
}

funnel   <- read_if("cell_count_funnel")
lost     <- read_if("cells_lost_by_step")
lineage  <- read_if("cells_lost_by_lineage")
overlap  <- read_if("emptydrops_cellbender_overlap")
numbat   <- read_if("numbat_summary")
nb_conf  <- read_if("numbat_confidence_summary")
nb_sig   <- read_if("numbat_signal_strength")
copykat  <- read_if("copykat_summary")

# ----------------------------
# 1. Funnel
# ----------------------------

if (!is.null(funnel)) {

  step_levels <- c("CellRanger", "EmptyDrops", "CellBender", "scDblFinder",
                   "HTO+Vireo demux", "Annotated (BoneMarrowMap)",
                   "Annotated & mapping QC pass")

  f <- funnel %>% mutate(step = factor(step, levels = step_levels)) %>% filter(!is.na(step))

  write_csv(f, file.path(out_dir, "01_cell_funnel.csv"))

  p <- ggplot(f, aes(step, n_cells, group = sample)) +
    geom_line(linewidth = 0.7, colour = "grey40") +
    geom_point(size = 3, colour = "#1B9E77") +
    geom_text(aes(label = scales::comma(n_cells)), vjust = -1.1, size = 3.2) +
    scale_y_continuous(labels = scales::comma,
                       expand = expansion(mult = c(0.05, 0.12))) +
    theme_bw(base_size = 12) +
    labs(title = "LK1: cells surviving each pipeline stage",
         subtitle = "EmptyDrops and CellBender are alternatives at the same point, not sequential",
         x = NULL, y = "Cells") +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))

  ggsave(file.path(out_dir, "01_cell_funnel.pdf"), p, width = 9, height = 5)
}

if (!is.null(lost))    write_csv(lost,    file.path(out_dir, "02_cells_lost_by_step.csv"))
if (!is.null(overlap)) write_csv(overlap, file.path(out_dir, "03_cell_caller_overlap.csv"))

# ----------------------------
# 2. Where the losses fall, by lineage
# ----------------------------

if (!is.null(lineage)) {

  write_csv(lineage, file.path(out_dir, "04_cells_lost_by_lineage.csv"))

  cols <- check_palette(lineage$lineage, lineage_cols)

  p_lin <- lineage %>%
    ggplot(aes(reorder(step, n_cells_lost, sum), n_cells_lost, fill = lineage)) +
    geom_col(width = 0.75) +
    coord_flip() +
    scale_fill_manual(values = cols) +
    scale_y_continuous(labels = scales::comma) +
    theme_bw(base_size = 11) +
    labs(title = "LK1: which lineages are lost at each transition",
         x = NULL, y = "Cells lost", fill = NULL) +
    theme(legend.position = "bottom")

  ggsave(file.path(out_dir, "02_cells_lost_by_lineage.pdf"), p_lin, width = 10, height = 5)
}

# ----------------------------
# 3. Cancer calling, both callers side by side
# ----------------------------
# The pipeline completed both callers for all four donors, which the standalone
# scripts did not - Numbat failed for two of them there.

if (!is.null(numbat) && !is.null(copykat)) {

  calls <- bind_rows(
    numbat  %>% transmute(donor, caller = "Numbat",
                          n_cells, pct_malignant = pct_tumor, status),
    copykat %>% transmute(donor, caller = "CopyKAT",
                          n_cells, pct_malignant = pct_aneuploid, status)
  )

  write_csv(calls, file.path(out_dir, "05_malignant_fraction_by_caller.csv"))

  p_calls <- calls %>%
    ggplot(aes(reorder(donor, pct_malignant), pct_malignant, fill = caller)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_text(aes(label = sprintf("%.1f", pct_malignant)),
              position = position_dodge(width = 0.8), hjust = -0.15, size = 3) +
    coord_flip(ylim = c(0, 108)) +
    scale_fill_manual(values = c(Numbat = "#E31A1C", CopyKAT = "#1B9E77")) +
    theme_bw(base_size = 12) +
    labs(title = "LK1: percent of cells called malignant, per donor",
         subtitle = "two independent CNV callers on the same cells",
         x = NULL, y = "Percent malignant", fill = NULL) +
    theme(legend.position = "bottom")

  ggsave(file.path(out_dir, "03_malignant_fraction_by_caller.pdf"), p_calls,
         width = 9, height = 4.5)
}

if (!is.null(numbat)) write_csv(numbat, file.path(out_dir, "06_numbat_summary.csv"))
if (!is.null(copykat)) write_csv(copykat, file.path(out_dir, "07_copykat_summary.csv"))

# ----------------------------
# 4. How much to trust each donor's Numbat call
# ----------------------------
# This is the part that stops the percentages above being read at face value.
# pct_ambiguous_p_cnv and the number of real segments say how much evidence the
# call rests on.

if (!is.null(nb_sig)) {

  write_csv(nb_sig, file.path(out_dir, "08_numbat_signal_strength.csv"))

  p_sig <- nb_sig %>%
    dplyr::select(donor, n_real_segments, median_seg_LLR, pct_ambiguous_p_cnv) %>%
    pivot_longer(-donor, names_to = "metric", values_to = "value") %>%
    mutate(metric = recode(metric,
                           n_real_segments     = "CNV segments called",
                           median_seg_LLR      = "median segment log-likelihood ratio",
                           pct_ambiguous_p_cnv = "percent of cells with ambiguous p_cnv")) %>%
    ggplot(aes(reorder(donor, value), value)) +
    geom_col(fill = "#2171B5", width = 0.7) +
    geom_text(aes(label = round(value, 1)), hjust = -0.2, size = 3) +
    coord_flip() +
    facet_wrap(~ metric, scales = "free_x") +
    theme_bw(base_size = 11) +
    labs(title = "LK1: how much evidence sits behind each donor's Numbat call",
         x = NULL, y = NULL) +
    theme(panel.grid.minor = element_blank())

  ggsave(file.path(out_dir, "04_numbat_signal_strength.pdf"), p_sig,
         width = 11, height = 4)
}

if (!is.null(nb_conf)) {

  write_csv(nb_conf, file.path(out_dir, "09_numbat_confidence.csv"))

  p_conf <- nb_conf %>%
    ggplot(aes(donor, pct_high_confidence, fill = compartment_opt)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    scale_fill_manual(values = c(tumor = "#E31A1C", normal = "grey70")) +
    theme_bw(base_size = 11) +
    labs(title = "LK1: percent of cells called with high confidence",
         x = NULL, y = "Percent high confidence", fill = NULL) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          legend.position = "bottom")

  ggsave(file.path(out_dir, "05_numbat_confidence.pdf"), p_conf, width = 9, height = 4.5)
}

# ----------------------------
# 5. Composition from the final object's metadata
# ----------------------------
# Read from the published annotate tables rather than the 450 MB object.

annot_tables <- list.files(file.path(RES_NF, "08_annotate"), pattern = "\\.csv$",
                           recursive = TRUE, full.names = TRUE)
annot_tables <- annot_tables[!grepl("(^|/)\\._", annot_tables)]

write_csv(tibble(table = basename(annot_tables), path = annot_tables),
          file.path(out_dir, "10_annotate_tables_available.csv"))

comp_file <- annot_tables[grepl("composition", basename(annot_tables))][1]

if (!is.na(comp_file)) {

  comp <- suppressMessages(read_csv(comp_file, show_col_types = FALSE))
  write_csv(comp, file.path(out_dir, "11_celltype_composition.csv"))

  ct_col <- intersect(c("predicted_CellType_Broad", "predicted_CellType", "celltype"),
                      names(comp))[1]
  sm_col <- intersect(c("sample_name", "sampleID", "sample", "donor"), names(comp))[1]
  pc_col <- intersect(c("percent", "pct", "fraction"), names(comp))[1]

  if (!is.na(ct_col) && !is.na(sm_col) && !is.na(pc_col)) {

    cols <- check_palette(comp[[ct_col]])

    p_comp <- comp %>%
      mutate(!!ct_col := factor(.data[[ct_col]],
                                levels = intersect(names(cols),
                                                   unique(as.character(.data[[ct_col]]))))) %>%
      ggplot(aes(.data[[sm_col]], .data[[pc_col]], fill = .data[[ct_col]])) +
      geom_col(width = 0.85, colour = "white", linewidth = 0.15) +
      scale_fill_manual(values = cols, na.value = "grey80") +
      theme_bw(base_size = 11) +
      labs(title = "LK1: cell type composition per donor",
           x = NULL, y = "Cells (%)", fill = NULL) +
      theme(axis.text.x = element_text(angle = 25, hjust = 1))

    ggsave(file.path(out_dir, "06_celltype_composition.pdf"), p_comp,
           width = 10, height = 5.5)
  }
}

# ----------------------------
# Report
# ----------------------------

cat("\n=== Cell funnel ===\n");        if (!is.null(funnel))  print(as.data.frame(funnel))
cat("\n=== Cell caller overlap ===\n");if (!is.null(overlap)) print(as.data.frame(overlap))
cat("\n=== Numbat ===\n");             if (!is.null(numbat))  print(as.data.frame(numbat))
cat("\n=== CopyKAT ===\n");            if (!is.null(copykat)) print(as.data.frame(copykat))
cat("\n=== Numbat signal strength ===\n"); if (!is.null(nb_sig)) print(as.data.frame(nb_sig))

cat("\nDone. Output directory:", out_dir, "\n")
