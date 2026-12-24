# Candidate explorer: interactive version of script 61's prioritisation score.
#
# Run from R (any machine with the bioinf_scratch share mounted):
#   shiny::runApp("/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen/scripts/apps/candidate_explorer")
#
# Reads only the precomputed files written by scripts/61.1.candidate_app_export.Rmd
# (results/candidate_app); re-render that report after script 61 changes.

# HDF5 file locking fails on SMB shares; the app only reads, so locking is
# switched off before rhdf5 is loaded.
Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")

# Packages: shiny + bslib for the interface, plotly for the clickable
# ranking, DT for tables, ggplot2 + scattermore (fast rasterised points) +
# patchwork for the gene plots, rhdf5 to read one gene's per-cell counts.
suppressPackageStartupMessages({
  library(shiny); library(bslib); library(plotly); library(DT)
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(ggplot2); library(scattermore); library(patchwork); library(scales)
  library(Matrix); library(rhdf5)
})
theme_set(theme_bw(base_size = 12))

# ---- Data (loaded once per R session) ----
# Data folder: the CANDIDATE_APP_DATA environment variable when set (the
# container sets it, see Dockerfile); otherwise found relative to this
# folder, because runApp() sets the working directory here:
# scripts/apps/candidate_explorer -> results/candidate_app.
DATA_DIR <- normalizePath(Sys.getenv("CANDIDATE_APP_DATA", unset = file.path("..", "..", "..", "results", "candidate_app")), mustWork = TRUE)
meta  <- readRDS(file.path(DATA_DIR, "meta.rds"))
genes <- readRDS(file.path(DATA_DIR, "genes.rds"))
rna_dot <- readRDS(file.path(DATA_DIR, "rna_dot.rds"))
thr   <- readRDS(file.path(DATA_DIR, "thresholds.rds"))
cells <- readRDS(file.path(DATA_DIR, "cells.rds"))
cite  <- readRDS(file.path(DATA_DIR, "cite.rds"))
iso   <- readRDS(file.path(DATA_DIR, "isoforms.rds"))
H5 <- file.path(DATA_DIR, "rna_display_counts.h5")
h5_genes <- as.character(h5read(H5, "genes"))
h5_ptr <- as.numeric(h5read(H5, "indptr"))
stopifnot(identical(as.character(h5read(H5, "cells")), cells$cell))
h5closeAll()

# Normal human tissue reference (script 61.1.1): HPA protein, Tabula Sapiens
# RNA, GTEx RNA, kept apart. Optional: without the file the app runs as
# before and the normal-tissue panel says it is missing. Its per-gene summary
# is joined to the gene table (columns the gene table already has are not
# taken twice).
NREF_PATH <- file.path(DATA_DIR, "normal_ref.rds")
NREF <- if (file.exists(NREF_PATH)) readRDS(NREF_PATH) else NULL
NT_COLS <- c("gtex_max_tpm", "gtex_max_tissue", "gtex_n_tissues_ge1", "ts_max_frac", "ts_max_frac_unit", "ts_max_frac_donors",
             "ts_bm_hspc_frac", "hpa_max_level", "hpa_max_where", "hpa_rel", "pred_membrane", "loc_class", "ev_rna", "ev_protein",
             "rna_bulk_sc_discordant", "n_sources", "sources")
if (!is.null(NREF)) {
  genes <- genes %>% left_join(NREF$summary %>% select(-any_of(setdiff(names(genes), "gene")), -scored), by = "gene")
} else {
  for (cn in NT_COLS) genes[[cn]] <- NA
}
stopifnot(!anyDuplicated(genes$gene))
NT_PRIORITY <- c("Heart", "Lung", "Liver", "Kidney", "Brain", "Bone marrow")
EV_LEVELS <- c("Expression detected", "Not detected in available data", "Insufficient evidence")
HPA_REL_LEVELS <- c("Uncertain", "Approved", "Supported", "Enhanced")

AML_GROUPS <- meta$aml_groups
# Surface = Bordeleau 2024 SPAT only, binary (script 61); the cut-off is a
# sidebar choice, default > 8. Classes are recomputed from SPAT in scored().
TIER_LEVELS <- c("surface (SPAT above cut-off)", "not surface")
# Hex only: plotly (browser side) does not know R colour names like grey75.
TIER_COLS <- setNames(c("#D95F02", "#BFBFBF"), TIER_LEVELS)
GENO_LEVELS <- c("Normal", "TP53", "FLT3", "KRAS/NRAS", "Other")
# Named group colours of scripts 50 / 50.1 (other = light grey).
GROUP_COLS <- c(`normal HSC` = "#2171B5", `TP53 HSC` = "#B2182B", `FLT3 HSC` = "#E08214", `FLT3/KRAS GMP` = "#7B3294", other = "grey85")
# Script 61's weights (specificity and breadth are at 0 there).
DEFAULT_W <- c(target = 1, penetrance = 1, absence = 1, surface = 1, isoform = 0.25, specificity = 0, breadth = 0, normal_breadth = 0)
# Normal-tissue components (weight 0 by default, so the default ranking is
# script 61's). A gene without the measurement leaves that component out of
# its own weighted mean instead of getting a value (missing is not zero).
NT_W <- c(nt_tissue = 0, nt_celltype = 0, nt_breadth = 0, nt_hspc = 0, nt_contrast = 0)
NT_W_LABELS <- c(nt_tissue = "Low max normal tissue RNA (GTEx, max median TPM)",
                 nt_celltype = "Low max normal cell-type RNA (Tabula Sapiens, max % cells)",
                 nt_breadth = "Narrow normal tissue breadth (GTEx tissues >= 1 TPM)",
                 nt_hspc = "Low normal HSC / GMP expression (this cohort's normals)",
                 nt_contrast = "AML-to-normal contrast (AML % cells - Tabula Sapiens max % cells)")
# A mature cell type counts as "expressing" a gene in the header note when
# >= this % of its cells do (script 61's normal_breadth_pct).
NB_PCT <- 5
# Threshold matrices are indexed by gene name; every app gene must be there.
stopifnot(all(genes$gene %in% rownames(thr$pen$k1)), all(genes$gene %in% rownames(rna_dot$pct10$k1)))
K_CHOICES <- setNames(paste0("k", thr$k), sprintf(">= %d count%s", thr$k, ifelse(thr$k == 1, "", "s")))

# One gene's counts for the display cells, from the HDF5 file: only the
# gene's slice of the sparse column is read. Small in-memory cache, so going
# back to a gene is instant.
.cache <- new.env()
gene_counts <- function(g) {
  if (!is.null(.cache[[g]])) return(.cache[[g]])
  j <- match(g, h5_genes); x <- numeric(nrow(cells))
  if (is.na(j)) return(NULL)
  a <- h5_ptr[j]; b <- h5_ptr[j + 1]
  if (b > a) {
    idx <- list((a + 1):b)
    x[h5read(H5, "indices", index = idx) + 1] <- h5read(H5, "counts", index = idx)
    h5closeAll()
  }
  if (length(ls(.cache)) > 50) rm(list = ls(.cache), envir = .cache)
  .cache[[g]] <- x; x
}

# Meaning of each field in the "Values" tab, in display order. "(current
# settings)" = recomputed from the sidebar; "(script 61)" = fixed values of
# script 61 (>= 1 count, all four contrasts).
FIELD_DESC <- tribble(
  ~field, ~meaning,
  "gene", "gene symbol",
  "rank", "rank under the current weights, 1 = best (current settings)",
  "score", "weighted mean of the components, 0-1 (current settings)",
  "control_status", "Bordeleau 2024 clinical antigen: Active = antibody in an ongoing AML trial, Inactive = not currently",
  "control_label", "clinical antigen name with its alias",
  "c_target", "target component: percentile rank of the best t over the selected contrasts (current settings)",
  "c_penetrance", "penetrance component: percentile rank of % AML cells expressing, best selected group (current settings)",
  "c_absence", "absence component: 1 - percentile rank of the max % normal mature cells (or max CPM) (current settings)",
  "c_normal_breadth", "normal breadth component: 1 - percentile rank of the median % normal mature cells over the mature cell types (current settings)",
  "c_surface", "surface component: 1 if SPAT is above the cut-off (and MS-detected, if required), else 0 (current settings)",
  "c_isoform", "isoform component: 1 if the gene has an AML-only novel isoform (script 51)",
  "c_specificity", "specificity component: percentile rank of max(t+) x tau over the selected contrasts (current settings)",
  "c_breadth", "breadth component: percentile rank of the min t over the selected contrasts (current settings)",
  "surface_tier", "surface class under the current SPAT cut-off and MS option (current settings)",
  "sel_max_t", "best moderated t over the selected contrasts (current settings)",
  "sel_penetrance", "% AML cells expressing at the penetrance threshold: median over donors, best selected group (current settings)",
  "sel_absence", "max % normal mature cells (worst mature cell type) at the absence threshold, or max CPM (current settings)",
  "sel_absence_type", "the worst normal mature cell type at the absence threshold (current settings)",
  "sel_mature_median", "median % normal mature cells over the mature cell types at the absence threshold; the raw value behind normal breadth (current settings)",
  "sel_n_mature_expr", "number of normal mature cell types with >= 5% of cells expressing, at the absence threshold (current settings)",
  "sel_tau", "tau over the selected contrasts: 1 = up in one contrast only, 0 = equally up in all (current settings)",
  "sel_spec_contrast", "contrast with the strongest up t among the selected ones (current settings)",
  "sel_spec_strength", "max(t+) x tau, the raw value behind specificity (current settings)",
  "sel_min_t", "lowest t over the selected contrasts, untested = 0; the raw value behind breadth (current settings)",
  "max_t", "best moderated t over all four contrasts, AML group vs matching normal (script 50 limma-voom; script 61)",
  "best_contrast", "contrast with that best t (script 61)",
  "best_logFC", "log2 fold change in that contrast (script 61)",
  "best_FDR", "FDR in that contrast (script 61)",
  "n_contrasts_tested", "contrasts in which the gene was tested (passed filterByExpr in script 50)",
  "n_contrasts_up", "contrasts with FDR < 0.05 and log2FC >= 1",
  "contrasts_up", "names of those contrasts",
  "t_TP53_HSC", "moderated t, TP53 HSC vs normal HSC (NA = not tested)",
  "t_FLT3_HSC", "moderated t, FLT3 HSC vs normal HSC (NA = not tested)",
  "t_FLT3_GMP", "moderated t, FLT3 GMP vs normal GMP (NA = not tested)",
  "t_KRAS_GMP", "moderated t, KRAS GMP vs normal GMP (NA = not tested)",
  "tau", "tau over all four contrasts (script 61)",
  "specific_contrast", "contrast with the strongest up t over all four (script 61)",
  "spec_strength", "max(t+) x tau over all four contrasts (script 61)",
  "min_t", "lowest t over all four contrasts, untested = 0 (script 61)",
  "penetrance", "% AML cells with >= 1 count: median over donors, best AML group (script 61)",
  "best_pen_group", "AML group with that best penetrance (script 61)",
  "pct_TP53_HSC", "% TP53 HSC cells with >= 1 count, median over donors",
  "pct_FLT3_HSC", "% FLT3 HSC cells with >= 1 count, median over donors",
  "pct_FLT3_GMP", "% FLT3 GMP cells with >= 1 count, median over donors",
  "pct_KRAS_GMP", "% KRAS GMP cells with >= 1 count, median over donors",
  "pct_normal_HSC", "% normal HSC cells with >= 1 count, pooled over normal donors (context only)",
  "pct_normal_GMP", "% normal GMP cells with >= 1 count, pooled over normal donors (context only)",
  "mature_max_pct", "max % normal mature cells: highest % expressing (>= 1 count) among the normal mature cell types, pooled over the 5 normal donors (script 61)",
  "mature_max_type", "the normal mature cell type with that highest %",
  "mature_max_cpm", "max CPM: highest pseudobulk CPM among the normal mature cell types",
  "mature_median_pct", "median % normal mature cells over the mature cell types, >= 1 count (script 61)",
  "n_mature_types_expr", "normal mature cell types with >= 5% of cells expressing, >= 1 count (script 61)",
  "SPAT", "Bordeleau 2024 gene-level SPAT score (predicted surface localisation, 0-10; NA = below 8 or not scored)",
  "SPAT_ms", "SPAT as recorded in the protein db, which only covers MS-detected proteins",
  "bordeleau_ms_detected", "protein detected by Bordeleau's surface mass spectrometry on AML specimens",
  "bordeleau_pct_AML", "% of Bordeleau's 100 AML specimens in which the protein was detected",
  "bordeleau_class", "protein db class of Bordeleau surface proteins vs the healthy-control proteome comparisons",
  "CSPA_category", "Cell Surface Protein Atlas category (context only; not used in the score)",
  "n_aml_only_isoforms", "AML-only novel isoforms of the gene (script 51: present in an AML group, 0 counts in every normal-donor cell)",
  "best_isoform", "the most expressed of those isoforms",
  "best_isoform_cpm", "its CPM in its best AML group",
  "isoform_groups", "AML groups in which the gene's AML-only isoforms are present",
  "has_isoform", "TRUE if the gene has at least one AML-only novel isoform",
  "c_nt_tissue", "normal tissue component: 1 - percentile rank of the GTEx max median TPM; NA = gene not in GTEx (left out of the score) (current settings)",
  "c_nt_celltype", "normal cell-type component: 1 - percentile rank of the Tabula Sapiens max % cells; NA = not available (current settings)",
  "c_nt_breadth", "normal breadth (atlas) component: 1 - percentile rank of the GTEx tissues with median TPM >= 1; NA = not in GTEx (current settings)",
  "c_nt_hspc", "normal HSPC component: 1 - percentile rank of the higher of % normal HSC and % normal GMP cells (this cohort) (current settings)",
  "c_nt_contrast", "AML-to-normal component: percentile rank of AML % cells (best selected group, >= 1 count) minus the Tabula Sapiens max % cells; NA = not available (current settings)",
  "sel_nt_contrast", "AML % cells (best selected group, >= 1 count) minus Tabula Sapiens max % cells (both 10x RNA, different sequencing depth) (current settings)",
  "gtex_max_tpm", "GTEx v10: highest median TPM over the normal tissues (bulk RNA; cell lines excluded)",
  "gtex_max_tissue", "GTEx tissue with that highest median TPM",
  "gtex_median_tpm", "GTEx: median over whole tissues of the median TPM",
  "gtex_n_tissues_ge1", "GTEx: whole tissues with median TPM >= 1 (normal tissue breadth)",
  "ts_max_frac", "Tabula Sapiens v2: highest fraction of cells with >= 1 count over organ x cell type units (10x cells, >= 20 cells per unit)",
  "ts_max_frac_unit", "Tabula Sapiens organ || cell type with that highest fraction",
  "ts_max_frac_donors", "donors behind that unit (1 = single donor, less reliable)",
  "ts_max_mean", "Tabula Sapiens: highest mean log1p(CP10k) over the units",
  "ts_max_mean_unit", "Tabula Sapiens unit with that highest mean",
  "ts_median_frac", "Tabula Sapiens: median over units of the fraction of cells detected",
  "ts_n_units_ge10pct", "Tabula Sapiens: units with >= 10% of cells detected",
  "ts_tau", "Tabula Sapiens tau over units on the mean: 1 = one cell type only, 0 = even (heterogeneity across cell types)",
  "ts_bm_hspc_frac", "Tabula Sapiens bone marrow stem / progenitor cells (HSC, CMP, precursor, erythroid progenitor): highest fraction detected",
  "hpa_max_level", "HPA v25.1 IHC: highest staining level in any normal tissue / cell type (ordinal; not a concentration)",
  "hpa_max_where", "HPA tissue: cell type with that highest level",
  "hpa_n_tissues_detected", "HPA: tissues with staining above Not detected",
  "hpa_rel", "HPA IHC antibody reliability (Enhanced > Supported > Approved > Uncertain)",
  "protein_class", "HPA protein classes",
  "pred_membrane", "HPA: predicted membrane protein (sequence-based prediction)",
  "pred_secreted", "HPA: predicted secreted protein (sequence-based prediction)",
  "rel_ihc", "HPA reliability of the tissue IHC",
  "rel_if", "HPA reliability of the immunofluorescence location",
  "if_main", "HPA main subcellular location (immunofluorescence in cell lines)",
  "if_additional", "HPA additional subcellular locations (immunofluorescence in cell lines)",
  "loc_class", "membrane (IF) = plasma membrane or cell junctions among the IF locations; intracellular (IF) = IF locations, none membrane; NA = no IF data",
  "aml_minus_ts_pct", "penetrance (% AML cells, best group, >= 1 count) minus Tabula Sapiens max % cells",
  "gtex_call", "GTEx: detected (max median TPM >= 1) or not detected",
  "ts_call", "Tabula Sapiens: detected (>= 5% cells in a unit), not detected (< 1%) or low / uncertain",
  "ev_rna", "RNA evidence (GTEx + Tabula Sapiens): Expression detected / Not detected in available data / Insufficient evidence; describes the data, not safety",
  "ev_protein", "protein evidence (HPA IHC): Expression detected / Not detected in available data / Insufficient evidence; describes the data, not safety",
  "rna_bulk_sc_discordant", "TRUE when GTEx (bulk) and Tabula Sapiens (single cell) disagree on detection",
  "n_sources", "reference sources with data for the gene (HPA IHC, Tabula Sapiens, GTEx; 0-3)",
  "sources", "which reference sources have data"
)

# Isoform types and the colour family of each (isoforms of one type get
# shades of its family); N_ISO isoforms are drawn individually per gene.
ISO_TYPES <- c("canonical", "other known", "novel", "AML-only novel")
ISO_FAMILY <- list(canonical = c("#08306B", "#08306B"), `other known` = c("#2171B5", "#9ECAE1"),
                   novel = c("#FEC44F", "#FFF7BC"), `AML-only novel` = c("#B30000", "#FC8D59"))
N_ISO <- 6

# Antibodies per gene (a gene can have more than one).
ab_of <- split(cite$ab_gene$adt, cite$ab_gene$gene)

# ---- Plot helpers ----

# Donor x cell type dot plot, as script 50.1 section 4: rows = donors
# grouped by genotype, columns = cell types in hierarchy order with the
# palette strip underneath; size = % cells, colour = mean, capped at the
# 99th percentile.
dot_plot <- function(units, pct, value, title, value_lab, kind = c("rna", "cite", "iso")) {
  kind <- match.arg(kind)
  d <- units %>% mutate(pct = pct, value = value, genotype_group = factor(meta$donor_geno[donor], levels = GENO_LEVELS),
                        donor = factor(donor, levels = rev(meta$donor_order)), celltype = factor(celltype, levels = meta$celltype_levels))
  hi <- max(quantile(d$value, 0.99, na.rm = TRUE), 1e-6)
  col_scale <- switch(kind,
    rna  = scale_colour_gradientn(colours = c("grey88", "#FEE08B", "#F46D43", "#A50026"), limits = c(0, hi), oob = squish, name = value_lab),
    cite = scale_colour_viridis_c(option = "D", limits = c(NA, hi), oob = squish, name = value_lab),
    iso  = scale_colour_viridis_c(option = "C", end = 0.9, limits = c(0, hi), oob = squish, name = value_lab))
  # Isoforms are detected in few cells: size scale stops at 20% (as 50.1).
  size_scale <- if (kind == "iso") scale_size_area(max_size = 4, limits = c(0, 20), breaks = c(5, 10, 20), labels = c("5", "10", ">= 20"), oob = squish, name = "% cells")
                else scale_size_area(max_size = 4, limits = c(0, 100), breaks = c(10, 50, 100), name = "% cells")
  p <- ggplot(d, aes(celltype, donor)) + geom_point(aes(size = pct, colour = value)) +
    facet_grid(genotype_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_discrete(drop = FALSE) + size_scale + col_scale + labs(title = title, x = NULL, y = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 8),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8),
          panel.spacing = unit(1, "pt"), plot.title = element_text(face = "bold", size = 12))
  strip <- ggplot(tibble(celltype = factor(meta$celltype_levels, levels = meta$celltype_levels)), aes(celltype, 1, fill = celltype)) +
    geom_tile() + scale_fill_manual(values = meta$celltype_cols, guide = "none") + scale_x_discrete(drop = FALSE) + theme_void() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 8))
  p / strip + plot_layout(heights = c(1, 0.03))
}

# UMAP coloured by a per-cell value, cells drawn in order of value so the
# expressing cells sit on top; colour capped at the 99th percentile.
umap_value <- function(d, x, y, v, title, kind = "rna") {
  d <- d %>% mutate(v = v) %>% filter(!is.na(.data[[x]])) %>% arrange(v)
  hi <- max(quantile(d$v, 0.99, na.rm = TRUE), 1e-6)
  sc <- if (kind == "rna") scale_colour_gradientn(colours = c("grey88", "#FEE08B", "#F46D43", "#A50026"), limits = c(0, hi), oob = squish, name = NULL)
        else scale_colour_viridis_c(option = "D", limits = c(NA, hi), oob = squish, name = NULL)
  ggplot(d, aes(.data[[x]], .data[[y]], colour = v)) + geom_scattermore(pointsize = 2.2, pixels = c(900, 900)) + sc +
    theme_void(base_size = 12) + labs(title = title) + theme(plot.title = element_text(face = "bold"), legend.key.width = unit(0.3, "cm"))
}

# Reference UMAPs (drawn once): stem/progenitor UMAP by script 50's named
# group, projected UMAP by broad cell type (shared palette).
ref_sp <- ggplot(cells %>% filter(!is.na(UMAP1)) %>% mutate(g = ifelse(sp_group %in% names(GROUP_COLS), sp_group, "other")) %>% arrange(g != "other"),
                 aes(UMAP1, UMAP2, colour = g)) + geom_scattermore(pointsize = 2.2, pixels = c(900, 900)) +
  scale_colour_manual(values = GROUP_COLS, name = NULL) + theme_void(base_size = 12) +
  labs(title = "Stem/progenitor UMAP: script 50 groups") + theme(plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(override.aes = list(size = 3)))
ref_proj <- ggplot(cells %>% mutate(celltype = factor(celltype, levels = meta$celltype_levels)), aes(pUMAP1, pUMAP2, colour = celltype)) +
  geom_scattermore(pointsize = 2.2, pixels = c(900, 900)) + scale_colour_manual(values = meta$celltype_cols, name = NULL) +
  theme_void(base_size = 12) + labs(title = "BoneMarrowMap projection: cell type") + theme(plot.title = element_text(face = "bold"), legend.text = element_text(size = 8)) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1))

# ---- UI ----
weight_slider <- function(id, label, value) sliderInput(id, label, min = 0, max = 2, value = value, step = 0.05, ticks = FALSE)

ui <- page_navbar(
  title = "AML candidate explorer", theme = bs_theme(bootswatch = "flatly"), fillable = FALSE,
  nav_panel("Explore",
    layout_sidebar(
      sidebar = sidebar(width = 330,
        selectizeInput("gene", "Gene", choices = NULL, options = list(placeholder = "type a gene")),
        tags$h6("Component weights"),
        weight_slider("w_target", "Target: up in AML vs matching normal", DEFAULT_W[["target"]]),
        weight_slider("w_penetrance", "Penetrance in AML group", DEFAULT_W[["penetrance"]]),
        weight_slider("w_absence", "Absence in normal mature cells (worst type)", DEFAULT_W[["absence"]]),
        weight_slider("w_normal_breadth", "Normal breadth: low level across many mature types (median)", DEFAULT_W[["normal_breadth"]]),
        weight_slider("w_surface", "Surface (Bordeleau 2024 SPAT)", DEFAULT_W[["surface"]]),
        weight_slider("w_isoform", "AML-only novel isoform", DEFAULT_W[["isoform"]]),
        weight_slider("w_specificity", "Specificity: strong in one contrast only (tau)", DEFAULT_W[["specificity"]]),
        weight_slider("w_breadth", "Breadth: up in all contrasts (min t)", DEFAULT_W[["breadth"]]),
        actionButton("reset", "Reset weights", class = "btn-sm btn-outline-secondary"),
        tags$hr(),
        selectInput("k", "Penetrance: an AML cell expresses a gene at", choices = K_CHOICES, selected = "k1"),
        selectInput("k_abs", "Absence: a normal mature cell expresses a gene at", choices = K_CHOICES, selected = "k1"),
        checkboxGroupInput("contrasts", "Contrasts (target, specificity, breadth)", choices = AML_GROUPS, selected = AML_GROUPS),
        checkboxGroupInput("groups", "Groups for penetrance", choices = AML_GROUPS, selected = AML_GROUPS),
        radioButtons("absence_measure", "Absence measured as", c("max % normal mature cells (worst mature cell type)" = "pct",
                                                                 "max CPM (worst mature cell type)" = "cpm")),
        selectInput("spat_cut", "Surface = Bordeleau SPAT score", choices = c("> 8 (scripts 50.1, 51, 61)" = "8", ">= 8 (Bordeleau's own cut-off)" = "7",
                                                                             "> 9 (10 only)" = "9", ">= 7" = "6"), selected = "8"),
        checkboxInput("need_ms", "also require detection in Bordeleau's AML mass spec", FALSE),
        radioButtons("surface_mode", NULL, c("surface as a weighted component" = "weight", "rank surface genes only" = "only")),
        checkboxInput("label_controls", "Label clinical antigens", TRUE)
      ),
      layout_columns(col_widths = c(7, 5),
        card(full_screen = TRUE, card_header("Ranked genes (click a point to select)"),
             radioButtons("xrange", NULL, c("all genes" = "all", "top 1000" = "1000", "top 200" = "200"), inline = TRUE),
             plotlyOutput("hockey", height = "520px")),
        card(full_screen = TRUE, card_header("Top 300 under the current weights (click a row)"), DTOutput("top"))
      ),
      card(full_screen = TRUE, card_header(uiOutput("gene_title")),
        navset_card_tab(
          nav_panel("Score profile", plotOutput("violins", height = "720px")),
          nav_panel("Across patients and cell types",
                    plotOutput("dot_rna", height = "560px"), uiOutput("cite_dot_ui")),
          nav_panel("UMAPs",
                    radioButtons("umap_mod", NULL, c("RNA" = "rna", "CITE-seq protein" = "cite"), inline = TRUE),
                    plotOutput("umaps", height = "900px")),
          nav_panel("Isoforms",
                    uiOutput("iso_select_ui"), plotOutput("iso_usage", height = "420px"), uiOutput("iso_struct_ui"),
                    tags$p(class = "text-muted small", "Structure only: whether an isoform keeps the protein's extracellular part needs ORF / topology prediction (not done here)."),
                    plotOutput("iso_dot", height = "560px"),
                    DTOutput("iso_table")),
          nav_panel("Values", tableOutput("gene_values"))
        ))
    )),
  nav_panel("Methods", card(card_body(
    markdown(paste0(
"### What the score is

Script 61 (`61.candidate_prioritisation.Rmd`) scores every gene tested in script 50's pseudobulk DE (",
format(nrow(genes), big.mark = ","), " genes). Each component runs 0-1 and the score is their weighted mean:

- **Target:** moderated t of script 50's pseudobulk contrasts (TP53 HSC and FLT3 HSC vs normal HSC; FLT3 GMP and KRAS GMP vs normal GMP), the best of the selected contrasts, as a percentile rank across genes.
- **Penetrance:** % of the AML group's cells with >= 1 count, median over donors, the best of the selected groups, as a percentile rank.
- **Absence:** 1 - percentile rank of the **max % normal mature cells**. For each normal mature cell type (myeloid / DC, lymphoid, erythroid; the five normal donors pooled; >= 20 cells), the % of cells expressing the gene; the max is the **worst cell type**, because hitting any one normal population is enough for toxicity. The CPM option uses the highest pseudobulk CPM among the same cell types instead.
- **Surface:** 1 = Bordeleau 2024 gene-level SPAT score above the chosen cut-off (default > 8, as scripts 50.1 / 51 / 61; Bordeleau used >= 8), else 0. SPAT is a *prediction* of surface localisation, taken from Bordeleau's Table S4, so it covers genes their mass spectrometry (MS) did not detect (e.g. CD274 SPAT 10, ROR1 SPAT 9). Tick *also require detection in Bordeleau's AML mass spec* to count only proteins they actually detected on AML cells; the MS column of the table and the gene header show detection. Other studies (CSPA, Triana, de Boer) are not used.
- **Isoform:** 1 = the gene has an AML-only novel isoform (script 51).
- **Specificity** (weight 0 in script 61): strongly up in one contrast, not the others. Over the selected contrasts, x<sub>i</sub> = max(t<sub>i</sub>, 0) (untested = 0); **tau** = &Sigma; (1 &minus; x<sub>i</sub> / max x) / (n &minus; 1) (Yanai et al. 2005; chosen over Shannon entropy as the more robust specificity measure in Kryuchkova-Mostacci & Robinson-Rechavi 2017). The component is the percentile rank of max x &times; tau, so it needs strength as well as specificity. Needs >= 2 selected contrasts.
- **Breadth** (weight 0 in script 61): up in every selected contrast, even weakly: percentile rank of the minimum t (untested = 0).

- **Normal breadth** (weight 0 in script 61): 1 - percentile rank of the **median** % normal mature cells over the mature cell types. Absence uses the worst single type; normal breadth catches genes expressed at a lower level but across many mature populations (a gene in 80% of monocytes only has median 0%; a gene in 10% of every type has median 10%).

**Detection thresholds:** a cell counts as expressing a gene at >= k counts (UMIs); k = 1 is script 61. There are two: the **penetrance** threshold (AML cells; also the dot sizes of the RNA dot plot) and the **absence** threshold (normal mature cells; drives absence and normal breadth). Setting absence lower than penetrance (e.g. >= 1 vs >= 3) is the conservative choice: any trace of normal expression counts, while AML cells must express clearly. A higher k favours deeply sequenced cells and highly expressed genes, so groups and runs that differ in depth shift partly for technical reasons. Isoform panels stay at >= 1 count.

The four contrasts are not independent: FLT3 HSC and FLT3 GMP share donors, and both HSC contrasts share the normal HSC reference.

Percentile ranks are always computed over all genes, so a surface filter only removes genes from the ranking; it does not change the other genes' components.

**Clinical antigens** (black points): the antigens targeted by therapeutic antibodies that entered AML clinical trials, Bordeleau et al. 2024 (Cell Reports, PMID 38838225) Table S3; filled = active trial.

### The gene panels

- **Score profile:** where the gene sits for each component, the score and the raw values (red point, with its top % among all genes), next to two violins: all ranked genes (grey) and the ranked clinical antigens (orange, one black point each).
- **Across patients and cell types:** every cohort cell (whole marrow), one dot per donor x broad cell type with >= 10 cells; size = % cells with signal, colour = mean log-normalised RNA or mean joint DSB (CITE-seq, where the panel has an antibody; % = DSB > 0). As script 50.1 section 4.
- **UMAPs:** script 50's stem/progenitor UMAP and the BoneMarrowMap projected UMAP, on a fixed random subsample of ",
format(sum(!is.na(cells$UMAP1)), big.mark = ","), " stem/progenitor and ", format(sum(is.na(cells$UMAP1)), big.mark = ","), " other cells.
- **Isoforms:** long-read isoforms (script 46; UTR-only removed). Types: *canonical* = the gene's reference transcript; *other known* = other annotated (Ensembl) transcripts; *novel* = new isoforms from the long reads (Bambu); *AML-only novel* = novel isoforms in script 51's AML-only table. **Usage:** each isoform's share of the gene's counts per population, the top 6 isoforms by counts (+ the selected one, black outline) stacked in the same order in every bar, the rest pooled in grey; % of cells expressing the gene above each bar (script 51.1). **Structure:** exons of the same isoforms, in the same colours, from script 46's GTF; introns shrunk to equal width, 5' on the left; exons matching no exon of a known isoform have a black border. **Dot plot:** the selected isoform per donor x cell type (CPM over the isoform library, % cells with a count; as script 50.1).

Cohort: script 50 (HBDN498-TP53, AWEI486, MOLM13 and normal-CD34-01 excluded; 19 donors, 5 normal). Data written ", meta$made, " by ", meta$made_by, ".")))))
)

# ---- Server ----
server <- function(input, output, session) {
  updateSelectizeInput(session, "gene", choices = sort(genes$gene), selected = genes$gene[which.min(genes$rank)], server = TRUE)
  observeEvent(input$reset, {
    for (k in names(DEFAULT_W)) updateSliderInput(session, paste0("w_", k), value = DEFAULT_W[[k]])
    updateCheckboxGroupInput(session, "contrasts", selected = AML_GROUPS); updateCheckboxGroupInput(session, "groups", selected = AML_GROUPS)
    updateRadioButtons(session, "absence_measure", selected = "pct"); updateRadioButtons(session, "surface_mode", selected = "weight")
    updateSelectInput(session, "spat_cut", selected = "8"); updateCheckboxInput(session, "need_ms", value = FALSE)
    updateSelectInput(session, "k", selected = "k1"); updateSelectInput(session, "k_abs", selected = "k1")
  })

  # Weights, debounced so dragging a slider does not re-rank on every step.
  weights <- debounce(reactive(c(target = input$w_target, penetrance = input$w_penetrance, absence = input$w_absence,
                                 surface = input$w_surface, isoform = input$w_isoform,
                                 specificity = input$w_specificity, breadth = input$w_breadth, normal_breadth = input$w_normal_breadth)), 400)

  # Components and score under the current choices. Percentile ranks over
  # all genes. Target = best t of the selected contrasts (untested in all of
  # them -> 0). Penetrance / absence at the chosen threshold k (script 61 =
  # k1). Specificity and breadth as script 61 section 6, over the selected
  # contrasts: x = max(t, 0) with untested = 0; tau = sum(1 - x / max x) /
  # (n - 1), NA without an up contrast or with < 2 selected contrasts;
  # specificity = percentile of max x * tau; breadth = percentile of min t.
  scored <- reactive({
    w <- weights()
    validate(need(sum(w) > 0, "Set at least one weight above 0."),
             need(length(input$contrasts) > 0, "Select at least one contrast."),
             need(length(input$groups) > 0, "Select at least one group."))
    tcols <- paste0("t_", str_replace_all(input$contrasts, " ", "_"))
    Tm <- as.matrix(genes[tcols]); max_t <- suppressWarnings(apply(Tm, 1, max, na.rm = TRUE)); max_t[!is.finite(max_t)] <- NA
    T0 <- Tm; T0[is.na(T0)] <- 0
    X <- pmax(T0, 0); xmax <- apply(X, 1, max); n <- ncol(X)
    tau <- if (n >= 2) ifelse(xmax > 0, rowSums(1 - X / ifelse(xmax > 0, xmax, 1)) / (n - 1), NA_real_) else rep(NA_real_, nrow(X))
    spec_contrast <- ifelse(xmax > 0, input$contrasts[apply(X, 1, which.max)], NA_character_)
    pen <- apply(thr$pen[[input$k]][genes$gene, input$groups, drop = FALSE], 1, max)
    # Absence and normal breadth use their own threshold (k_abs): % of cells
    # of each normal mature type with >= k_abs counts. Absence = the worst
    # (max) type, or max CPM; normal breadth = the median over the types.
    MP <- thr$mature_pct[[input$k_abs]][genes$gene, , drop = FALSE]
    absv <- if (input$absence_measure == "pct") apply(MP, 1, max) else genes$mature_max_cpm
    med_mature <- apply(MP, 1, median)
    # Surface: gene-level SPAT (Bordeleau Table S4, script 61) strictly above
    # the chosen value (">= 8" is "> 7"; SPAT scores are whole numbers); no
    # SPAT = 0. Optionally also require detection by Bordeleau's AML mass
    # spec (the protein db's narrower rule).
    is_surf <- !is.na(genes$SPAT) & genes$SPAT > as.numeric(input$spat_cut)
    # NA detection (gene absent from the protein db) = not detected.
    if (isTRUE(input$need_ms)) is_surf <- is_surf & replace_na(genes$bordeleau_ms_detected, FALSE)
    d <- genes %>% mutate(c_surface = as.numeric(is_surf), surface_tier = factor(ifelse(is_surf, TIER_LEVELS[1], TIER_LEVELS[2]), levels = TIER_LEVELS),
                          sel_max_t = max_t, sel_penetrance = pen, sel_absence = absv,
                          sel_tau = tau, sel_spec_contrast = spec_contrast, sel_spec_strength = replace_na(xmax * tau, 0), sel_min_t = apply(T0, 1, min),
                          sel_absence_type = colnames(MP)[apply(MP, 1, which.max)], sel_mature_median = med_mature,
                          sel_n_mature_expr = rowSums(MP >= NB_PCT),
                          c_target = replace_na(percent_rank(max_t), 0), c_penetrance = percent_rank(pen), c_absence = 1 - percent_rank(absv),
                          c_specificity = if (n >= 2) percent_rank(sel_spec_strength) else 0, c_breadth = percent_rank(sel_min_t),
                          c_normal_breadth = 1 - percent_rank(med_mature))
    d$score <- as.vector(as.matrix(d[, paste0("c_", names(w))]) %*% w) / sum(w)
    if (input$surface_mode == "only") d <- filter(d, c_surface == 1)
    d %>% mutate(rank = min_rank(desc(score))) %>% arrange(rank) %>%
      mutate(hover = sprintf("<b>%s</b>%s<br>rank %s, score %.3f<br>target %.2f | penetrance %.2f | absence %.2f | surface %.1f | isoform %d<br>specificity %.2f (tau %s, %s) | breadth %.2f (min t %.1f)",
                             gene, ifelse(is.na(control_label), "", paste0(" (", control_label, ", ", control_status, " trial)")),
                             format(rank, big.mark = ","), score, c_target, c_penetrance, c_absence, c_surface, as.integer(c_isoform),
                             c_specificity, ifelse(is.na(sel_tau), "NA", sprintf("%.2f", sel_tau)), replace_na(sel_spec_contrast, "-"),
                             c_breadth, sel_min_t))
  })

  # Selected gene: from the search box, a click on the ranking or a table row.
  observeEvent(event_data("plotly_click", source = "hockey"), {
    g <- event_data("plotly_click", source = "hockey")$customdata
    if (length(g) && !is.na(g)) updateSelectizeInput(session, "gene", choices = sort(genes$gene), selected = g, server = TRUE)
  })
  observeEvent(input$top_rows_selected, {
    g <- scored()$gene[input$top_rows_selected]
    updateSelectizeInput(session, "gene", choices = sort(genes$gene), selected = g, server = TRUE)
  })
  gsel <- reactive({ req(input$gene); input$gene })

  # Ranking ("hockey") plot. WebGL points per surface tier, clinical antigens
  # on top, the selected gene last (red diamond) so it can be moved without
  # redrawing (see the proxy below, which keeps the zoom).
  sel_trace <- function(d, g) {
    s <- d %>% filter(gene == g)
    list(x = s$rank, y = s$score, type = "scatter", mode = "markers+text", text = s$gene, textposition = "top right",
         marker = list(color = "red", size = 13, symbol = "diamond", line = list(color = "black", width = 1)),
         name = "selected", hoverinfo = "skip", showlegend = FALSE)
  }
  output$hockey <- renderPlotly({
    d <- scored()
    p <- plot_ly(source = "hockey")
    for (t in TIER_LEVELS) {
      dt <- d %>% filter(surface_tier == t)
      if (nrow(dt)) p <- p %>% add_trace(data = dt, x = ~rank, y = ~score, type = "scattergl", mode = "markers", name = t,
                                         marker = list(color = TIER_COLS[[t]], size = 5), customdata = ~gene, text = ~hover, hoverinfo = "text")
    }
    ct <- d %>% filter(!is.na(control_status))
    if (nrow(ct)) {
      p <- p %>% add_trace(data = ct, x = ~rank, y = ~score, type = "scatter", mode = "markers", name = "clinical antigen",
                           marker = list(color = ifelse(ct$control_status == "Active", "black", "white"), size = 9, line = list(color = "black", width = 1.5)),
                           customdata = ~gene, text = ~hover, hoverinfo = "text")
      if (isTRUE(input$label_controls))
        p <- p %>% add_annotations(x = ct$rank, y = ct$score, text = ct$gene, showarrow = TRUE, arrowsize = 0.4, arrowwidth = 0.8,
                                   ax = 25, ay = -18, font = list(size = 10))
    }
    xr <- if (input$xrange == "all") NULL else c(0, as.numeric(input$xrange))
    yr <- if (is.null(xr)) NULL else { s <- d$score[d$rank <= xr[2]]; c(min(s) - 0.01, max(s) + 0.02) }
    # The gene box is filled from the server after start-up, so on the first
    # render it can be empty: fall back to the top gene instead of req(),
    # which (isolated) would stop this plot from ever drawing.
    g0 <- isolate(input$gene); if (is.null(g0) || !nzchar(g0)) g0 <- d$gene[1]
    p <- do.call(add_trace, c(list(p), sel_trace(d, g0)))
    p %>% layout(xaxis = list(title = "rank", range = xr), yaxis = list(title = "score", range = yr),
                 legend = list(orientation = "h", y = -0.15)) %>%
      config(displaylogo = FALSE) %>% event_register("plotly_click")
  })
  # Move the red marker when the gene changes: delete the last trace (always
  # the selected one) and add it back at the new gene.
  observeEvent(gsel(), {
    d <- scored()
    plotlyProxy("hockey", session) %>% plotlyProxyInvoke("deleteTraces", list(-1)) %>%
      plotlyProxyInvoke("addTraces", list(sel_trace(d, gsel())))
  }, ignoreInit = TRUE)

  output$top <- renderDT({
    d <- scored() %>% filter(rank <= 300) %>%
      transmute(rank, gene, score = round(score, 3), control = control_status, target = round(c_target, 2), pen = round(c_penetrance, 2),
                absence = round(c_absence, 2), surface = c_surface, SPAT, MS = ifelse(bordeleau_ms_detected, "yes", "no"),
                iso = as.integer(c_isoform),
                spec = round(c_specificity, 2), tau = round(sel_tau, 2), specific_to = sel_spec_contrast, breadth = round(c_breadth, 2))
    datatable(d, rownames = FALSE, selection = "single", extensions = "Buttons",
              options = list(pageLength = 12, dom = "Bfrtip", buttons = "csv", scrollX = TRUE))
  })

  # Header with the selected gene's rank and key facts.
  output$gene_title <- renderUI({
    d <- scored(); g <- gsel(); r <- d %>% filter(gene == g)
    rk <- if (nrow(r)) sprintf("rank %s of %s, score %.3f", format(r$rank, big.mark = ","), format(nrow(d), big.mark = ","), r$score)
          else "not in the current ranking (surface filter)"
    gg <- genes %>% filter(gene == g)
    # Pattern note: specific when tau >= 0.8 with a real effect (t >= 3);
    # broad when up (t > 0) in every selected contrast.
    pat <- if (nrow(r) && !is.na(r$sel_tau) && r$sel_tau >= 0.8 && r$sel_max_t >= 3) sprintf("specific to %s (tau %.2f)", r$sel_spec_contrast, r$sel_tau)
           else if (nrow(r) && r$sel_min_t > 0) sprintf("up in all selected contrasts (min t %.1f)", r$sel_min_t)
    # Normal expression note at the absence threshold: worst mature type and
    # how many of the mature types reach NB_PCT %.
    nrm <- if (nrow(r)) sprintf("normal: worst %s %.0f%%, median %.1f%%, >= %d%% in %d of %d mature types", r$sel_absence_type,
                                max(thr$mature_pct[[input$k_abs]][g, ]), r$sel_mature_median, NB_PCT, r$sel_n_mature_expr, ncol(thr$mature_pct$k1))
    extra <- c(if (!is.na(gg$control_label)) sprintf("clinical antigen (%s trial)", gg$control_status), pat, nrm,
               ifelse(is.na(gg$SPAT), "no SPAT >= 8 (Bordeleau)", sprintf("SPAT %s", gg$SPAT)),
               ifelse(gg$bordeleau_ms_detected, sprintf("detected in %.0f%% of Bordeleau AML specimens (MS)", gg$bordeleau_pct_AML),
                      "not detected in Bordeleau MS"), if (!is.null(ab_of[[g]])) paste("CITE:", paste(ab_of[[g]], collapse = ", ")))
    tags$span(tags$b(g), " - ", rk, tags$small(class = "text-muted", paste0("  |  ", paste(extra, collapse = "  |  "))))
  })

  # Score profile: each component, the score and the raw values as violins,
  # two per panel: all ranked genes and the Bordeleau clinical antigens
  # (positive controls, with their points), so the selected gene (red) can
  # be read against both. Its "top %" is against all genes.
  output$violins <- renderPlot({
    d <- scored(); g <- gsel()
    vars <- c(`target (0-1)` = "c_target", `penetrance (0-1)` = "c_penetrance", `absence (0-1)` = "c_absence",
              `normal breadth (0-1)` = "c_normal_breadth", `specificity (0-1)` = "c_specificity", `breadth (0-1)` = "c_breadth", score = "score",
              `best t (selected contrasts)` = "sel_max_t", `penetrance (% cells)` = "sel_penetrance",
              `max % normal mature cells or max CPM (log10 +0.1)` = "sel_absence",
              `median % normal mature cells (log10 +0.1)` = "sel_mature_median", tau = "sel_tau", `min t` = "sel_min_t")
    set_lab <- c(all = "all genes", ctrl = "clinical antigens")
    long <- map_dfr(names(vars), ~ tibble(metric = .x, value = d[[vars[[.x]]]], gene = d$gene, ctrl = !is.na(d$control_status))) %>%
      mutate(value = ifelse(str_detect(metric, "log10"), log10(pmax(value, 0) + 0.1), value), metric = factor(metric, levels = names(vars)))
    both <- bind_rows(long %>% mutate(set = set_lab[["all"]]), long %>% filter(ctrl) %>% mutate(set = set_lab[["ctrl"]])) %>%
      mutate(set = factor(set, levels = set_lab))
    # For the two normal-mature panels lower is better, so their top % is flipped.
    pt <- long %>% group_by(metric) %>% mutate(top = 100 * (1 - percent_rank(value))) %>% ungroup() %>% filter(gene == g) %>%
      mutate(top = ifelse(str_detect(metric, "normal mature"), 100 - top, top), lab = sprintf("top %.1f%%", top), set = factor(set_lab[["all"]], levels = set_lab))
    validate(need(nrow(pt) > 0, "Gene not in the current ranking (surface filter)."))
    ggplot(both %>% filter(!is.na(value)), aes(set, value, fill = set)) + geom_violin(colour = "grey50", scale = "width", width = 0.85) +
      geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") +
      geom_jitter(data = both %>% filter(set == set_lab[["ctrl"]], !is.na(value)), width = 0.12, height = 0, size = 0.9, colour = "black") +
      geom_point(data = pt, colour = "red", size = 3.5) + geom_text(data = pt, aes(label = lab), colour = "red", hjust = -0.2, size = 3.6) +
      facet_wrap(~ metric, scales = "free_y", nrow = 2) +
      scale_fill_manual(values = setNames(c("grey85", "#FDD0A2"), set_lab), name = NULL) +
      labs(x = NULL, y = NULL, subtitle = sprintf("%s (red) against all %s ranked genes (grey) and the %d ranked clinical antigens (orange, black points); for the normal-mature panels lower is better",
                                                  g, format(nrow(d), big.mark = ","), sum(!is.na(d$control_status)))) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_text(size = 8.5), legend.position = "top")
  })

  # Dot plots: RNA for every gene; CITE-seq when the panel has an antibody.
  output$dot_rna <- renderPlot({
    # Dot size = % cells with >= k counts (the sidebar threshold); colour =
    # mean log-normalised expression (independent of k).
    g <- gsel(); validate(need(g %in% rownames(rna_dot$mean), "No RNA summary for this gene."))
    kk <- sub("^k", "", input$k)
    dot_plot(rna_dot$units, rna_dot$pct10[[input$k]][g, ] / 10, rna_dot$mean[g, ],
             sprintf("%s - RNA (dot size: %% cells with >= %s count%s, the penetrance threshold)", g, kk, ifelse(kk == "1", "", "s")), "mean\nlog-norm", "rna")
  })
  output$cite_dot_ui <- renderUI({
    abs <- ab_of[[gsel()]]
    if (is.null(abs)) return(tags$p(class = "text-muted", "No antibody against this gene on the CITE-seq panel."))
    tagList(if (length(abs) > 1) selectInput("adt", "Antibody", abs), plotOutput("dot_cite", height = "560px"))
  })
  adt_sel <- reactive({ abs <- ab_of[[gsel()]]; req(abs); if (!is.null(input$adt) && input$adt %in% abs) input$adt else abs[1] })
  output$dot_cite <- renderPlot({
    a <- adt_sel()
    dot_plot(cite$dot$units, cite$dot$pct[a, ], cite$dot$mean[a, ], sprintf("%s - CITE-seq (%s, joint DSB; %% = DSB > 0)", gsel(), a), "mean DSB", "cite")
  })

  # UMAPs: reference panels plus the selected gene (RNA log-normalised from
  # the per-cell counts, or joint DSB).
  output$umaps <- renderPlot({
    g <- gsel()
    if (input$umap_mod == "rna") {
      x <- gene_counts(g); validate(need(!is.null(x), "No per-cell data for this gene."))
      v <- log1p(x / cells$lib * 1e4); kind <- "rna"; lab <- "RNA, log-normalised"
    } else {
      abs <- ab_of[[g]]; validate(need(!is.null(abs), "No antibody against this gene on the CITE-seq panel."))
      a <- adt_sel(); v <- as.numeric(cite$cells[a, cells$cell]); kind <- "cite"; lab <- sprintf("CITE %s, joint DSB", a)
    }
    (ref_sp | umap_value(cells, "UMAP1", "UMAP2", v, sprintf("%s - %s", g, lab), kind)) /
      (ref_proj | umap_value(cells, "pUMAP1", "pUMAP2", v, sprintf("%s - %s (projected)", g, lab), kind))
  })

  # Isoforms of the selected gene. Types: "canonical" = the gene's reference
  # transcript; "other known" = other annotated (Ensembl) transcripts;
  # "novel" = new isoforms from the long reads (Bambu), "AML-only novel" =
  # those in script 51's AML-only table.
  iso_g <- reactive({
    a <- iso$ann %>% filter(gene == gsel())
    if (!nrow(a)) return(a)
    a %>% mutate(total = rowSums(iso$pop_S[merged_id, , drop = FALSE]),
                 type = factor(case_when(iso_type == "canonical" ~ "canonical", iso_type == "annotated" ~ "other known",
                                         aml_only ~ "AML-only novel", TRUE ~ "novel"), levels = ISO_TYPES)) %>%
      arrange(desc(aml_only), desc(total))
  })
  output$iso_select_ui <- renderUI({
    a <- iso_g(); if (!nrow(a)) return(NULL)
    choices <- setNames(a$merged_id, sprintf("%s (%s, %s counts)", a$merged_id, a$type, format(round(a$total), big.mark = ",")))
    selectInput("iso_id", "Selected isoform (outlined in the plots; shown in the dot plot)", choices = choices, width = "520px")
  })
  iso_sel <- reactive({ a <- iso_g(); if (!is.null(input$iso_id) && input$iso_id %in% a$merged_id) input$iso_id else a$merged_id[1] })

  # Isoforms drawn individually: the N_ISO with most counts plus the selected
  # one, in a fixed order (type, then counts) so every bar stacks them the
  # same way; each gets its own colour from its type's colour family.
  iso_shown <- reactive({
    a <- iso_g(); req(nrow(a) > 0)
    sh <- a %>% filter(rank(-total, ties.method = "first") <= N_ISO | merged_id == iso_sel()) %>% arrange(type, desc(total))
    cols <- unlist(map(ISO_TYPES, function(t) { ids <- sh$merged_id[sh$type == t]
      if (length(ids)) setNames(colorRampPalette(ISO_FAMILY[[t]])(max(length(ids), 2))[seq_along(ids)], ids) }))
    sh %>% mutate(label = sprintf("%s (%s)", merged_id, type), col = unname(cols[merged_id]))
  })

  # Usage (script 51.1): each isoform's share of the gene's counts per
  # population; the isoforms not drawn individually pooled in grey on top;
  # % cells expressing the gene above each bar.
  output$iso_usage <- renderPlot({
    a <- iso_g(); validate(need(nrow(a) > 0, "No long-read isoforms for this gene."))
    sh <- iso_shown()
    S <- iso$pop_S[a$merged_id, , drop = FALSE]; tot <- colSums(S)
    share <- sweep(S, 2, pmax(tot, 1e-9), "/")
    other_lab <- sprintf("other isoforms (%d)", nrow(a) - nrow(sh))
    lv <- c(sh$label, other_lab)
    us <- as_tibble(share, rownames = "merged_id") %>% pivot_longer(-merged_id, names_to = "population", values_to = "share") %>%
      mutate(label = ifelse(merged_id %in% sh$merged_id, sh$label[match(merged_id, sh$merged_id)], other_lab)) %>%
      group_by(population, label) %>% summarise(share = sum(share), .groups = "drop") %>%
      mutate(population = factor(population, levels = meta$pops), label = factor(label, levels = lv),
             selected = label == sh$label[sh$merged_id == iso_sel()])
    gp <- tibble(population = factor(meta$pops, levels = meta$pops),
                 pct = 100 * iso$gene_pop_P[gsel(), meta$pops] / iso$pop_n[meta$pops])
    # position_stack(reverse = TRUE) puts the first level (canonical) at the
    # bottom; only the selected isoform gets an outline (no white lines).
    ggplot(us, aes(population, share, fill = label)) +
      geom_col(aes(colour = selected, linewidth = selected), position = position_stack(reverse = TRUE)) +
      geom_text(data = gp, aes(population, 1.05, label = sprintf("%.0f%%", pct)), inherit.aes = FALSE, size = 3.5) +
      scale_fill_manual(values = c(setNames(sh$col, sh$label), setNames("grey85", other_lab)), name = NULL) +
      scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = NA), guide = "none") +
      scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0), guide = "none") +
      scale_y_continuous(labels = percent, limits = c(0, 1.1)) +
      labs(x = NULL, y = "share of the gene's counts", title = sprintf("%s - isoform usage", gsel()),
           subtitle = sprintf("top %d isoforms by counts (+ the selected one, black outline); number above each bar = %% of cells expressing the gene (any isoform)", N_ISO)) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right", legend.text = element_text(size = 9))
  })

  # Isoform schematics: exon structure of the isoforms in the usage plot, in
  # the same colours. Introns are shrunk to a fixed width so small exons stay
  # visible (genomic distances inside exons are kept, intron lengths are not).
  # Exons that match no exon of the gene's known (canonical / other known)
  # isoforms exactly are drawn with a black border: new exons or exons with a
  # new boundary. The gene is drawn 5' -> 3'.
  output$iso_struct_ui <- renderUI({
    a <- iso_g(); if (!nrow(a)) return(NULL)
    plotOutput("iso_struct", height = sprintf("%dpx", 90 + 32 * nrow(iso_shown())))
  })
  output$iso_struct <- renderPlot({
    sh <- iso_shown(); a <- iso_g()
    exa <- iso$exons %>% filter(merged_id %in% a$merged_id)
    ex <- exa %>% filter(merged_id %in% sh$merged_id)
    validate(need(nrow(ex) > 0, "No exon structure for these isoforms."))
    known <- exa %>% filter(merged_id %in% a$merged_id[a$type %in% c("canonical", "other known")]) %>% distinct(start, end)
    ex <- ex %>% left_join(known %>% mutate(is_known = TRUE), by = c("start", "end")) %>% mutate(new_exon = is.na(is_known))
    # Merged exonic blocks across the drawn isoforms, then a coordinate map
    # that keeps exon lengths and gives every gap the same width.
    # A new block starts where an exon begins after every earlier exon has
    # ended; coordinates as double so lag()'s -Inf default fits.
    b <- ex %>% mutate(start = as.numeric(start), end = as.numeric(end)) %>% arrange(start) %>%
      mutate(grp = cumsum(start > cummax(lag(end, default = -Inf)))) %>%
      group_by(grp) %>% summarise(bs = min(start), be = max(end), .groups = "drop")
    gap <- max(30, 0.03 * sum(b$be - b$bs + 1))
    b <- b %>% mutate(off = cumsum(lag(be - bs + 1, default = 0)) + (row_number() - 1) * gap)
    mapx <- function(x) { i <- findInterval(x, b$bs); i[i < 1] <- 1; b$off[i] + pmin(x - b$bs[i], b$be[i] - b$bs[i]) }
    ex <- ex %>% mutate(x0 = mapx(start), x1 = mapx(end) + 1, label = factor(sh$label[match(merged_id, sh$merged_id)], levels = rev(sh$label)))
    span <- ex %>% group_by(label) %>% summarise(x0 = min(x0), x1 = max(x1), .groups = "drop")
    strand <- ex$strand[1]
    p <- ggplot() + geom_segment(data = span, aes(x = x0, xend = x1, y = label, yend = label), colour = "grey50", linewidth = 0.5) +
      geom_rect(data = ex, aes(xmin = x0, xmax = x1, ymin = as.numeric(label) - 0.32, ymax = as.numeric(label) + 0.32, fill = merged_id,
                               colour = new_exon), linewidth = 0.6) +
      scale_fill_manual(values = setNames(sh$col, sh$merged_id), guide = "none") +
      scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = NA), labels = c(`TRUE` = "exon not in any known isoform"), breaks = "TRUE", name = NULL) +
      labs(x = NULL, y = NULL, title = sprintf("%s - isoform structure (%s, %s strand; introns shrunk to equal width; 5' left)", gsel(), ex$chr[1], strand)) +
      theme_minimal(base_size = 11) + theme(axis.text.x = element_blank(), panel.grid = element_blank(), legend.position = "top")
    # Minus-strand genes are flipped so the gene reads 5' -> 3' left to right.
    if (strand == "-") p + scale_x_reverse() else p
  })
  output$iso_dot <- renderPlot({
    a <- iso_g(); req(nrow(a) > 0, input$iso_id, input$iso_id %in% a$merged_id)
    i <- iso_sel()
    cpm <- as.numeric(iso$unit_S[i, ]) / iso$unit_lib * 1e6; pct <- as.numeric(iso$unit_P[i, ]) / iso$unit_n * 100
    info <- a %>% filter(merged_id == i)
    dot_plot(iso$units, pct, cpm, sprintf("%s - isoform %s (%s)", gsel(), i, info$type), "CPM", "iso")
  })
  output$iso_table <- renderDT({
    a <- iso_g(); req(nrow(a) > 0)
    P <- iso$pop_P[a$merged_id, meta$pops, drop = FALSE]
    pct <- round(sweep(P, 2, iso$pop_n[meta$pops], "/") * 100, 2); colnames(pct) <- paste0("% ", colnames(pct))
    datatable(bind_cols(a %>% select(merged_id, type, category, n_exons, total_counts = total), as_tibble(pct)),
              rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE, dom = "tip"))
  })

  # All columns of the gene's row with a one-line meaning each, in
  # FIELD_DESC order; any column without a description is listed last with
  # "-", so new columns never break the tab.
  output$gene_values <- renderTable({
    r <- scored() %>% filter(gene == gsel())
    r0 <- genes %>% filter(gene == gsel())
    v <- if (nrow(r)) r else r0
    v <- v %>% select(-any_of("hover"))
    vals <- tibble(field = names(v), value = map_chr(v, ~ { x <- .x[[1]]; if (is.numeric(x)) format(signif(x, 4)) else as.character(x) }))
    vals %>% left_join(FIELD_DESC, by = "field") %>%
      mutate(ord = match(field, FIELD_DESC$field), meaning = replace_na(meaning, "-")) %>%
      arrange(is.na(ord), ord) %>% select(field, value, meaning)
  })
}

shinyApp(ui, server)
