# 50.5.DE_export_RNA_CITE_SPAT.R
#
# Export of script 50's four AML-vs-normal comparisons as one CSV for an
# external team, one row per gene (RNA) or antibody (CITE) and comparison:
#   - RNA: script 50's pseudobulk DE (limma-voom, donor pseudobulks), read from
#     script 50's current tables - nothing is refitted here;
#   - CITE: protein DE on joint DSB (one DSB call over all six runs, without
#     quantile clipping; script 55), tested on donor medians per population
#     with limma ~ group (no run term), significance on the unadjusted p value
#     (user's choice, 2026-10-19; see Settings);
#   - every row annotated with the Bordeleau 2024 surfaceome SPAT score from
#     the project protein db (as in scripts 51.x).
# Comparisons and populations are exactly script 50's: TP53 HSC and FLT3 HSC
# vs normal HSC; FLT3 GMP and KRAS GMP vs normal GMP (normal-donor cells
# annotated Early/Late GMP, not already in normal HSC).
#
# Run from amgen/scripts/differential_expression:  Rscript 50.5.DE_export_RNA_CITE_SPAT.R

# Packages: limma for the protein test, org.Hs.eg.db to turn the antibody
# panel's Ensembl IDs into gene symbols for the SPAT lookup.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr)
  library(data.table); library(Matrix); library(limma)
})

# Inputs and output. The group table is script 50's per-cell export (also read
# by scripts 51.x); the joint DSB matrix is script 55's unclipped run.
RES    <- "../../results"
TAB    <- file.path(RES, "report_261009", "tables")
GROUPS <- file.path(RES, "report_261009", "cache", "named_group_cells.rds")
JOINT  <- file.path(RES, "joint_dsb_noclip", "joint_dsb_noclip_matrix.rds")
PDB    <- "../../proteome/protein_db/proteome_gene_summary.csv"
FREF   <- "../../annotation/feature_ref.csv"
OUT    <- file.path(TAB, "script50_DE_RNA_CITE_SPAT.csv")
for (f in c(GROUPS, JOINT, PDB, FREF)) if (!file.exists(f)) stop("Missing input: ", f)

# Settings. PB_MIN_CELLS, FDR_CUT and LFC_CUT are script 50's params
# (pb_min_cells, fdr_cutoff, logfc_cutoff) and apply to the RNA rows;
# SPAT_MIN is the surface cut-off of scripts 51.x.
# CITE rows (user's choice, 2026-10-19): significant = unadjusted p <
# CITE_P_CUT, no multiple-testing correction and no effect-size cut-off (DSB
# differences are not on a log2 scale). With run in the model or FDR, no
# protein was significant: each donor sits in one run, so a run term left
# 1-3 informative donors per side, and 175 proteins with 2-4 residual df did
# not survive BH. The BH FDR is still written as an information-only column.
PB_MIN_CELLS <- 10; FDR_CUT <- 0.05; LFC_CUT <- 1; SPAT_MIN <- 8; CITE_P_CUT <- 0.05
ref_of <- c(`TP53 HSC` = "normal HSC", `FLT3 HSC` = "normal HSC", `FLT3 GMP` = "normal GMP", `KRAS GMP` = "normal GMP")
lab_of <- setNames(sprintf("%s vs %s", names(ref_of), ref_of), names(ref_of))

# SPAT annotation, one row per gene symbol.
surf <- fread(PDB) %>%
  transmute(gene, SPAT = Bordeleau_SPAT_score, Bordeleau_surface_pct_AML, Bordeleau_AML_surface_class) %>%
  distinct(gene, .keep_all = TRUE)

# ---------------------------------------------------------------- RNA ----
# Script 50's current DE tables (one per comparison, file names built the
# same way script 50 writes them). Stops if any is missing rather than
# falling back to the older vs-normal-HSC GMP tables still in the folder.
rna_files <- sprintf("%s/pseudobulk_DE_%s_vs_%s.csv", TAB, gsub("[^A-Za-z0-9]+", "_", names(ref_of)), gsub("[^A-Za-z0-9]+", "_", ref_of))
if (!all(file.exists(rna_files))) stop("Missing script 50 table(s): ", paste(rna_files[!file.exists(rna_files)], collapse = ", "))
rna <- map2_dfr(rna_files, names(ref_of), ~ fread(.x) %>% mutate(AML_group = .y)) %>%
  transmute(data_type = "RNA", comparison = lab_of[AML_group], AML_group, normal_reference = ref_of[AML_group],
            feature = gene, gene, effect = logFC, effect_type = "log2FC (AML / normal)",
            average = AveExpr, average_type = "mean log2 CPM", t, p_value = P.Value, FDR,
            significant = FDR < FDR_CUT & abs(logFC) >= LFC_CUT,
            significance_rule = sprintf("FDR < %g and |log2FC| >= %g", FDR_CUT, LFC_CUT),
            model = "limma-voom ~ group (script 50)")

# --------------------------------------------------------------- CITE ----
# Populations per cell, as script 50 defines them: the genotype-matched
# groups (pb_group) plus normal GMP. In script 50, a normal-donor cell with a
# pb_group is always normal HSC, so "pb_group is NA" is the same as script
# 50's "not already in normal HSC".
g50 <- readRDS(GROUPS)$cells %>% mutate(across(c(cell, donor, run, category, celltype, pb_group), as.character))
pop <- bind_rows(
  g50 %>% filter(!is.na(pb_group)) %>% transmute(cell, donor, run, population = pb_group),
  g50 %>% filter(category == "Normal", celltype %in% c("Early GMP", "Late GMP"), is.na(pb_group)) %>%
    transmute(cell, donor, run, population = "normal GMP"))
stopifnot(!anyDuplicated(pop$cell), setequal(unique(pop$population), c(names(ref_of), unique(ref_of))))

# Joint DSB (script 55). Isotype controls are excluded from the test. Every
# population must keep >= 95% of its cells in the matrix, otherwise the
# matrix was built on different cells and the export stops.
J <- readRDS(JOINT)
if (isTRUE(J$clipping)) stop("Joint DSB matrix was made with quantile clipping; expected script 55's unclipped run")
cover <- pop %>% group_by(population) %>% summarise(frac = mean(cell %in% colnames(J$dsb_joint)), .groups = "drop")
if (any(cover$frac < 0.95)) stop("Joint DSB misses cells: ", paste(sprintf("%s %.0f%%", cover$population, 100 * cover$frac)[cover$frac < 0.95], collapse = ", "))
pop <- pop %>% filter(cell %in% colnames(J$dsb_joint)) %>% mutate(key = paste(population, donor, sep = "||"))
proteins <- setdiff(rownames(J$dsb_joint), J$isotypes)
M <- as.matrix(J$dsb_joint[proteins, pop$cell, drop = FALSE]); rm(J); invisible(gc(verbose = FALSE))

# One median joint-DSB value per protein, donor and population (report 53's
# unit: donor medians rather than single cells), from >= PB_MIN_CELLS cells.
units_all <- pop %>% count(key, population, donor, run, name = "n_cells")
units <- units_all %>% filter(n_cells >= PB_MIN_CELLS)
med <- vapply(split(pop$cell, pop$key)[units$key], function(k) matrixStats::rowMedians(M[, k, drop = FALSE]), numeric(nrow(M)))
rownames(med) <- proteins

# limma per comparison on the donor medians, ~ group (AML vs its normal
# reference), no run term - the same model as script 50's RNA, so every
# donor of both sides contributes. A side needs >= 2 donors.
fit_cite <- function(g) {
  u <- units %>% filter(population %in% c(g, ref_of[[g]])) %>%
    mutate(grp = factor(ifelse(population == g, "AML", "normal"), levels = c("normal", "AML")))
  n_aml <- sum(u$grp == "AML"); n_norm <- sum(u$grp == "normal")
  if (n_aml < 2 || n_norm < 2) { message("CITE ", lab_of[[g]], ": skipped (< 2 donors on a side)"); return(NULL) }
  design <- model.matrix(~ grp, u)
  fit <- eBayes(lmFit(med[, u$key, drop = FALSE], design), robust = TRUE)
  message(sprintf("CITE %s: %d AML / %d normal donors (residual df %d)", lab_of[[g]], n_aml, n_norm, nrow(u) - ncol(design)))
  topTable(fit, coef = "grpAML", number = Inf, sort.by = "none") %>% rownames_to_column("feature") %>%
    mutate(AML_group = g, residual_df = nrow(u) - ncol(design), AML_donors = n_aml, normal_donors = n_norm)
}
cite_fit <- map_dfr(names(ref_of), fit_cite)

# Antibody -> gene symbol for the SPAT lookup: the panel's human Ensembl ID
# (cross-reactive human/mouse antibodies list both; only ENSG is used) mapped
# with org.Hs.eg.db. Tags with no gene (TCR, Ig light chain, biotin) get NA.
# Tag names are matched exactly, then with "_" and "-" treated as the same
# (report 53: the joint matrix and the panel differ in that character).
fref <- fread(FREF) %>% rename(id = 1) %>% transmute(id, ensg = str_extract(ensembl_id, "ENSG[0-9]+"))
fref$gene <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = coalesce(fref$ensg, "none"),
                                                    column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
norm_tag <- function(x) gsub("_", "-", x)
tag_gene <- tibble(feature = proteins) %>% mutate(gene = unname(fref$gene[match(norm_tag(feature), norm_tag(fref$id))]))
message("Antibodies without a gene symbol: ", paste(tag_gene$feature[is.na(tag_gene$gene)], collapse = ", "))

cite <- cite_fit %>% left_join(tag_gene, by = "feature") %>%
  transmute(data_type = "CITE (joint DSB)", comparison = lab_of[AML_group], AML_group, normal_reference = ref_of[AML_group],
            feature, gene, effect = logFC, effect_type = "difference in median joint DSB (AML - normal)",
            average = AveExpr, average_type = "mean of donor median joint DSB", t, p_value = P.Value, FDR = adj.P.Val,
            significant = p_value < CITE_P_CUT, significance_rule = sprintf("unadjusted p < %g (no FDR correction)", CITE_P_CUT),
            model = "limma ~ group (donor medians, no run term)", residual_df, AML_donors, normal_donors)

# ------------------------------------------------------------- export ----
# Donor counts for the RNA rows (from script 50's donor/cell table), so both
# data types carry the same columns; then SPAT, direction and ordering.
dc <- fread(file.path(TAB, "pseudobulk_donors_cells_per_comparison.csv")) %>% filter(used) %>%
  group_by(comparison) %>% summarise(AML_donors = sum(side == "AML group"), normal_donors = sum(side == "normal reference"), .groups = "drop")
rna <- rna %>% left_join(dc, by = "comparison") %>% mutate(residual_df = NA_integer_)

out <- bind_rows(rna, cite) %>% left_join(surf, by = "gene") %>%
  mutate(direction = case_when(!significant ~ "ns", effect > 0 ~ "up in AML", TRUE ~ "down in AML"),
         surface_SPAT_gt8 = !is.na(SPAT) & SPAT > SPAT_MIN,
         comparison = factor(comparison, levels = lab_of)) %>%
  relocate(direction, .after = significant) %>%
  arrange(comparison, data_type, FDR)
fwrite(out, OUT)
fwrite(out %>% filter(significant), sub("\\.csv$", "_significant_only.csv", OUT))

# Donors behind each comparison, for matching to external cohorts (requested
# by the WEHI proteomics team, 2026-10-21): one row per comparison, side and
# donor, with both identifiers from the oncoprint table (Donor_ID as used in
# this project, Sample_Sheet_ID as on the sample sheet), run, genotype group,
# disease state, every mutation call, and the cells behind the RNA
# pseudobulk and the CITE donor median with whether each passed the
# PB_MIN_CELLS floor. Genotype group follows script 40's priority (TP53 >
# FLT3 > KRAS/NRAS) on the oncoprint calls, not the donor name: AWEI283-FLT3
# has no FLT3 call and is KRAS/NRAS.
ONCO <- tail(sort(list.files(file.path(RES, "oncoprint"), "^AML_cohort_oncoprint_table_.*\\.xlsx$", full.names = TRUE)), 1)
if (length(ONCO) == 0) stop("No oncoprint table in ", file.path(RES, "oncoprint"))
mut_cols <- c("TP53", "FLT3", "KRAS_NRAS", "NPM1", "DNMT3A", "Spliceosome", "KMT2A_translocation", "Complex_karyotype")
onco <- as.data.frame(readxl::read_excel(ONCO)) %>%
  transmute(donor = Donor_ID, Sample_Sheet_ID, Disease_state, BM_Blast_pct, FAB, ELN,
            across(all_of(mut_cols), ~ ifelse(!is.na(.x) & .x %in% c("Mutant", "Yes"), "mutant", "")), Other_mutations)
# Sample-sheet ID correction supplied by the user (2026-10-21), applied here
# rather than in the oncoprint table: normal-01 is HBDN590 (blank in the
# table). normal-02 keeps "normal-02" as its ID, as in the table.
id_fix <- c(`normal-01` = "HBDN590")
onco <- onco %>% mutate(Sample_Sheet_ID = ifelse(donor %in% names(id_fix), id_fix[donor], Sample_Sheet_ID))
onco$mutations <- apply(onco[, mut_cols], 1, function(v) paste(mut_cols[v == "mutant"], collapse = ", "))
onco <- onco %>% mutate(mutations = trimws(paste(mutations, ifelse(is.na(Other_mutations), "", Other_mutations), sep = ", "), whitespace = "[, ]"))
rna_d <- fread(file.path(TAB, "pseudobulk_donors_cells_per_comparison.csv")) %>%
  transmute(comparison, side, population = pb_level, donor, RNA_cells = n_cells, RNA_used = used)
cite_d <- imap_dfr(ref_of, function(ref, g) units_all %>% filter(population %in% c(g, ref)) %>%
  transmute(comparison = lab_of[[g]], side = ifelse(population == g, "AML group", "normal reference"), population, donor,
            CITE_cells = n_cells, CITE_used = n_cells >= PB_MIN_CELLS))
donors <- full_join(rna_d, cite_d, by = c("comparison", "side", "population", "donor")) %>%
  left_join(g50 %>% distinct(donor, run, genotype_group), by = "donor") %>%
  left_join(onco, by = "donor") %>%
  mutate(across(c(RNA_cells, CITE_cells), ~ coalesce(as.integer(.x), 0L)), across(c(RNA_used, CITE_used), ~ coalesce(.x, FALSE)),
         comparison = factor(comparison, levels = lab_of)) %>%
  arrange(comparison, side, desc(RNA_cells)) %>%
  select(comparison, side, population, Donor_ID = donor, Sample_Sheet_ID, run, genotype_group, Disease_state, BM_Blast_pct, FAB, ELN,
         mutations, all_of(mut_cols), Other_mutations, RNA_cells, RNA_used, CITE_cells, CITE_used)
stopifnot(!anyNA(donors$genotype_group))
fwrite(donors, file.path(TAB, "script50_donors_per_comparison.csv"))

# Console summary per comparison and data type.
print(as.data.frame(out %>% group_by(comparison, data_type) %>%
  summarise(tested = n(), n_sig = sum(significant), up = sum(direction == "up in AML"), down = sum(direction == "down in AML"),
            sig_surface = sum(significant & surface_SPAT_gt8), .groups = "drop")))
message("Written: ", OUT)
