#!/usr/bin/env Rscript
# ------------------------------------------------------------------
# 68. LSC-subtype gene signatures from Waclawiczek et al. 2026
#
# Paper: Waclawiczek A, Leppä AM, Renders S, ... Trumpp A. Leukemic stem cell
#   subtypes determine venetoclax resistance and therapeutic vulnerabilities
#   in AML. Cell Stem Cell 33(6):982-999 (2026). doi:10.1016/j.stem.2026.04.012
#
# WHAT THE AUTHORS PUBLISHED (checked 2026-12-03)
#   - No subtype gene signatures. LSC subtypes were assigned by projecting
#     bulk RNA-seq of FACS-sorted GPR56+ LSCs onto a healthy BM CITE-seq
#     reference (Stuart et al.); MoDe-LSCs are CD64+CD11b+ "MATURE" sorts
#     (repo: amleppa/vv-resistance_paper, scripts/figure4_supfigure4.Rmd).
#   - Only three pairwise DESeq2 tables, all against LMPP-LSC (Data S1
#     Sheets 5-7 = repo input/DEG_LMPP_{HSC,MEP,MoDe}.tsv, identical):
#       Sheet5  LMPP-LSC vs HSC-LSC    (GPR56+ LSC vs GPR56+ LSC)
#       Sheet6  LMPP-LSC vs MEP-LSC    (GPR56+ LSC vs GPR56+ LSC)
#       Sheet7  LMPP-LSC vs MoDe-LSC   (GPR56+ LSC vs CD64+CD11b+ MATURE sort)
#     Positive log2FoldChange = higher in LMPP-LSC (checked on markers:
#     DNTT/CD19 +, CRHBP/HLF/AVP -, GATA1/KLF1/CA1 - vs MEP, CD14/LYZ - vs MoDe).
#
# SO EVERY SET HERE IS RECONSTRUCTED, NOT PUBLISHED:
#   HSC-LSC  = up in HSC-LSC vs LMPP-LSC   (Sheet5, log2FC < 0)
#   MEP-LSC  = up in MEP-LSC vs LMPP-LSC   (Sheet6, log2FC < 0)
#   MoDe-LSC = up in MoDe-LSC vs LMPP-LSC  (Sheet7, log2FC < 0)
#   LMPP-LSC = up in LMPP-LSC in all three contrasts (log2FC > 0, padj < 0.05)
#   High-confidence: HSC/MEP/MoDe genes that are NOT also significantly up in
#   either of the other two subtypes vs LMPP (an indirect proxy for
#   "subtype vs the other three" - there is no direct HSC vs MEP etc. test).
#   LMPP's full set is already the 3-way consistent set, so its high-confidence
#   set additionally requires log2FC > 1 in all three contrasts.
#
# Inputs : signatures/trumpp/1-s2.0-S1934590926001529-mmc2.xlsx (Data S1,
#          downloaded by Nenad from the journal site)
# Outputs: signatures/trumpp/derived/  (GMTs, TSV, xlsx, README.md)
# Run locally: Rscript 68.waclawiczek_lsc_signatures.R   (from scripts/)
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  # Annotation packages first, tidyverse last: ensembldb masks filter() and
  # AnnotationDbi masks select(), so dplyr has to be attached after them.
  # select() is still written as dplyr::select() / AnnotationDbi::select().
  library(AnnotationDbi); library(org.Hs.eg.db); library(EnsDb.Hsapiens.v86)
  library(readxl); library(openxlsx)
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
})

# Paths and thresholds. PADJ is the FDR cut-off asked for (0.05); TOP_N are
# the ranked set sizes (25/50/100 from the brief, 200/500 added to match the
# clust1-4 TP53 signatures in report 67).
IN_XLSX <- "../signatures/trumpp/1-s2.0-S1934590926001529-mmc2.xlsx"
OUT_DIR <- "../signatures/trumpp/derived"
PADJ    <- 0.05
TOP_N   <- c(25, 50, 100, 200, 500)
HC_LMPP_LFC <- 1
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Read the three subtype contrasts. Sheet names and their meaning come from
# the "Overview" sheet; the check stops the script if the workbook changes.
ov <- read_excel(IN_XLSX, sheet = "Overview", col_names = FALSE)
stopifnot(ov[[2]][ov[[1]] %in% "Sheet5"] == "LMPP-LSC vs. HSC-LSC",
          ov[[2]][ov[[1]] %in% "Sheet6"] == "LMPP-LSC vs. MEP-LSCs",
          ov[[2]][ov[[1]] %in% "Sheet7"] == "LMPP-LSC vs. MoDe-LSC")
contrasts <- tribble(
  ~sheet,   ~other,  ~contrast,
  "Sheet5", "HSC",   "LMPP-LSC vs HSC-LSC (GPR56+ LSC vs GPR56+ LSC)",
  "Sheet6", "MEP",   "LMPP-LSC vs MEP-LSC (GPR56+ LSC vs GPR56+ LSC)",
  "Sheet7", "MoDe",  "LMPP-LSC vs MoDe-LSC (GPR56+ LSC vs CD64+CD11b+ MATURE)")
de <- pmap_dfr(contrasts, function(sheet, other, contrast)
  read_excel(IN_XLSX, sheet = sheet) %>%
    mutate(sheet = sheet, other = other, contrast = contrast))
# padj is NA for 125 genes in Sheet7 (DESeq2 independent filtering): treated
# as not significant.
de <- de %>% mutate(sig = !is.na(padj) & padj < PADJ)

# ---- Gene identifiers ----------------------------------------------------
# The published SYMBOLs were passed through R's make.names(), so "-" became
# "." (HLA.A, ERICH1.AS1, RP11.34P13.13). Each symbol is restored by trying,
# in order: as published; all "." -> "-"; only the first "." -> "-" (GENCODE
# clone names such as RP11-34P13.13 keep their second dot). The first
# candidate known to either org.Hs.eg.db (current HGNC symbols + aliases) or
# EnsDb v86 (GENCODE-era gene names, closest to the paper's v19) wins.
known_org  <- unique(c(keys(org.Hs.eg.db, "SYMBOL"), keys(org.Hs.eg.db, "ALIAS")))
ens_genes  <- genes(EnsDb.Hsapiens.v86, columns = c("gene_id", "gene_name"), return.type = "data.frame")
known_ens  <- unique(ens_genes$gene_name)
restore <- function(s) {
  cands <- unique(c(s, gsub(".", "-", s, fixed = TRUE), sub(".", "-", s, fixed = TRUE)))
  hit <- cands[cands %in% c(known_org, known_ens)]
  if (length(hit)) hit[1] else gsub(".", "-", s, fixed = TRUE)
}
id_map <- tibble(original_symbol = unique(de$SYMBOL)) %>%
  mutate(restored_symbol = vapply(original_symbol, restore, character(1)))

# Current HGNC symbol: the restored symbol if it is a current org.Hs.eg.db
# SYMBOL; otherwise via ALIAS (kept only when the alias points to exactly one
# gene - ambiguous aliases are flagged and the restored symbol is kept).
cur_sym  <- keys(org.Hs.eg.db, "SYMBOL")
alias_tb <- AnnotationDbi::select(org.Hs.eg.db, keys = setdiff(id_map$restored_symbol, cur_sym),
                                  keytype = "ALIAS", columns = "SYMBOL") %>%
  filter(!is.na(SYMBOL)) %>% group_by(ALIAS) %>%
  summarise(n_targets = n_distinct(SYMBOL), alias_symbol = paste(unique(SYMBOL), collapse = ";"), .groups = "drop")
id_map <- id_map %>%
  left_join(alias_tb, by = c("restored_symbol" = "ALIAS")) %>%
  mutate(gene_symbol = case_when(restored_symbol %in% cur_sym ~ restored_symbol,
                                 !is.na(n_targets) & n_targets == 1 ~ alias_symbol,
                                 TRUE ~ restored_symbol),
         mapping_note = case_when(
           original_symbol != restored_symbol & restored_symbol %in% cur_sym ~ "dots restored to dashes",
           restored_symbol %in% cur_sym ~ "current HGNC symbol",
           !is.na(n_targets) & n_targets == 1 ~ paste0("updated from alias ", restored_symbol),
           !is.na(n_targets) & n_targets > 1 ~ paste0("AMBIGUOUS alias (", alias_symbol, "); kept as published"),
           restored_symbol %in% known_ens ~ "GENCODE-era name, not a current HGNC symbol",
           TRUE ~ "not found in org.Hs.eg.db or EnsDb v86"))

# Ensembl gene ID: from org.Hs.eg.db for the current symbol, else from EnsDb
# v86 for the restored (GENCODE-era) name. Several IDs are joined with ";".
ens_org <- AnnotationDbi::select(org.Hs.eg.db, keys = intersect(id_map$gene_symbol, cur_sym),
                                 keytype = "SYMBOL", columns = "ENSEMBL") %>%
  filter(!is.na(ENSEMBL)) %>% group_by(SYMBOL) %>% summarise(e1 = paste(unique(ENSEMBL), collapse = ";"))
ens_v86 <- ens_genes %>% group_by(gene_name) %>% summarise(e2 = paste(unique(gene_id), collapse = ";"))
id_map <- id_map %>%
  left_join(ens_org, by = c("gene_symbol" = "SYMBOL")) %>%
  left_join(ens_v86, by = c("restored_symbol" = "gene_name")) %>%
  mutate(ensembl_gene_id = coalesce(e1, e2)) %>%
  dplyr::select(original_symbol, gene_symbol, ensembl_gene_id, mapping_note)
write.table(id_map, file.path(OUT_DIR, "Waclawiczek2026_symbol_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

de <- de %>% left_join(id_map, by = c("SYMBOL" = "original_symbol"))

# ---- Subtype gene lists --------------------------------------------------
# For HSC/MEP/MoDe the sign is flipped so log2FoldChange is always "subtype
# vs comparator" (positive = higher in the named subtype). One row per gene.
one_vs_lmpp <- de %>%
  filter(sig, log2FoldChange < 0) %>%
  transmute(LSC_subtype = paste0(other, "-LSC"), gene_symbol, ensembl_gene_id, original_symbol = SYMBOL,
            baseMean, log2FoldChange = -log2FoldChange, pvalue, padj, contrast,
            mapping_note)

# LMPP-LSC: significantly up in LMPP in all three contrasts. Its ranking
# statistic is the smallest of the three log2FCs (it has to beat every other
# subtype); the TSV keeps one row per contrast with the same rank.
lmpp_genes <- de %>% filter(sig, log2FoldChange > 0) %>% count(SYMBOL) %>% filter(n == 3) %>% pull(SYMBOL)
lmpp <- de %>% filter(SYMBOL %in% lmpp_genes) %>%
  transmute(LSC_subtype = "LMPP-LSC", gene_symbol, ensembl_gene_id, original_symbol = SYMBOL,
            baseMean, log2FoldChange, pvalue, padj, contrast, mapping_note)

# Rank within subtype by log2FC toward the subtype (largest first). For LMPP
# the per-gene score is the minimum log2FC over its three rows.
ranks <- bind_rows(one_vs_lmpp, lmpp) %>%
  group_by(LSC_subtype, original_symbol) %>% summarise(score = min(log2FoldChange), .groups = "drop") %>%
  group_by(LSC_subtype) %>% arrange(desc(score), .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()

# High-confidence: HSC/MEP/MoDe genes not significantly up in either other
# non-LMPP subtype vs LMPP; LMPP genes with log2FC > 1 in all three contrasts.
up_in <- one_vs_lmpp %>% distinct(LSC_subtype, original_symbol)
hc <- bind_rows(
  up_in %>% group_by(original_symbol) %>% filter(n() == 1) %>% ungroup(),
  lmpp %>% group_by(LSC_subtype, original_symbol) %>% filter(all(log2FoldChange > HC_LMPP_LFC)) %>%
    ungroup() %>% distinct(LSC_subtype, original_symbol)) %>%
  mutate(high_confidence = TRUE)

subtype_levels <- c("HSC-LSC", "LMPP-LSC", "MEP-LSC", "MoDe-LSC")
res <- bind_rows(one_vs_lmpp, lmpp) %>%
  left_join(ranks, by = c("LSC_subtype", "original_symbol")) %>%
  left_join(hc, by = c("LSC_subtype", "original_symbol")) %>%
  mutate(high_confidence = coalesce(high_confidence, FALSE),
         source = "Reconstructed from Waclawiczek 2026 Data S1 (DESeq2, pairwise vs LMPP-LSC); not a published signature",
         LSC_subtype = factor(LSC_subtype, levels = subtype_levels)) %>%
  arrange(LSC_subtype, rank, contrast) %>%
  dplyr::select(LSC_subtype, gene_symbol, ensembl_gene_id, log2FoldChange, pvalue, padj, rank, contrast, source,
                original_symbol, baseMean, high_confidence, mapping_note)
write.table(res, file.path(OUT_DIR, "Waclawiczek2026_LSC_DE_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Gene sets and GMT files ----------------------------------------------
# One ordered, de-duplicated symbol vector per subtype (current HGNC symbols).
ordered <- res %>% distinct(LSC_subtype, rank, gene_symbol, high_confidence) %>% arrange(LSC_subtype, rank)
full_sets <- split(ordered$gene_symbol, ordered$LSC_subtype) %>% lapply(unique)
hc_sets   <- split(ordered$gene_symbol[ordered$high_confidence], ordered$LSC_subtype[ordered$high_confidence]) %>% lapply(unique)

# GMT writer: name <tab> description <tab> genes.
write_gmt <- function(sets, desc, file) {
  lines <- vapply(names(sets), function(n) paste(c(n, desc[[n]], sets[[n]]), collapse = "\t"), character(1))
  writeLines(lines, file.path(OUT_DIR, file))
}
desc_of <- function(sub, what) sprintf("Waclawiczek2026 %s, %s; reconstructed from Data S1 pairwise DESeq2 vs LMPP-LSC (padj<%s), ranked by log2FC", sub, what, PADJ)

all_sets <- c(setNames(full_sets, paste0("WACLAWICZEK2026_", names(full_sets), "_ALL")),
              setNames(hc_sets,   paste0("WACLAWICZEK2026_", names(hc_sets),   "_HIGHCONF")))
write_gmt(all_sets, setNames(c(desc_of(names(full_sets), "all significant"), desc_of(names(hc_sets), "high-confidence")),
                             names(all_sets)), "Waclawiczek2026_LSC_signatures.gmt")
for (n in TOP_N) {
  s <- setNames(lapply(full_sets, head, n), paste0("WACLAWICZEK2026_", names(full_sets), "_TOP", n))
  write_gmt(s, setNames(desc_of(names(full_sets), paste("top", n)), names(s)),
            sprintf("Waclawiczek2026_LSC_signatures_top%d.gmt", n))
}
saveRDS(list(all = full_sets, high_confidence = hc_sets,
             top = setNames(lapply(TOP_N, function(n) lapply(full_sets, head, n)), paste0("top", TOP_N))),
        file.path(OUT_DIR, "Waclawiczek2026_LSC_signatures.rds"))

# ---- Summaries -------------------------------------------------------------
# Set sizes (what each top-N actually contains, since HSC-LSC is short) and
# pairwise overlap of the full sets.
sizes <- tibble(LSC_subtype = names(full_sets),
                all_significant = lengths(full_sets),
                high_confidence = lengths(hc_sets)[names(full_sets)]) %>%
  bind_cols(as_tibble(setNames(lapply(TOP_N, function(n) pmin(n, lengths(full_sets))), paste0("top", TOP_N))))
ov_mat <- outer(names(full_sets), names(full_sets),
                Vectorize(function(a, b) length(intersect(full_sets[[a]], full_sets[[b]]))))
dimnames(ov_mat) <- list(names(full_sets), names(full_sets))
overlap <- as.data.frame(ov_mat) %>% rownames_to_column("LSC_subtype")
# Mapping summary by category (the notes themselves name the alias, so they
# are collapsed by stripping everything after the category words).
map_summary <- id_map %>%
  mutate(category = case_when(str_detect(mapping_note, "^updated from alias") ~ "updated from unambiguous alias",
                              str_detect(mapping_note, "^AMBIGUOUS") ~ "ambiguous alias, kept as published",
                              TRUE ~ mapping_note)) %>%
  count(category, name = "n_symbols") %>% arrange(desc(n_symbols))

# Excel workbook: README-style overview, sizes, overlap, one sheet per subtype
# (all rows from the TSV), and the symbol mapping table.
wb <- createWorkbook()
addWorksheet(wb, "sizes");   writeData(wb, "sizes", sizes)
addWorksheet(wb, "overlap"); writeData(wb, "overlap", overlap)
for (s in subtype_levels) { addWorksheet(wb, s); writeData(wb, s, res %>% filter(LSC_subtype == s)) }
addWorksheet(wb, "symbol_mapping"); writeData(wb, "symbol_mapping", id_map)
saveWorkbook(wb, file.path(OUT_DIR, "Waclawiczek2026_LSC_signatures.xlsx"), overwrite = TRUE)

# README with provenance, exact contrasts, method, sizes, overlap, mapping.
md_tab <- function(df) {
  df <- as.data.frame(df)
  c(paste("|", paste(names(df), collapse = " | "), "|"),
    paste0(paste(rep("|---", ncol(df)), collapse = ""), "|"),
    apply(df, 1, function(r) paste("|", paste(trimws(r), collapse = " | "), "|")))
}
readme <- c(
  "# Waclawiczek et al. 2026 LSC-subtype signatures (reconstructed)", "",
  "Source paper: Waclawiczek A, Leppä AM, Renders S, ... Trumpp A. *Leukemic stem cell subtypes determine venetoclax resistance and therapeutic vulnerabilities in AML.* Cell Stem Cell 33(6):982-999 (2026). doi:10.1016/j.stem.2026.04.012", "",
  sprintf("Generated %s by `scripts/68.waclawiczek_lsc_signatures.R`.", Sys.Date()), "",
  "## Published vs reconstructed", "",
  "**No published subtype signatures exist.** The authors assigned LSC subtypes by projecting bulk RNA-seq of FACS-sorted GPR56+ LSCs onto the Stuart et al. healthy BM CITE-seq reference; MoDe-LSCs are CD64+CD11b+ (\"MATURE\") sorts from LAMP5+ monocytic AMLs (GitHub amleppa/vv-resistance_paper, `scripts/figure4_supfigure4.Rmd`). Figure 4C shows only transcription factors (DoRothEA A-C) from the pairwise tables, filtered padj < 0.1 and |log2FC| > 1.5.",
  "Every gene set in this folder is therefore **computationally reconstructed** from the published pairwise DESeq2 tables. The original workbook is kept unmodified in the parent folder.", "",
  "## Source tables (Data S1 = mmc2.xlsx; identical to repo `input/DEG_LMPP_*.tsv`)", "",
  "| Sheet | Contrast | Sorted populations | Sign |", "|---|---|---|---|",
  "| Sheet5 | LMPP-LSC vs HSC-LSC | GPR56+ LSC vs GPR56+ LSC | + = higher in LMPP |",
  "| Sheet6 | LMPP-LSC vs MEP-LSC | GPR56+ LSC vs GPR56+ LSC | + = higher in LMPP |",
  "| Sheet7 | LMPP-LSC vs MoDe-LSC | GPR56+ LSC vs CD64+CD11b+ MATURE | + = higher in LMPP |", "",
  "Direction checked on markers (DNTT, CD19 + in LMPP; CRHBP higher in HSC-LSC; GATA1/KLF1/CA1 higher in MEP-LSC; CD14/LYZ/FCGR1A higher in MoDe-LSC). No HSC vs MEP, HSC vs MoDe or MEP vs MoDe test was published, so true one-vs-rest sets cannot be built from Data S1.", "",
  "## Method", "",
  sprintf("- **HSC-LSC / MEP-LSC / MoDe-LSC**: genes with padj < %s and log2FC < 0 in their contrast vs LMPP-LSC. Reported log2FoldChange is sign-flipped (positive = higher in the named subtype).", PADJ),
  sprintf("- **LMPP-LSC**: padj < %s and log2FC > 0 in all three contrasts; ranked by the smallest of the three log2FCs; one TSV row per contrast.", PADJ),
  "- **Ranking**: by log2FC toward the subtype (DESeq2 unshrunk estimates, as published), largest first. Low-count genes can rank high; baseMean is kept in the TSV.",
  "- **Top N** (25, 50, 100 as requested; 200, 500 added to match the TP53 clust1-4 sets in report 67): first N of the ranked list, or all genes when fewer pass.",
  sprintf("- **High-confidence**: HSC/MEP/MoDe genes not also significantly up in either other non-LMPP subtype vs LMPP (an indirect proxy for subtype-specific); LMPP genes with log2FC > %s in all three contrasts.", HC_LMPP_LFC),
  "- **MoDe-LSC caveat**: its contrast compares two different FACS gates (stem-like GPR56+ vs mature CD64+CD11b+), so the MoDe set carries general monocytic-maturation genes, not only LSC-specific ones.",
  "- **HSC-LSC caveat**: only a small number of genes pass in the HSC direction (table below), so top-200/500 HSC sets are capped.", "",
  "## Gene identifiers", "",
  "The published symbols were mangled by R `make.names()` (\"-\" -> \".\"). Dashes were restored where the restored name exists in org.Hs.eg.db or EnsDb.Hsapiens.v86 (GENCODE-era names, closest available to the paper's GENCODE v19); symbols were then updated to current HGNC via org.Hs.eg.db aliases when the alias is unambiguous. Ensembl IDs come from org.Hs.eg.db, else EnsDb v86. Original symbols are kept in every table; the full mapping is in `Waclawiczek2026_symbol_mapping.tsv`.", "",
  md_tab(map_summary), "",
  "## Set sizes", "", md_tab(sizes), "",
  "## Overlap between full sets (number of shared genes)", "", md_tab(overlap), "",
  "## Files", "",
  "- `Waclawiczek2026_LSC_signatures.gmt` - all significant + high-confidence sets",
  sprintf("- `Waclawiczek2026_LSC_signatures_top{%s}.gmt` - ranked top-N sets", paste(TOP_N, collapse = ",")),
  "- `Waclawiczek2026_LSC_DE_results.tsv` - per-gene statistics (LSC_subtype, gene_symbol, ensembl_gene_id, log2FoldChange, pvalue, padj, rank, contrast, source, plus original_symbol, baseMean, high_confidence, mapping_note)",
  "- `Waclawiczek2026_LSC_signatures.xlsx` - sizes, overlap, one sheet per subtype, symbol mapping",
  "- `Waclawiczek2026_LSC_signatures.rds` - the same sets as R lists (for UCell)",
  "- `Waclawiczek2026_symbol_mapping.tsv` - published -> current symbol and Ensembl ID")
writeLines(readme, file.path(OUT_DIR, "README.md"))

# Console summary for the run log.
print(sizes); print(ov_mat); print(map_summary)
cat("\nTop 15 per subtype:\n"); for (s in names(full_sets)) cat(s, ":", paste(head(full_sets[[s]], 15), collapse = ", "), "\n")
cat("\nHigh-confidence top 15:\n"); for (s in names(hc_sets)) cat(s, ":", paste(head(hc_sets[[s]], 15), collapse = ", "), "\n")
