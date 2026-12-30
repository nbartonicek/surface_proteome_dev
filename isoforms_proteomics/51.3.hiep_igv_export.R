#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 51.3.hiep_igv_export.R
#
# Export for Hiep: which novel transcripts to visualise (IGV / per-group BAMs),
# in which samples (donors, runs), and which cells belong to each analysis
# group, in the barcode formats of his long-read output.
#
# Inputs (all already produced):
#   - script 50: per-cell groups (named_group_cells.rds)
#   - script 51: cached per-cell isoform counts (isoform_group_sums.rds)
#   - script 51.1: candidate tables (top_surface_per_group.csv) and gene context
#   - script 51.2: protein verdicts and novel junctions
#   - Hiep's isoforms.gtf (transcript coordinates)
#
# Writes to ../../results/hiep_igv_request/:
#   transcripts_to_visualise.csv  one row per candidate transcript: locus, junctions,
#                                 groups, donors/runs carrying it, normal comparators
#   samples_by_group.csv          cells per group x donor x run (what to subset)
#   cells_by_group.csv            every analysed cell: group, donor, run, both barcode formats
#   barcodes/<run>/<group>.txt    10x-style barcodes (with -1) per run and group, for subset-bam
#   isoform_positive_cells.csv    per candidate transcript, the cells with >= 1 count
#   README.txt                    what each file is
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr); library(data.table); library(Matrix)
})
setwd("/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen/scripts/isoforms_proteomics")

OUT <- "../../results/hiep_igv_request"
dir.create(file.path(OUT, "barcodes"), recursive = TRUE, showWarnings = FALSE)
IGV_PAD <- 1000   # bp added each side of the transcript span for the IGV locus

# --- Groups (script 50) ------------------------------------------------------
# pb_group = the genotype-matched groups used in scripts 50-51.2 (normal HSC =
# cluster 3 cells of normal donors only). Normal-donor stem/progenitor cells
# outside cluster 3 are added as a second normal comparator.
g50 <- readRDS("../../results/report_261009/cache/named_group_cells.rds")
cells <- g50$cells %>% mutate(across(c(cell, donor, run, genotype_group, celltype, sp_cluster, pb_group), as.character)) %>%
  mutate(analysis_group = case_when(!is.na(pb_group) ~ pb_group,
                                    category == "Normal" ~ "normal stem/progenitor (not cluster 3)",
                                    TRUE ~ NA_character_)) %>%
  filter(!is.na(analysis_group)) %>%
  # Barcode formats: ours = LK1_<bc>-1; Hiep's isoform matrix = LK1_<bc>;
  # raw 10x cell barcode (CB tag in the run's BAM) = <bc>-1.
  mutate(isoform_barcode = sub("-1$", "", cell), cb_10x = sub("^LK[0-9]+_", "", cell))
group_levels <- c("TP53 HSC", "FLT3 HSC", "FLT3 GMP", "KRAS GMP", "normal HSC", "normal stem/progenitor (not cluster 3)")
stopifnot(all(cells$analysis_group %in% group_levels))
cells <- cells %>% mutate(analysis_group = factor(analysis_group, levels = group_levels)) %>% arrange(analysis_group, run, donor)

fwrite(cells %>% transmute(analysis_group, donor, run, genotype_group, celltype, cluster = sp_cluster, cell_id = cell, isoform_barcode, cb_10x),
       file.path(OUT, "cells_by_group.csv"))
samples <- cells %>% count(analysis_group, donor, run, genotype_group, name = "cells") %>% arrange(analysis_group, desc(cells))
fwrite(samples, file.path(OUT, "samples_by_group.csv"))

# One barcode file per run and group (10x CB format), for subset-bam / samtools.
walk(split(cells, list(cells$run, cells$analysis_group), drop = TRUE), function(d) {
  dir.create(file.path(OUT, "barcodes", d$run[1]), showWarnings = FALSE)
  writeLines(d$cb_10x, file.path(OUT, "barcodes", d$run[1], paste0(str_replace_all(as.character(d$analysis_group[1]), "[^A-Za-z0-9]+", "_"), ".txt")))
})

# --- Candidate transcripts (scripts 51.1 / 51.2) -------------------------------
cand <- fread("../../results/novel_isoforms_scored/tables/top_surface_per_group.csv")
verd <- fread("../../results/novel_isoform_proteins/tables/candidate_protein_verdicts.csv")
jx <- fread("../../results/novel_isoform_proteins/tables/novel_junctions_flanks.csv")
ctx <- fread("../../results/novel_isoforms_scored/tables/follow_up_gene_isoform_context.csv")
ids <- unique(cand$merged_id)

# Transcript spans from Hiep's GTF. The share drops out under long streaming
# reads, so the GTF is copied to local disk (size checked) and grepped there.
gtf_local <- tempfile(fileext = ".gtf")
stopifnot(file.copy("../../results/isoforms/isoforms.gtf", gtf_local), file.size(gtf_local) == file.size("../../results/isoforms/isoforms.gtf"))
pat <- tempfile(); writeLines(sprintf('transcript_id "%s";', ids), pat)
tx <- fread(cmd = sprintf("awk -F'\\t' '$3==\"transcript\"' '%s' | grep -F -f '%s'", gtf_local, pat), header = FALSE, sep = "\t",
            col.names = c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr")) %>%
  transmute(merged_id = str_match(attr, 'transcript_id "([^"]+)"')[, 2], canonical_id = str_match(attr, 'canonical_id "([^"]+)"')[, 2], chr, start, end, strand)
unlink(gtf_local)
stopifnot(setequal(tx$merged_id, ids))

# Who carries each transcript: per-cell counts from script 51's cache
# (compartment cells), joined to the groups above.
S <- readRDS("../../results/novel_isoforms_surface/cache/isoform_group_sums.rds")
cc <- S$cell_counts[intersect(ids, rownames(S$cell_counts)), , drop = FALSE]
pos <- summary(cc) %>% as_tibble() %>% transmute(merged_id = rownames(cc)[i], cell = colnames(cc)[j], counts = x) %>%
  inner_join(cells %>% select(cell, analysis_group, donor, run, celltype, isoform_barcode, cb_10x), by = "cell")
fwrite(pos %>% left_join(tx %>% select(merged_id), by = "merged_id") %>% arrange(merged_id, analysis_group, donor),
       file.path(OUT, "isoform_positive_cells.csv"))

# Per transcript: groups it was selected in, carriers by donor/run, protein
# verdict, novel junctions, IGV locus, and the normal comparator samples.
carriers <- pos %>% group_by(merged_id, donor, run) %>% summarise(n = n(), .groups = "drop") %>% arrange(merged_id, desc(n)) %>%
  group_by(merged_id) %>% summarise(carrier_donors = paste(sprintf("%s [%s] %d cells", donor, run, n), collapse = "; "),
                                    runs_to_load = paste(sort(unique(run)), collapse = ","), .groups = "drop")
normal_runs <- samples %>% filter(str_detect(analysis_group, "^normal")) %>% group_by(donor, run) %>% summarise(cells = sum(cells), .groups = "drop") %>%
  arrange(desc(cells)) %>% transmute(s = sprintf("%s [%s] %d cells", donor, run, cells)) %>% pull(s) %>% paste(collapse = "; ")
out <- cand %>% group_by(merged_id, gene_name) %>%
  summarise(selected_in = paste(unique(group), collapse = ", "),
            penetrance = paste(sprintf("%s %.1f%%", group, pen), collapse = "; "),
            normal_penetrance_pct = round(max(pen_normal_cmp), 2), .groups = "drop") %>%
  left_join(tx, by = "merged_id") %>%
  left_join(verd %>% select(merged_id, protein_class = class, orf_type, ref_len, nov_len), by = "merged_id") %>%
  left_join(jx %>% group_by(merged_id) %>% summarise(novel_junctions = paste(sprintf("%s:%s", chr, intron), collapse = "; "), .groups = "drop"), by = "merged_id") %>%
  left_join(carriers, by = "merged_id") %>%
  mutate(igv_locus = sprintf("%s:%d-%d", chr, start - IGV_PAD, end + IGV_PAD), span_bp = end - start + 1,
         normal_comparators = normal_runs,
         # Priority for read inspection: candidates whose protein call matters
         # most for the target question come first (see script 51.2).
         priority = case_when(merged_id %in% c("NovelTx29225") ~ "1: possible new extracellular sequence",
                              gene_name %in% c("S1PR4", "TACSTD2", "BST1", "CEACAM4") ~ "2: key follow-up gene",
                              str_detect(gene_name, "^IG[HLK]") ~ "4: immunoglobulin, check cell identity",
                              TRUE ~ "3: other surface candidate")) %>%
  arrange(priority, gene_name) %>%
  select(priority, gene_name, merged_id, canonical_id, igv_locus, chr, start, end, strand, span_bp, novel_junctions, selected_in, penetrance,
         normal_penetrance_pct, protein_class, orf_type, ref_len, nov_len, carrier_donors, runs_to_load, normal_comparators)
fwrite(out, file.path(OUT, "transcripts_to_visualise.csv"))

writeLines(c(
  "Novel AML isoforms - read inspection request (generated by amgen/scripts/isoforms_proteomics/51.3.hiep_igv_export.R)",
  "",
  "transcripts_to_visualise.csv  candidate transcripts (merged_id = your isoform IDs), IGV locus (transcript +/- 1 kb),",
  "                              novel junctions (intron coordinates absent from all annotated transcripts), groups and",
  "                              donors/runs carrying the isoform, normal comparator samples, predicted protein class.",
  "samples_by_group.csv          cells per analysis group x donor x run.",
  "cells_by_group.csv            every cell in the analysis: group, donor, run, celltype, cluster;",
  "                              isoform_barcode = your matrix format (LK1_<bc>), cb_10x = CB tag format (<bc>-1).",
  "barcodes/<run>/<group>.txt    CB barcodes per run and group, e.g. for subset-bam / samtools view -D CB:file.",
  "isoform_positive_cells.csv    per transcript, the cells with >= 1 assigned count (stem/progenitor compartment).",
  "",
  "Groups: TP53 HSC, FLT3 HSC, FLT3 GMP, KRAS GMP (AML cells of the matching genotype only), normal HSC (cluster 3,",
  "normal donors only), normal stem/progenitor (not cluster 3) = remaining normal-donor stem/progenitor cells.",
  "Ask: per transcript, pooled reads per group (AML group vs normal), full-length reads spanning the novel junctions,",
  "and per-donor support."), file.path(OUT, "README.txt"))

message(sprintf("Wrote %d transcripts, %s cells in %d groups, %d isoform-positive cell entries to %s",
                nrow(out), format(nrow(cells), big.mark = ","), n_distinct(cells$analysis_group), nrow(pos), normalizePath(OUT)))
