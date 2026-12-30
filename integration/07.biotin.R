#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 07.biotin.R - biotin, the readout of surface sugars.
#
# LK1 and LK2 are left out of everything except the stain check, because the
# stain failed there.
#
# Two values per cell:
#   biotin      joint DSB, as for every other antibody
#   biotin_adj  the same after removing overall antibody load (cells that bind
#               more of every antibody also bind more anti-biotin). The slope
#               is estimated within donor and cell type, so differences
#               between donors are not removed.
#
# A. Stain check per run on raw counts.
# B. Donor medians per cell type; AML and each genotype against normal, with
#    run in the model (limma), for both values.
# C. Genes that rise or fall with biotin inside a donor: cells of a cell type
#    are ranked by biotin_adj, cut into 10 bins, and summed. A gene counts if
#    the direction repeats across donors. Then sugar-pathway genes and the
#    Hallmark sets.
# D. The same for the other antibodies.
# E. Biotin on a patient's cancer cells against the same patient's normal
#    cells of the same type (donors that pass step 06).
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages(library(SeuratObject))
BT <- list(n_bins = 10, min_cells_donor = 200, min_cells_type = 50)
GROUPS <- list(`Stem / progenitor` = STEM_TYPES, `Monocyte / DC` = c("Monocyte", "Pro-Monocyte", "cDC"), `T / NK` = c("Naive T", "CD4 Memory T", "CD8 Memory T", "NK"))
hall_path <- file.path(PROJ, "annotation", "msigdb_hallmark.gmt"); if (!file.exists(hall_path)) stop("Missing: ", hall_path)

# Families of genes that build, extend or trim the sugars on surface proteins
# and lipids (curated by hand from the standard pathway names).
SUGAR <- list(
  `Sialic acid: making and activating it` = c("GNE", "NANS", "NANP", "CMAS", "SLC35A1"),
  `Sialic acid: adding it (ST3/ST6/ST8)` = c("ST3GAL1", "ST3GAL2", "ST3GAL3", "ST3GAL4", "ST3GAL5", "ST3GAL6", "ST6GAL1", "ST6GAL2", "ST6GALNAC1", "ST6GALNAC2", "ST6GALNAC3", "ST6GALNAC4", "ST6GALNAC5", "ST6GALNAC6", "ST8SIA1", "ST8SIA4", "ST8SIA6"),
  `Sialic acid: removing it` = c("NEU1", "NEU3", "NEU4", "CTSA"),
  `N-glycans: core and branching` = c("DPAGT1", "ALG1", "ALG2", "ALG3", "ALG5", "ALG6", "ALG8", "ALG9", "ALG10", "ALG11", "ALG12", "ALG13", "ALG14", "MGAT1", "MGAT2", "MGAT3", "MGAT4A", "MGAT4B", "MGAT5", "MAN1A1", "MAN1A2", "MAN1B1", "MAN1C1", "MAN2A1", "MAN2A2", "STT3A", "STT3B", "RPN1", "RPN2", "DDOST", "DAD1"),
  `O-glycans: GalNAc type` = c("GALNT1", "GALNT2", "GALNT3", "GALNT4", "GALNT6", "GALNT7", "GALNT10", "GALNT11", "GALNT12", "C1GALT1", "C1GALT1C1", "GCNT1", "GCNT2", "GCNT3", "B3GNT3", "B3GNT6"),
  `Galactose and LacNAc` = c("B4GALT1", "B4GALT2", "B4GALT3", "B4GALT4", "B4GALT5", "B4GALT6", "B3GALT4", "B3GALT6", "B3GNT2", "B3GNT5", "B3GNT7", "B3GNT8", "SLC35A2"),
  `Fucose` = c("FUT1", "FUT2", "FUT4", "FUT7", "FUT8", "FUT10", "FUT11", "POFUT1", "POFUT2", "GMDS", "GFUS", "FCSK", "FPGT", "SLC35C1"),
  `Proteoglycans (heparan, chondroitin)` = c("EXT1", "EXT2", "EXTL2", "EXTL3", "XYLT1", "XYLT2", "B4GALT7", "B3GAT3", "NDST1", "NDST2", "HS2ST1", "HS6ST1", "GLCE", "CHSY1", "CHPF", "CHPF2", "CHST3", "CHST7", "CHST11", "CHST12", "CHST14", "CHST15", "DSE", "SRGN", "SDC1", "SDC2", "SDC3", "SDC4"),
  `Glycolipids` = c("UGCG", "B4GALNT1", "GLB1", "GM2A", "A4GALT", "HEXA", "HEXB", "UGT8", "GBA1"),
  `Sugar building blocks (hexosamine, UDP/GDP sugars)` = c("GFPT1", "GFPT2", "GNPNAT1", "PGM3", "UAP1", "UAP1L1", "NAGK", "GALE", "GALK1", "GALK2", "GALT", "UGP2", "UGDH", "GMPPA", "GMPPB", "PMM1", "PMM2", "MPI"))
SUGAR <- bind_rows(imap(SUGAR, function(x, n) tibble(family = n, gene = x))) %>% distinct(gene, .keep_all = TRUE)

# Cells, with joint DSB protein values from the main version (step 03, 'empty').
R   <- readRDS(file.path(CACHE_DIR, "report_data.rds")); check_signature(R$signature, "The report data (step 05)")
dsb <- readRDS(file.path(CACHE_DIR, "joint_dsb_empty.rds")); check_signature(dsb$signature, "Joint DSB (step 03)")
stopifnot("biotin" %in% rownames(dsb$dsb))
cells <- R$cells %>% filter(cell %in% colnames(dsb$dsb)) %>% mutate(biotin = dsb$dsb["biotin", cell], load = log10(nCount_ADT_raw + 1))

# --- A. Stain check per run ----------------------------------------------
# Raw biotin counts in kept cells and in droplets not called a cell, next to
# the average isotype control (antibodies that should bind nothing).
stain <- map_dfr(RUNS, function(r) {
  x <- load_run(r); adt <- x$adt_raw; k <- x$kept_cells; bg <- setdiff(x$droplets$cell[!x$droplets$called_cell], k)
  iso <- intersect(R$isotypes, rownames(adt)); b <- adt["biotin", k]; tot <- Matrix::colSums(adt[, k])
  tibble(run = r, cells = length(k), background_droplets = length(bg), raw_biotin_cells = median(b), raw_biotin_background = median(adt["biotin", bg]),
         mean_isotype_cells = median(Matrix::colMeans(adt[iso, k])), pct_of_antibody_counts = 100 * sum(b) / sum(tot))
}) %>% left_join(cells %>% group_by(run) %>% summarise(dsb_median = median(biotin), dsb_q90 = quantile(biotin, 0.9), .groups = "drop"), by = "run") %>%
  mutate(vs_background = (raw_biotin_cells + 1) / (raw_biotin_background + 1), vs_isotype = (raw_biotin_cells + 1) / (mean_isotype_cells + 1), used = !run %in% CFG$biotin_failed_runs)
write.csv(stain, file.path(TAB_DIR, "biotin_stain_check.csv"), row.names = FALSE); print(as.data.frame(stain), digits = 3)

cells <- cells %>% filter(!run %in% CFG$biotin_failed_runs)
# Remove antibody load: slope within donor x cell type, centred on the
# overall mean load.
w <- cells %>% group_by(donor, celltype) %>% mutate(l0 = load - mean(load), b0 = biotin - mean(biotin)) %>% ungroup()
slope <- sum(w$l0 * w$b0) / sum(w$l0^2); cells$biotin_adj <- cells$biotin - slope * (cells$load - mean(cells$load))
message("Biotin rises by ", round(slope, 2), " DSB units per 10-fold more antibody counts in a cell")

# --- B. Donor medians and tests ------------------------------------------
don <- cells %>% group_by(donor, run, category, genotype_group, celltype) %>% filter(n() >= CFG$min_cells_protein) %>%
  summarise(n_cells = n(), biotin = median(biotin), biotin_adj = median(biotin_adj), .groups = "drop")
grp_test <- function(d, value, contrast) {
  a <- if (contrast == "AML") "AML" else contrast
  d <- d %>% mutate(g = if (contrast == "AML") category else as.character(genotype_group)) %>% filter(g %in% c(a, "Normal"))
  if (sum(d$g == a) < 3 || sum(d$g == "Normal") < 2) return(NULL)
  fit <- function(form) { X <- model.matrix(form, d); if (qr(X)$rank < ncol(X) || nrow(X) - ncol(X) < 2) return(c(NA, NA)); s <- summary(lm(d[[value]] ~ X - 1))$coefficients; s[nrow(s), c(1, 4)] }
  d$g <- factor(d$g, c("Normal", a)); d$run <- droplevels(factor(d$run))
  plain <- fit(~ g); run_adj <- if (nlevels(d$run) > 1) fit(~ run + g) else c(NA, NA)
  tibble(value = value, contrast = paste(a, "vs normal"), n_aml = sum(d$g == a), n_normal = sum(d$g == "Normal"), diff = plain[1], p = plain[2], diff_run = run_adj[1], p_run = run_adj[2])
}
tests <- map_dfr(unique(don$celltype), function(t) map_dfr(c("biotin", "biotin_adj"), function(v) map_dfr(c("AML", "TP53", "FLT3", "KRAS/NRAS"), function(k) {
  r <- grp_test(don %>% filter(celltype == t), v, k); if (is.null(r)) NULL else mutate(r, celltype = t, .before = 1) }))) %>%
  group_by(value, contrast) %>% mutate(FDR = p.adjust(p, "BH"), FDR_run = p.adjust(p_run, "BH")) %>% ungroup()
write.csv(tests, file.path(TAB_DIR, "biotin_group_tests.csv"), row.names = FALSE)

# --- C. Genes that move with biotin inside a donor ------------------------
obj <- readRDS(file.path(CACHE_DIR, "rna_all_cells.rds")); X <- LayerData(obj, assay = "RNA", layer = "counts"); rm(obj); invisible(gc())
X <- X[!grepl("^ENSG|^MT-|^RP[SL][0-9]", rownames(X)), ]
hall <- strsplit(readLines(hall_path), "\t"); hall <- setNames(lapply(hall, `[`, -(1:2)), vapply(hall, `[`, "", 1))
# Bins are made within donor AND cell type, so a rise in biotin is not just a
# change from one cell type to another.
bin_cells <- function(types) cells %>% filter(celltype %in% types) %>% group_by(donor, celltype) %>% filter(n() >= BT$min_cells_type) %>% mutate(bin = ntile(biotin_adj, BT$n_bins)) %>%
  group_by(donor) %>% filter(n() >= BT$min_cells_donor) %>% ungroup()
meta <- function(M, lab, donor_cat) { # M: feature x donor matrix of correlations
  use <- donor_cat[colnames(M)] == "AML"; Z <- atanh(pmax(pmin(M[, use, drop = FALSE], 0.99), -0.99)); Z <- Z[rowSums(!is.na(Z)) >= max(3, ceiling(0.6 * ncol(Z))), , drop = FALSE]
  fit <- limma::eBayes(limma::lmFit(Z)); tibble(feature = rownames(Z), group = lab, donors = rowSums(!is.na(Z)), mean_rho = tanh(rowMeans(Z, na.rm = TRUE)),
    same_direction = pmax(rowMeans(Z > 0, na.rm = TRUE), rowMeans(Z < 0, na.rm = TRUE)), t = fit$t[, 1], p = fit$p.value[, 1], FDR = p.adjust(fit$p.value[, 1], "BH"),
    healthy_rho = if (any(!use)) rowMeans(M[rownames(Z), !use, drop = FALSE], na.rm = TRUE) else NA_real_)
}
cat_of <- setNames(as.character(donors$category), donors$donor)
gene_rho <- list(); gene_meta <- list(); prot_rho <- list(); prot_meta <- list(); sets <- list()
prot <- setdiff(rownames(dsb$dsb), c("biotin", R$isotypes))
for (n in names(GROUPS)) {
  b <- bin_cells(GROUPS[[n]]); if (n_distinct(b$donor[b$category == "AML"]) < 3) next
  f <- factor(paste(b$donor, b$bin, sep = "|")); S <- as.matrix(X[, b$cell] %*% sparse.model.matrix(~ 0 + f)); colnames(S) <- levels(f)
  lib <- colSums(S); S <- S[rowMeans(S >= 5) > 0.5, ]; C <- log2(t(t(S) / lib) * 1e6 + 1)
  dn <- sub("\\|.*", "", colnames(C)); bn <- as.integer(sub(".*\\|", "", colnames(C)))
  M <- sapply(unique(dn), function(d) suppressWarnings(cor(t(C[, dn == d]), bn[dn == d], method = "spearman"))[, 1]); rownames(M) <- rownames(C)
  gene_rho[[n]] <- M; gene_meta[[n]] <- meta(M, n, cat_of)
  # Gene sets: are their genes shifted together (cameraPR, genes ranked by t)?
  st <- setNames(gene_meta[[n]]$t, gene_meta[[n]]$feature); gs <- c(split(SUGAR$gene, SUGAR$family), hall)
  ix <- limma::ids2indices(gs, names(st)); ix <- ix[lengths(ix) >= 4]
  cam <- limma::cameraPR(st, ix, inter.gene.cor = 0.05, sort = FALSE)
  sets[[n]] <- tibble(group = n, set = rownames(cam), type = ifelse(rownames(cam) %in% SUGAR$family, "Sugar pathway", "Hallmark"), genes = cam$NGenes, mean_t = vapply(ix, function(i) mean(st[i]), 0), p = cam$PValue) %>%
    group_by(type) %>% mutate(FDR = p.adjust(p, "BH")) %>% ungroup()
  # D. Other antibodies: correlation after removing load from both sides,
  # within donor and cell type.
  Pm <- sapply(unique(b$donor), function(d) { q <- b %>% filter(donor == d); m <- if (n_distinct(q$celltype) > 1) model.matrix(~ load + celltype, droplevels(q)) else model.matrix(~ load, q)
    r <- function(v) lm.fit(m, v)$residuals; y <- r(rank(q$biotin)); suppressWarnings(cor(apply(t(dsb$dsb[prot, q$cell]), 2, function(v) r(rank(v))), y))[, 1] })
  rownames(Pm) <- prot; prot_rho[[n]] <- Pm; prot_meta[[n]] <- meta(Pm, n, cat_of)
  message(n, ": ", ncol(M), " donors, ", nrow(M), " genes")
}
gene_meta <- bind_rows(gene_meta); prot_meta <- bind_rows(prot_meta); sets <- bind_rows(sets)
write.csv(gene_meta %>% arrange(group, p), file.path(TAB_DIR, "biotin_genes_within_donor.csv"), row.names = FALSE)
write.csv(prot_meta %>% arrange(group, p), file.path(TAB_DIR, "biotin_antibodies_within_donor.csv"), row.names = FALSE)
write.csv(sets %>% arrange(group, type, p), file.path(TAB_DIR, "biotin_gene_sets.csv"), row.names = FALSE)

# --- E. Cancer against normal cells of the same patient and cell type -----
cn_path <- file.path(CACHE_DIR, "copy_number.rds"); cn <- readRDS(cn_path); check_signature(cn$signature, "Copy number (step 06)")
pair <- cells %>% inner_join(cn$cells %>% filter(donor %in% cn$separation$donor[cn$separation$pass], call != "unclear") %>% select(cell, call), by = "cell") %>%
  group_by(donor, celltype, call) %>% filter(n() >= 10) %>% summarise(n = n(), biotin_adj = median(biotin_adj), biotin = median(biotin), .groups = "drop") %>%
  group_by(donor, celltype) %>% filter(n() == 2) %>% ungroup()
if (nrow(pair)) write.csv(pair, file.path(TAB_DIR, "biotin_cancer_vs_normal_same_patient.csv"), row.names = FALSE)

save_rds(list(signature = SIGNATURE, settings = BT, slope = slope, stain = stain, cells = cells %>% select(cell, biotin, biotin_adj), donor = don, tests = tests, sugar = SUGAR,
              gene_rho = gene_rho, gene_meta = gene_meta, protein_rho = prot_rho, protein_meta = prot_meta, sets = sets, pair = pair), file.path(CACHE_DIR, "biotin.rds"))
