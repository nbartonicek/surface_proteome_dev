#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 06.copy_number.R - which donors have cancer and normal cells that can really
# be told apart by copy number, and what follows for those donors.
#
# Why not CopyKAT's calls alone: it is given T, NK and B cells as normal, so in
# many donors its split is lymphoid cells against everything else. Here each
# cell is compared with HEALTHY DONORS' cells of the same cell type.
#
# A. Arm test per donor: are the genes of a chromosome arm shifted against
#    healthy cells of the same type? Healthy donors are tested the same way,
#    each against the other healthy donors, to see what chance looks like.
# B. Per cell: how much better do the donor's altered arms explain the cell
#    than a normal genome? The p-value comes from healthy cells scored with
#    the same arms. A donor passes if CopyKAT's malignant and normal cells
#    are clearly apart on this score.
# C. Subclones: split the altered cells on half of the genes, and accept a
#    split only if the other half of the genes shows it too.
# D. Do a patient's normal cells sit with healthy cells or with the patient's
#    own cancer cells of the same type?
# ---------------------------------------------------------------------------
source("00.config.R")
suppressPackageStartupMessages(library(SeuratObject))
set.seed(CFG$seed)
CN <- list(min_effect = 0.2, max_p = 1e-6,          # arm called altered
           min_auc = 0.9, max_healthy_pos = 0.05,   # donor passes
           cell_p_cancer = 0.001, cell_p_normal = 0.05, min_cells = 25,
           clone_effect = 0.3, clone_p = 1e-5)      # arm difference between two subclones
LYMPH <- c("Naive T", "CD4 Memory T", "CD8 Memory T", "NK", "B", "Pre-B", "Pro-B", "Plasma Cell")

obj <- readRDS(file.path(CACHE_DIR, "rna_all_cells.rds")); check_signature(obj@misc$integration$signature, "The all-cell map (step 02)")
md  <- obj@meta.data %>% mutate(cell = colnames(obj)); emb <- Embeddings(obj, "harmony")[, 1:CFG$n_dims]
X   <- LayerData(obj, assay = "RNA", layer = "counts"); rm(obj); invisible(gc())

# Genes with their chromosome arm (hg38 centromeres, Mb). Left out: genes on
# X/Y, nuisance genes, HLA and histone genes, rarely detected genes, and the
# few genes so abundant that they would dominate an arm.
cen <- c(`1` = 123.4, `2` = 93.9, `3` = 90.9, `4` = 50, `5` = 48.8, `6` = 59.8, `7` = 60.1, `8` = 45.2, `9` = 43, `10` = 39.8, `11` = 53.4, `12` = 35.5,
         `13` = 17.7, `14` = 17.2, `15` = 19, `16` = 36.8, `17` = 25.1, `18` = 18.5, `19` = 26.2, `20` = 28.1, `21` = 12, `22` = 15)
gtf <- file.path(PROJ, "annotation", "refdata-gex-GRCh38-2024-A", "genes", "genes.gtf.gz")
if (!file.exists(gtf)) stop("Missing: ", gtf)
gl <- grep("\tgene\t", readLines(gzfile(gtf)), value = TRUE, fixed = TRUE)
fl <- str_split_fixed(gl, "\t", 9)
g <- tibble(gene = str_match(fl[, 9], 'gene_name "([^"]+)"')[, 2], chr = sub("^chr", "", fl[, 1]), pos = (as.numeric(fl[, 4]) + as.numeric(fl[, 5])) / 2e6) %>%
  filter(chr %in% names(cen), gene %in% rownames(X)) %>% distinct(gene, .keep_all = TRUE) %>% mutate(arm = paste0(chr, ifelse(pos < cen[chr], "p", "q")))
rm(gl, fl)
g <- g %>% filter(!gene %in% nuisance_genes(gene), !grepl("^HLA-|^H[1-4][ABCF]?C?[0-9]|^HIST", gene))
Xg <- X[g$gene, ]; frac <- Matrix::rowSums(Xg) / sum(Xg); ok <- Matrix::rowMeans(Xg > 0) > 0.03 & frac < 0.002; rm(Xg); g <- g[ok, ]
g <- g %>% group_by(arm) %>% filter(n() >= 40) %>% ungroup(); X <- X[g$gene, ]; ARMS <- unique(g$arm); invisible(gc())
message(nrow(g), " genes on ", length(ARMS), " chromosome arms")

# --- A. Arm test on summed counts per donor and cell type -----------------
md$grp <- paste(md$donor, md$celltype, sep = "|"); info <- md %>% count(grp, donor, celltype, category) %>% filter(n >= CN$min_cells)
i  <- md$grp %in% info$grp; f <- factor(md$grp[i], info$grp)
pb <- as.matrix(X[, i] %*% sparse.model.matrix(~ 0 + f)); L <- log2(t(t(pb) / colSums(pb)) * 1e6 + 5)
arm_test <- function(d, lymphoid) {
  own <- which(info$donor == d & (info$celltype %in% LYMPH) == lymphoid); D <- NULL; w <- NULL
  for (j in own) {
    ref <- which(info$celltype == info$celltype[j] & info$category == "Normal" & info$donor != d); if (!length(ref)) next
    x <- L[, j] - rowMeans(L[, ref, drop = FALSE]); D <- cbind(D, pmax(pmin(x - median(x), 2), -2)); w <- c(w, sqrt(info$n[j]))
  }
  if (is.null(D)) return(NULL)
  hi <- rowMeans(L[, own, drop = FALSE]) > log2(25); x <- (drop(D %*% w) / sum(w))[hi]; a <- g$arm[hi]
  map_dfr(ARMS, function(k) {
    y <- x[a == k]; if (length(y) < 25) return(NULL)
    tibble(donor = d, cells = if (lymphoid) "T, NK and B cells" else "all other cells", arm = k, genes = length(y),
           effect = median(y) - median(x[a != k]), p = wilcox.test(y, x[a != k])$p.value)
  })
}
arms <- map_dfr(DONORS, function(d) bind_rows(arm_test(d, FALSE), arm_test(d, TRUE))) %>%
  left_join(donors %>% select(donor, run, category, genotype_group), by = "donor") %>%
  mutate(altered = abs(effect) >= CN$min_effect & p < CN$max_p, arm = factor(arm, ARMS))
write.csv(arms, file.path(TAB_DIR, "cnv_arm_tests.csv"), row.names = FALSE)
message("Donors with an altered arm - healthy: ", n_distinct(arms$donor[arms$altered & arms$category == "Normal"]),
        "; AML: ", n_distinct(arms$donor[arms$altered & arms$category == "AML" & arms$cells == "all other cells"]))

# --- B. Score per cell ----------------------------------------------------
# Counts per arm, and the share each arm has in healthy cells of the same
# type (mean of healthy donors, so one donor does not set it).
arm_sum <- function(genes) {
  a <- factor(g$arm[genes], ARMS); M <- sparse.model.matrix(~ 0 + a)
  out <- t(as.matrix(Matrix::crossprod(M, X[genes, ]))); colnames(out) <- ARMS; out
}
healthy_share <- function(A) {
  p <- t(vapply(split(seq_along(md$cell), md$celltype), function(k) {
    k <- k[md$category[k] == "Normal"]; if (length(k) < CN$min_cells) return(rep(NA_real_, length(ARMS)))
    n <- table(md$donor[k]); s <- rowsum(A[k, , drop = FALSE], md$donor[k]); s <- s[n[rownames(s)] >= CN$min_cells, , drop = FALSE]
    if (!nrow(s)) rep(NA_real_, length(ARMS)) else colMeans(s / rowSums(s))
  }, numeric(length(ARMS)))); colnames(p) <- ARMS; p
}
A <- arm_sum(seq_len(nrow(g))); N <- rowSums(A); P <- healthy_share(A)
E <- P[md$celltype, ] * N; scorable <- !is.na(E[, 1]) & N >= 300
# Log-likelihood ratio (Poisson) of the donor's altered arms against a normal
# genome, divided by its expected noise so deep and shallow cells compare.
cn_score <- function(k, ratio) {
  a <- names(ratio); Ak <- A[k, a, drop = FALSE]; Ek <- E[k, a, drop = FALSE]
  drop(Ak %*% log(ratio) - Ek %*% (ratio - 1)) / sqrt(drop(Ek %*% log(ratio)^2))
}
cand <- arms %>% filter(altered, category == "AML", cells == "all other cells") %>% pull(donor) %>% unique()
healthy <- which(md$category == "Normal" & scorable)
percell <- map_dfr(cand, function(d) {
  a <- arms %>% filter(donor == d, altered, cells == "all other cells"); ratio <- setNames(2^a$effect, a$arm)
  k <- which(md$donor == d & scorable); s <- cn_score(k, ratio); h <- cn_score(healthy, ratio)
  # Null per cell type: centre and spread of healthy cells of that type.
  m0 <- tapply(h, md$celltype[healthy], median); s0 <- tapply(h, md$celltype[healthy], mad)
  z  <- as.numeric((s - m0[md$celltype[k]]) / s0[md$celltype[k]]); zh <- (h - m0[md$celltype[healthy]]) / s0[md$celltype[healthy]]
  tibble(cell = md$cell[k], donor = d, celltype = md$celltype[k], copykat = md$copykat_call[k], z = z, p = pnorm(z, lower.tail = FALSE),
         healthy_pos = mean(zh > qnorm(1 - CN$cell_p_cancer), na.rm = TRUE))
}) %>% mutate(call = case_when(p < CN$cell_p_cancer ~ "cancer", p > CN$cell_p_normal ~ "normal", TRUE ~ "unclear"), lymphoid = celltype %in% LYMPH)

# Separation of CopyKAT's two groups on this score, per donor.
auc <- function(x, y) { r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (as.numeric(length(x)) * length(y)) }
sep <- percell %>% group_by(donor) %>% group_modify(function(d, key) {
  m <- d$z[d$copykat %in% "aneuploid"]; n <- d$z[d$copykat %in% "diploid"]; two <- length(m) >= 20 && length(n) >= 20
  tibble(cells = nrow(d), copykat_malignant = length(m), copykat_normal = length(n), auc = if (two) auc(m, n) else NA_real_,
         p_sep = if (two) wilcox.test(m, n, alternative = "greater")$p.value else NA_real_,
         cancer = sum(d$call == "cancer"), normal = sum(d$call == "normal"), unclear = sum(d$call == "unclear"),
         normal_nonlymphoid = sum(d$call == "normal" & !d$lymphoid), lymphoid_called_cancer = mean(d$call[d$lymphoid] == "cancer"),
         healthy_called_cancer = d$healthy_pos[1])
}) %>% ungroup()
arm_txt <- arms %>% filter(altered, cells == "all other cells") %>% arrange(arm) %>% group_by(donor) %>%
  summarise(altered_arms = paste0(arm, ifelse(effect > 0, "+", "-"), collapse = " "), .groups = "drop")
ck <- md %>% group_by(donor) %>% summarise(copykat_cells = sum(copykat_call %in% c("aneuploid", "diploid")), copykat_pct_malignant = 100 * sum(copykat_call %in% "aneuploid") / max(1, copykat_cells), .groups = "drop")
sep <- donors %>% select(donor, run, category, genotype_group) %>% left_join(ck, by = "donor") %>% left_join(arm_txt, by = "donor") %>% left_join(sep, by = "donor") %>%
  mutate(pass = category == "AML" & !is.na(auc) & auc >= CN$min_auc & healthy_called_cancer <= CN$max_healthy_pos,
         reason = case_when(pass ~ "used", category == "Normal" ~ "healthy donor", is.na(altered_arms) ~ "no arm differs from healthy cells",
                            is.na(auc) ~ "CopyKAT did not give two groups", healthy_called_cancer > CN$max_healthy_pos ~ "healthy cells score as cancer too",
                            TRUE ~ "CopyKAT's groups overlap on this score"))
write.csv(sep, file.path(TAB_DIR, "cnv_separation_per_donor.csv"), row.names = FALSE)
PASS <- sep$donor[sep$pass]; message("Donors that pass: ", paste(PASS, collapse = ", "))

# --- C. Subclones, checked on held-out genes ------------------------------
# Cell states also shift arm totals, so a subclone must pass the gene-level
# test of part A: the genes of a whole arm shifted between two groups of cells
# of the SAME cell type, on the half of the genes not used to form the groups.
half <- ave(seq_len(nrow(g)), g$arm, FUN = function(k) sample(rep_len(1:2, length(k))))
A1 <- arm_sum(which(half == 1)); P1 <- healthy_share(A1)
dev1 <- function(k) { a <- A1[k, ]; e <- P1[md$celltype[k], ] * rowSums(a); (a - e) / sqrt(e) }
held <- which(half == 2); held_arm <- g$arm[held]; XH <- X[held, ]
# Shift of every arm between cell sets k1 and k2, matched by cell type.
pair_test <- function(k1, k2) {
  D <- NULL; w <- NULL
  for (t in intersect(md$celltype[k1], md$celltype[k2])) {
    x1 <- k1[md$celltype[k1] == t]; x2 <- k2[md$celltype[k2] == t]; if (min(length(x1), length(x2)) < CN$min_cells) next
    s1 <- Matrix::rowSums(XH[, x1]); s2 <- Matrix::rowSums(XH[, x2])
    D <- cbind(D, log2(s1 / sum(s1) * 1e6 + 5) - log2(s2 / sum(s2) * 1e6 + 5)); w <- c(w, sqrt(min(length(x1), length(x2))))
  }
  if (is.null(D)) return(NULL)
  x <- drop(pmax(pmin(D, 2), -2) %*% w) / sum(w); s <- Matrix::rowSums(XH[, c(k1, k2)]); hi <- s / sum(s) * 1e6 > 25
  map_dfr(ARMS, function(a) { y <- x[hi & held_arm == a]; if (length(y) < 15) return(NULL)
    z <- x[hi & held_arm != a]; tibble(arm = a, genes = length(y), effect = median(y) - median(z), p = wilcox.test(y, z)$p.value) })
}
differs <- function(r, skip) !is.null(r) && any(abs(r$effect) >= CN$clone_effect & r$p < CN$clone_p & !r$arm %in% skip)
variable_arms <- function(k) {
  Z <- dev1(k)
  # Which arms vary between cells? Compare the cells lowest and highest for an
  # arm on the first half of the genes; test that arm on the second half.
  map_dfr(ARMS, function(a) { q <- quantile(Z[, a], c(1/3, 2/3)); r <- pair_test(k[Z[, a] >= q[2]], k[Z[, a] <= q[1]]); if (is.null(r)) NULL else filter(r, arm == a) })
}
is_variable <- function(v) v$arm[v$effect >= CN$clone_effect / 2 & v$p < CN$clone_p]
# skip: arms that vary between a healthy donor's cells (mostly chromosome 19,
# dense in genes that follow cell activity). They cannot define a subclone.
find_clones <- function(k, vary, skip) {
  Z <- dev1(k); use <- setdiff(is_variable(vary), skip); lab <- rep(1L, length(k))
  if (length(use)) for (K in 2:4) {
    cl <- kmeans(Z[, use, drop = FALSE], K, nstart = 25, iter.max = 100)$cluster; if (min(table(cl)) < max(50, 0.03 * length(k))) next
    if (all(apply(combn(K, 2), 2, function(q) differs(pair_test(k[cl == q[1]], k[cl == q[2]]), skip)))) lab <- cl
  }
  list(lab = match(lab, as.integer(names(sort(table(lab), decreasing = TRUE)))), vary = vary, use = use)
}
idx <- setNames(seq_along(md$cell), md$cell); clones <- list(); clone_arms <- list(); vary <- list()
# Control: the same search in healthy donors' cells must find one group. The
# arms to skip come from the OTHER healthy donors, so the control stays fair.
hk <- lapply(setNames(nm = donors$donor[donors$category == "Normal"]), function(d) which(md$donor == d & scorable & !md$celltype %in% LYMPH)); hk <- hk[lengths(hk) >= 200]
hv <- lapply(hk, variable_arms); skip_all <- unique(unlist(lapply(hv, is_variable))); message("Arms variable in healthy donors, skipped: ", paste(skip_all, collapse = " "))
clone_control <- map_dfr(names(hk), function(d) {
  r <- find_clones(hk[[d]], hv[[d]], unique(unlist(lapply(hv[names(hv) != d], is_variable)))); vary[[d]] <<- mutate(hv[[d]], donor = d, .before = 1)
  message("control ", d, ": ", max(r$lab), " group(s) in ", length(hk[[d]]), " cells; arms used: ", paste(r$use, collapse = " ")); tibble(donor = d, cells = length(hk[[d]]), groups = max(r$lab)) })
for (d in PASS) {
  k <- idx[percell$cell[percell$donor == d & percell$call == "cancer"]]; if (length(k) < 200) next
  v <- variable_arms(k); r <- find_clones(k, v, skip_all); lab <- r$lab; vary[[d]] <- mutate(v, donor = d, .before = 1)
  clones[[d]] <- tibble(cell = md$cell[k], donor = d, celltype = md$celltype[k], clone = paste0("C", lab))
  # Gene-level arm shift of each subclone against healthy cells (part A's
  # test would mix cell types, so subclones are compared with each other).
  if (max(lab) > 1) clone_arms[[d]] <- map_dfr(seq_len(max(lab)), function(c1) mutate(pair_test(k[lab == c1], k[lab != c1]), donor = d, clone = paste0("C", c1), n = sum(lab == c1), .before = 1))
  message(d, ": ", max(lab), " subclone(s), cells ", paste(table(lab), collapse = "/"), "; variable arms: ", paste(r$use, collapse = " "))
}
vary <- bind_rows(vary); write.csv(vary, file.path(TAB_DIR, "cnv_variable_arms.csv"), row.names = FALSE)

# --- D. Where do a patient's normal cells sit? ----------------------------
# Per donor and cell type: equal numbers of healthy cells and of the patient's
# own cancer cells; share of healthy cells among the 15 nearest. Shown for
# the patient's normal cells and, as control, for cancer cells left out of the
# reference. 0.5 = no preference.
neigh <- map_dfr(PASS, function(d) map_dfr(sort(unique(md$celltype)), function(t) {
  pc <- percell %>% filter(donor == d, celltype == t); nor <- pc$cell[pc$call == "normal"]; can <- sample(pc$cell[pc$call == "cancer"])
  hea <- md$cell[md$category == "Normal" & md$celltype == t]
  if (length(nor) < 10 || length(can) < 40 || length(hea) < 20) return(NULL)
  ctl <- head(can, min(200, length(can) %/% 3)); can <- setdiff(can, ctl)
  # At most 150 cells per healthy donor, so one donor does not stand for all.
  hea <- unlist(lapply(split(hea, md$donor[idx[hea]]), function(x) sample(x, min(length(x), 150))))
  m <- min(length(can), length(hea), 600); ref <- c(sample(hea, m), sample(can, m)); is_h <- rep(c(TRUE, FALSE), each = m)
  share <- function(q) rowMeans(matrix(is_h[RANN::nn2(emb[idx[ref], ], emb[idx[q], , drop = FALSE], k = min(15, m))$nn.idx], length(q)))
  bind_rows(tibble(cell = nor, query = "normal cells"), tibble(cell = ctl, query = "cancer cells (control)")) %>% mutate(donor = d, celltype = t, healthy_share = share(cell), n_ref = m)
}))
if (nrow(neigh)) write.csv(neigh %>% group_by(donor, celltype, query) %>% summarise(n = n(), n_ref = first(n_ref), healthy_share = mean(healthy_share), .groups = "drop"),
                           file.path(TAB_DIR, "cnv_normal_cell_neighbours.csv"), row.names = FALSE)

save_rds(list(signature = SIGNATURE, settings = CN, arms = arms, arm_order = ARMS, separation = sep, cells = percell, clones = bind_rows(clones), clone_arms = bind_rows(clone_arms), clone_control = clone_control, skipped_arms = skip_all, variable_arms = vary, neighbours = neigh),
         file.path(CACHE_DIR, "copy_number.rds"))
