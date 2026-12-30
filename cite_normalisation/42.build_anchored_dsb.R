#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 42.build_anchored_dsb.R
#
# Rebuilds the reference-anchored rescaling of the per-run DSB values, fixing
# the three weaknesses of the first attempt (report 36):
#
#   1. ANCHOR SET. The first version anchored on six lymphoid/erythroid
#      populations, which were only ever meant as a diagnostic for detecting
#      residual batch. Because none of them expresses a myeloid or progenitor
#      antigen, 119 of 185 proteins had no identifiable gain - including every
#      AML target (CD33, CD34, c-Kit, CD123, CLEC12A). All 14 broad
#      populations present in all six runs are used here instead.
#
#   2. PER-POPULATION TRANSFORMATION. The first version fitted one offset and
#      gain per run and applied it to every cell type. CytoNorm (Van Gassen
#      2020) fits a transformation per cluster precisely because staining can
#      differ by population. The "celltype" variant below does the same, using
#      within-population quantiles as the regression points.
#
#   3. HONEST EVALUATION. Measuring the run effect on the populations used to
#      fit the correction is circular. Every variant is therefore evaluated on
#      HELD-OUT populations that took no part in its fit.
#
# Writes: cell-level matrices, the coefficients, and a benchmark table.
# The method remains unpublished and is provided as a benchmarked option, not
# as the recommended route - see reports 36-38.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr); library(Matrix)
})
set.seed(1234)
setwd("/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen/scripts/cite_normalisation")

DSB_CACHE <- "../../results/DSB_normalisation/cache"
OUT_DIR   <- "../../results/anchored_dsb"
dir.create(file.path(OUT_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)
RUNS <- paste0("LK", 1:6)
EXCLUDE <- c("HBDN498-TP53", "normal-CD34-01", "MOLM13")
MIN_CELLS <- 20          # a population contributes to a run's fit from this many cells
GAIN_MIN <- 0.2; GAIN_MAX <- 5
SPAN_MIN <- 1            # anchor points must span this many DSB units to fit a gain

message("Loading per-run DSB and metadata ...")
slim <- lapply(RUNS, function(r) readRDS(file.path(DSB_CACHE, paste0("slim_", r, ".rds"))))
md  <- bind_rows(lapply(slim, `[[`, "md"))
dsb <- do.call(cbind, lapply(slim, `[[`, "dsb")); rm(slim); gc(verbose = FALSE)
colnames(dsb) <- md$cell
md <- md %>% filter(!sample_name %in% EXCLUDE, !is.na(predicted_CellType_Broad)) %>%
  transmute(cell, donor = sample_name, run = factor(run, levels = RUNS), celltype = predicted_CellType_Broad)
dsb <- dsb[, md$cell]
isotypes <- grep("^(Mouse|Rat|Armenian-Hamster)-Ig", rownames(dsb), value = TRUE)

# Populations usable as anchors: present with enough cells in every run.
pop_ok <- md %>% count(run, celltype) %>% filter(n >= MIN_CELLS) %>%
  count(celltype) %>% filter(n == length(RUNS)) %>% pull(celltype)
# The blast compartments are malignant in AML donors, so "mature" excludes
# them: including them assumes leukaemic stem cells are equivalent between
# patients, which is the biology under study.
BLAST <- c("HSC MPP", "LMPP", "Early GMP", "Late GMP", "MEP", "Cycling Progenitor")
ANCHOR_SETS <- list(
  ref6     = intersect(c("CD4 Memory T","CD8 Memory T","Naive T","NK","B","Late Erythroid"), pop_ok),
  mature   = setdiff(pop_ok, BLAST),
  all_pops = pop_ok
)
message("Populations in all runs: ", length(pop_ok),
        " | mature: ", length(ANCHOR_SETS$mature), " | ref6: ", length(ANCHOR_SETS$ref6))

# --- helper: population means per run x protein -----------------------------
pop_means <- function(cells, pops) {
  k <- cells %>% filter(celltype %in% pops) %>% mutate(key = paste(run, celltype, sep = "||"))
  m <- vapply(split(k$cell, k$key), function(cs) rowMeans(dsb[, cs, drop = FALSE]), numeric(nrow(dsb)))
  rc <- do.call(rbind, strsplit(colnames(m), "||", fixed = TRUE))
  list(mat = m, run = rc[, 1], ct = rc[, 2])
}

# --- variant 1 and 2: one (a, b) per run x protein, fitted on population means
fit_global <- function(pops, label) {
  pm <- pop_means(md, pops)
  target <- vapply(split(seq_len(ncol(pm$mat)), pm$ct), function(i) rowMeans(pm$mat[, i, drop = FALSE]), numeric(nrow(dsb)))
  map_dfr(RUNS, function(r) {
    j <- which(pm$run == r)
    map_dfr(rownames(dsb), function(p) {
      x <- target[p, pm$ct[j]]; y <- pm$mat[p, j]
      if (diff(range(x)) >= SPAN_MIN) {
        b <- min(max(coef(lm(y ~ x))[2], GAIN_MIN), GAIN_MAX)
        tibble(variant = label, run = r, protein = p, celltype = NA_character_,
               a = unname(mean(y) - b * mean(x)), b = unname(b), mode = "offset+gain", span = diff(range(x)))
      } else {
        tibble(variant = label, run = r, protein = p, celltype = NA_character_,
               a = mean(y) - mean(x), b = 1, mode = "offset only", span = diff(range(x)))
      }
    })
  })
}

# --- variant 3: per population, using within-population quantiles ------------
# CytoNorm's design without a control sample: the regression points are the
# deciles of that population in that run, against the across-run average
# deciles of the same population, so each population gets its own transform.
fit_celltype <- function(pops, label) {
  qs <- seq(0.1, 0.9, by = 0.1)
  qmat <- function(cs) matrixStats::rowQuantiles(dsb[, cs, drop = FALSE], probs = qs)
  k <- md %>% filter(celltype %in% pops) %>% mutate(key = paste(run, celltype, sep = "||"))
  Q <- lapply(split(k$cell, k$key), qmat)              # each: proteins x 9 quantiles
  rc <- do.call(rbind, strsplit(names(Q), "||", fixed = TRUE))
  tgt <- lapply(unique(rc[, 2]), function(ct) Reduce(`+`, Q[rc[, 2] == ct]) / sum(rc[, 2] == ct))
  names(tgt) <- unique(rc[, 2])
  map_dfr(seq_along(Q), function(i) {
    r <- rc[i, 1]; ct <- rc[i, 2]; y_all <- Q[[i]]; x_all <- tgt[[ct]]
    map_dfr(rownames(dsb), function(p) {
      x <- x_all[p, ]; y <- y_all[p, ]
      if (diff(range(x)) >= 0.5) {
        b <- min(max(coef(lm(y ~ x))[2], GAIN_MIN), GAIN_MAX)
        tibble(variant = label, run = r, protein = p, celltype = ct,
               a = unname(mean(y) - b * mean(x)), b = unname(b), mode = "offset+gain", span = diff(range(x)))
      } else {
        tibble(variant = label, run = r, protein = p, celltype = ct,
               a = mean(y) - mean(x), b = 1, mode = "offset only", span = diff(range(x)))
      }
    })
  })
}

message("Fitting variants ...")
coefs <- bind_rows(
  fit_global(ANCHOR_SETS$ref6,     "ref6_global"),
  fit_global(ANCHOR_SETS$mature,   "mature_global"),
  fit_global(ANCHOR_SETS$all_pops, "allpops_global"),
  fit_celltype(ANCHOR_SETS$mature, "mature_percelltype")
)
write.csv(coefs, file.path(OUT_DIR, "tables", "anchor_coefficients_all_variants.csv"), row.names = FALSE)

# --- apply ------------------------------------------------------------------
apply_global <- function(cf) {
  out <- dsb
  for (r in RUNS) {
    c1 <- cf %>% filter(run == r) %>% arrange(match(protein, rownames(dsb)))
    j <- which(md$run == r); out[, j] <- (dsb[, j, drop = FALSE] - c1$a) / c1$b
  }
  out
}
apply_celltype <- function(cf) {
  out <- dsb                       # populations without a fit keep their DSB value
  for (r in RUNS) for (ct in unique(cf$celltype)) {
    j <- which(md$run == r & md$celltype == ct); if (!length(j)) next
    c1 <- cf %>% filter(run == r, celltype == ct) %>% arrange(match(protein, rownames(dsb)))
    if (nrow(c1) != nrow(dsb)) next
    out[, j] <- (dsb[, j, drop = FALSE] - c1$a) / c1$b
  }
  out
}
mats <- list(
  plain_dsb          = dsb,
  ref6_global        = apply_global(coefs %>% filter(variant == "ref6_global")),
  mature_global      = apply_global(coefs %>% filter(variant == "mature_global")),
  allpops_global     = apply_global(coefs %>% filter(variant == "allpops_global")),
  mature_percelltype = apply_celltype(coefs %>% filter(variant == "mature_percelltype"))
)

# --- benchmark on HELD-OUT populations --------------------------------------
# Each variant is scored on populations that took no part in its own fit, so
# the comparison is not circular. The blast compartments are held out from
# every variant that was fitted on mature populations.
heldout <- list(ref6_global = setdiff(pop_ok, ANCHOR_SETS$ref6),
                mature_global = intersect(BLAST, pop_ok),
                allpops_global = character(0),            # nothing is held out - flagged below
                mature_percelltype = intersect(BLAST, pop_ok),
                plain_dsb = pop_ok)
run_var <- function(M, pops) {
  k <- md %>% filter(celltype %in% pops) %>% mutate(key = paste(donor, celltype, sep = "||")) %>%
    group_by(key, run, celltype) %>% filter(n() >= MIN_CELLS) %>% summarise(cells = list(cell), .groups = "drop")
  if (nrow(k) < 10) return(NA_real_)
  med <- vapply(k$cells, function(cs) matrixStats::rowMedians(M[, cs, drop = FALSE]), numeric(nrow(M)))
  prots <- setdiff(rownames(M), isotypes)
  v <- vapply(prots, function(p) {
    d <- tibble(value = med[p, ], run = k$run, celltype = k$celltype)
    if (n_distinct(d$run) < 3) return(NA_real_)
    a <- anova(lm(value ~ celltype + run, data = d)); ss <- setNames(a[["Sum Sq"]], rownames(a))
    unname(ss["run"] / sum(ss))
  }, numeric(1))
  median(v, na.rm = TRUE)
}
bench <- map_dfr(names(mats), function(v) {
  ho <- heldout[[v]]
  tibble(variant = v,
         n_anchor_pops = if (v == "plain_dsb") 0L else length(switch(v, ref6_global = ANCHOR_SETS$ref6,
                           mature_global = , mature_percelltype = ANCHOR_SETS$mature, allpops_global = ANCHOR_SETS$all_pops)),
         gains_fitted = if (v == "plain_dsb") NA_integer_ else
           coefs %>% filter(variant == v, mode == "offset+gain") %>% distinct(protein) %>% nrow(),
         run_var_fitted_pops = run_var(mats[[v]], if (v == "plain_dsb") pop_ok else switch(v,
             ref6_global = ANCHOR_SETS$ref6, mature_global = , mature_percelltype = ANCHOR_SETS$mature,
             allpops_global = ANCHOR_SETS$all_pops)),
         run_var_heldout_pops = if (length(ho)) run_var(mats[[v]], ho) else NA_real_)
})
print(as.data.frame(bench))
write.csv(bench, file.path(OUT_DIR, "tables", "anchor_variant_benchmark.csv"), row.names = FALSE)

message("Saving matrices ...")
saveRDS(list(cells = md, variants = mats[setdiff(names(mats), "plain_dsb")],
             coefficients = coefs, anchor_sets = ANCHOR_SETS, benchmark = bench,
             note = paste("Reference-anchored rescaling of per-run DSB. Unpublished method,",
                          "benchmarked option only; see reports 36-38 for the recommended route.")),
        file.path(OUT_DIR, "anchored_dsb_matrices.rds"))
message("Done -> ", normalizePath(OUT_DIR))
