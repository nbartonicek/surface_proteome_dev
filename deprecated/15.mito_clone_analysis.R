#!/usr/bin/env Rscript

# Consolidated mitochondrial clone-calling + cross-method comparison.
#
# Replaces 15.mgatk.R / 15.mgatk.sh / 15a.mgatk_longread.sh /
# 15b.mitoclone2_calling.R / 15b.mitoclone2_calling.sh /
# 15c.mgatk_merged_clones.R / 15d.mitoclone2_merged_calling.R /
# 15e.mgatk_to_signac.R (moved to scripts/deprecated/) - all their logic is
# folded in below as callable functions, unchanged from their verified
# forms, just re-wired to run PER DONOR instead of per pooled GEM well.
#
# *** Why this rewrite happened ***
# Every earlier version of this pipeline ran mgatk/mitoClone2 on the WHOLE
# pooled GEM well (e.g. all 4 donors multiplexed into "LK2-GEX" together),
# then k-means/hierarchical-clustered the pooled cells into "clones". This
# was checked directly against real output: of 978 SR mitoClone2 cells that
# survived filtering, 100% belonged to a single donor (HBDN498-TP53) - the
# other 3 donors were silently dropped. Root cause: different donors have
# different GERMLINE mtDNA backgrounds (private inherited variants), so
# mutationCallsFromExclusionlist()'s pooled-population allele-frequency
# filtering treats a donor-private-but-universal-within-that-donor variant
# as "informative", which swamps any real subclonal signal and effectively
# just re-discovers donor identity (already known from vireo/HTO demux) -
# or, as seen here, just picks one donor's cells and drops everyone else.
# Numbat and CopyKAT already avoid this (both are run per-donor:
# results_nf/<run>/09_copykat/<donor>/, 09c_numbat_run/<sample>_<donor>/) -
# mgatk/mitoClone2 were the outliers. This script brings them in line.
#
# *** How per-donor scoping works without re-extracting BAMs ***
# mgatk's `-b/--barcodes` flag and mitoClone2's own samtools whitelist-filter
# step both already accept an arbitrary barcode list - neither needs a
# separate BAM per donor. So the existing whole-well *.mt.bam (already
# extracted once per modality) is reused unchanged for every donor; only the
# BARCODE FILE changes per donor. Per-donor barcode lists already exist as
# a standard pipeline output (results_nf/<run>/numbat/barcodes_by_sample_name/
# barcodes/<donor>_barcodes.tsv, confirmed present for every run checked),
# so donor cell membership is read from there rather than re-derived.
#
# *** Usage ***
#   Rscript 15.mito_clone_analysis.R <run_id> [sr_sample] [results_dir] [exclude_donors_csv]
# Example:
#   Rscript 15.mito_clone_analysis.R 260528_VH01624_464_222K7VKNX LK2-GEX

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(ggalluvial)
  library(mitoClone2)
  library(Signac)
})

# =================================================================
# Section 1: generic barcode / matrix helpers (from 15.mgatk.R, unchanged)
# =================================================================

extract_10x <- function(x) {
  x <- as.character(x)
  bc <- stringr::str_extract(x, "[ACGT]{16}(-[0-9]+)?")
  bc[is.na(bc)] <- x[is.na(bc)]
  bc
}

add_dash_one <- function(x) {
  x <- as.character(x)
  ifelse(grepl("-[0-9]+$", x), x, paste0(x, "-1"))
}

# Writes a suffix-stripped copy of a "-1"-suffixed (CellRanger-convention)
# barcode file, for use against long-read BAMs - confirmed directly that
# the FLAMES/minimap2 long-read BAMs' CB tags carry no GEM-well suffix at
# all (0 of 7367 whitelist barcodes matched any CB tag sampled from the
# real BAM before this fix), unlike the short-read CellRanger BAM.
strip_barcode_suffix <- function(barcodes_in, barcodes_out) {
  bc <- readLines(barcodes_in)
  writeLines(sub("-1$", "", bc), barcodes_out)
  invisible(barcodes_out)
}

# =================================================================
# Section 2: mgatk CLI invocation (replaces 15.mgatk.sh / 15a.mgatk_longread.sh)
# =================================================================

# mt_bam:    whole-well (not donor-subsetted) *.mt.bam - already extracted
#            once per modality; mgatk's own -b filters to the barcode list
# barcodes:  donor-specific barcode file (SR: "-1" suffix; LR: stripped)
# out_dir:   per-donor, per-modality mgatk output dir
# is_longread: loosens --NMmax/--NHmax (defaults 4/1, tuned for near-perfect
#            Illumina reads) - confirmed against the real long-read BAM:
#            median NM is 5 (already above the default cutoff), only 42% of
#            reads pass at NM<=4 vs 99.6% at NM<=100; separately, 0 of 200k
#            sampled long-read alignments carry an NH tag at all, unlike the
#            short-read BAM, so --NHmax is raised too (unverified whether
#            this alone fixes a missing-tag case, but low-risk to try)
run_mgatk_tenx <- function(mt_bam, barcodes, out_dir, sample,
                            ncores = 8, is_longread = FALSE) {

  stopifnot(file.exists(mt_bam), file.exists(barcodes))

  # mgatk's internal Snakemake workflow triggers rules off output-file
  # existence, not correctness - if out_dir already has files in it (e.g.
  # from a previous attempt made before a fix), it silently reuses them
  # instead of regenerating. Hit this trap twice already. Always start clean.
  if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE)

  nmax <- if (is_longread) 100 else 4
  hmax <- if (is_longread) 100 else 1

  cmd <- sprintf(
    "mgatk tenx -i %s -o %s -n %s -c %d -b %s --barcode-tag CB --umi-barcode UB --NMmax %d --NHmax %d",
    shQuote(mt_bam), shQuote(out_dir), shQuote(sample), ncores, shQuote(barcodes), nmax, hmax
  )
  message("Running: ", cmd)
  status <- system(cmd)

  final_dir <- file.path(out_dir, "final")
  depth_file <- list.files(final_dir, pattern = "\\.depthTable\\.txt$", full.names = TRUE)

  if (status != 0 || length(depth_file) != 1) {
    warning("mgatk tenx did not produce the expected output for ", sample, " in ", out_dir)
    return(NA_character_)
  }

  final_dir
}

# =================================================================
# Section 3: mgatk output -> consolidated R object (from 15e.mgatk_to_signac.R)
# =================================================================

mgatk_to_signac <- function(mgatk_final_dir) {
  depth_files <- list.files(mgatk_final_dir, pattern = "\\.depthTable\\.txt$", full.names = FALSE)
  if (length(depth_files) != 1) {
    warning("Expected exactly one *.depthTable.txt in ", mgatk_final_dir, ", found ", length(depth_files))
    return(NA_character_)
  }
  sample_prefix <- sub("\\.depthTable\\.txt$", "", depth_files)
  out_path <- file.path(mgatk_final_dir, paste0(sample_prefix, ".signac.rds"))

  if (file.exists(out_path)) return(out_path)

  mgatk_obj <- tryCatch(ReadMGATK(dir = mgatk_final_dir), error = function(e) {
    warning("ReadMGATK() failed for ", mgatk_final_dir, ": ", conditionMessage(e))
    NULL
  })
  if (is.null(mgatk_obj) || !all(c("counts", "depth") %in% names(mgatk_obj))) return(NA_character_)

  saveRDS(mgatk_obj, out_path)
  out_path
}

# =================================================================
# Section 4: mgatk clone calling (from 15.mgatk.R, unchanged)
# =================================================================

load_mgatk_matrix <- function(mgatk_rds) {
  stopifnot(file.exists(mgatk_rds))
  mgatk_obj <- readRDS(mgatk_rds)

  if (!all(c("counts", "depth") %in% names(mgatk_obj))) {
    stop("mgatk_obj must contain counts and depth: ", mgatk_rds)
  }

  mgatk_depth <- mgatk_obj$depth %>%
    as.data.frame() %>%
    rownames_to_column("mgatk_depth_row") %>%
    mutate(
      barcode = add_dash_one(extract_10x(sample)),
      mgatk_mt_depth = as.numeric(depth)
    )

  mt_counts <- mgatk_obj$counts

  if (ncol(mt_counts) != nrow(mgatk_depth)) {
    stop("ncol(mgatk_obj$counts) does not equal nrow(mgatk_obj$depth) in ", mgatk_rds)
  }

  colnames(mt_counts) <- mgatk_depth$barcode

  list(
    counts = mt_counts,
    depth  = setNames(mgatk_depth$mgatk_mt_depth, mgatk_depth$barcode)
  )
}

cluster_mgatk_counts <- function(mt_counts, mt_depth,
                                  n_clones = 4, min_frac = 0.01, max_frac = 0.80,
                                  seed = 1, label = "mgatk") {

  variant_detected_fraction <- Matrix::rowMeans(mt_counts > 0)
  keep_variants <- which(variant_detected_fraction >= min_frac & variant_detected_fraction <= max_frac)
  mt_counts_filt <- mt_counts[keep_variants, , drop = FALSE]

  message(label, ": informative mt variants retained: ", nrow(mt_counts_filt))
  if (nrow(mt_counts_filt) < 2) {
    warning("Too few informative mt variants retained for ", label)
    return(NULL)
  }

  mt_binary <- as.matrix(t(mt_counts_filt > 0))
  set.seed(seed)
  n_clones_use <- min(n_clones, nrow(mt_binary))
  km <- kmeans(mt_binary, centers = n_clones_use, nstart = 50)

  data.frame(
    cell           = sub("-1$", "", rownames(mt_binary)),
    mgatk_clone    = paste0("mgatk_clone_", km$cluster),
    mgatk_mt_depth = mt_depth[rownames(mt_binary)],
    row.names      = NULL
  )
}

call_mgatk_clones <- function(mgatk_rds, n_clones = 4, min_frac = 0.01, max_frac = 0.80, seed = 1) {
  m <- load_mgatk_matrix(mgatk_rds)
  cluster_mgatk_counts(m$counts, m$depth, n_clones, min_frac, max_frac, seed, label = basename(mgatk_rds))
}

call_mgatk_clones_merged <- function(sr_rds, lr_rds, n_clones = 4, min_frac = 0.01, max_frac = 0.80, seed = 1) {
  sr <- load_mgatk_matrix(sr_rds)
  lr <- load_mgatk_matrix(lr_rds)

  shared_cells <- intersect(colnames(sr$counts), colnames(lr$counts))
  message("Cells shared between SR and LR mgatk runs: ", length(shared_cells))
  if (length(shared_cells) == 0) {
    warning("No cells shared between the SR and LR mgatk outputs for this donor")
    return(NULL)
  }

  all_variants <- union(rownames(sr$counts), rownames(lr$counts))
  align_to <- function(m, variants, cells) {
    out <- Matrix::Matrix(0, nrow = length(variants), ncol = length(cells), sparse = TRUE,
                           dimnames = list(variants, cells))
    shared_variants <- intersect(rownames(m), variants)
    out[shared_variants, cells] <- m[shared_variants, cells, drop = FALSE]
    out
  }

  sr_aligned <- align_to(sr$counts, all_variants, shared_cells)
  lr_aligned <- align_to(lr$counts, all_variants, shared_cells)
  merged_counts <- sr_aligned + lr_aligned
  merged_depth  <- sr$depth[shared_cells] + lr$depth[shared_cells]

  cluster_mgatk_counts(merged_counts, merged_depth, n_clones, min_frac, max_frac, seed, label = "merged SR+LR")
}

# =================================================================
# Section 5: mitoClone2 clone calling (from 15b.mitoclone2_calling.R,
# refactored from a script into a callable function - same verified logic)
# =================================================================

call_mitoclone2_clones <- function(mt_bam, barcodes, out_dir, sample, n_clones = 4, ncores = 8) {

  stopifnot(file.exists(mt_bam), file.exists(barcodes))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (Sys.which("samtools") == "") stop("samtools not found on PATH")

  # bam2R_10x() has no barcode-whitelist filter of its own beyond
  # min_reads_per_barcode, and builds a full-length mtDNA matrix per
  # barcode it sees - without pre-filtering to the (now donor-specific)
  # whitelist it processes every droplet with enough reads, which OOM-
  # killed the process on the pooled well. Pre-filter first.
  filtered_bam <- file.path(out_dir, paste0(sample, ".mt.whitelisted.bam"))
  if (!file.exists(filtered_bam)) {
    filter_cmd <- sprintf(
      "samtools view -@ %d -b -D CB:%s %s > %s && samtools index -@ %d %s",
      ncores, shQuote(barcodes), shQuote(mt_bam), shQuote(filtered_bam), ncores, shQuote(filtered_bam)
    )
    status <- system(filter_cmd)
    if (status != 0 || !file.exists(filtered_bam)) {
      warning("BAM whitelist filtering failed for ", sample)
      return(NULL)
    }
  }

  baseCounts <- bam2R_10x(file = filtered_bam, sites = "chrM:1-16569", ncores = ncores)
  message(sample, ": cells with mitochondrial coverage: ", length(baseCounts))
  saveRDS(baseCounts, file.path(out_dir, paste0(sample, ".baseCounts.rds")))

  if (length(baseCounts) < 10) {
    warning("Too few cells with mt coverage for ", sample, " to cluster meaningfully")
    return(NULL)
  }

  mutCalls <- mutationCallsFromExclusionlist(
    baseCounts, min.af = 0.05, min.num.samples = 5,
    universal.var.cells = 0.5 * length(baseCounts), binarize = 0.1
  )
  saveRDS(mutCalls, file.path(out_dir, paste0(sample, ".mutCalls.rds")))

  pdf(file.path(out_dir, paste0(sample, ".mitoclone2_heatmap.pdf")), width = 8, height = 10)
  clustered <- tryCatch(
    quick_cluster(mutCalls, binarize = TRUE, drop_empty = TRUE,
                  clustering.method = "ward.D2", show_colnames = FALSE, fontsize_row = 7),
    error = function(e) { warning("quick_cluster() failed for ", sample, ": ", conditionMessage(e)); NULL }
  )
  dev.off()
  if (is.null(clustered)) return(NULL)

  saveRDS(clustered, file.path(out_dir, paste0(sample, ".clustered.rds")))

  # quick_cluster()'s object is pheatmap-style with variants on rows, cells
  # on columns - confirmed from real output (an earlier version of this
  # logic cut $tree_row and silently produced a "clone" table keyed by
  # mtDNA variant id, e.g. "X1941.G.A", instead of cell barcode). Cut
  # $tree_col to get per-cell labels.
  if (is.null(clustered$tree_col)) {
    warning("quick_cluster() output for ", sample, " had no $tree_col - inspect structure before trusting output")
    return(NULL)
  }
  clone_labels <- cutree(clustered$tree_col, k = min(n_clones, length(clustered$tree_col$order)))

  clone_df <- data.frame(
    cell  = sub("-1$", "", names(clone_labels)),
    clone = paste0("mitoclone2_", clone_labels),
    row.names = NULL
  )

  write_csv(clone_df, file.path(out_dir, paste0(sample, ".mitoclone2_clones.csv")))
  message("Clone sizes:"); print(table(clone_df$clone))
  clone_df
}

# Merged SR+LR mitoClone2 (from 15d.mitoclone2_merged_calling.R)
call_mitoclone2_clones_merged <- function(sr_basecounts_rds, lr_basecounts_rds, out_dir, sample, n_clones = 4) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sr_counts <- readRDS(sr_basecounts_rds)
  lr_counts <- readRDS(lr_basecounts_rds)

  norm_bc <- function(x) sub("-1$", "", x)
  names(sr_counts) <- norm_bc(names(sr_counts))
  names(lr_counts) <- norm_bc(names(lr_counts))

  shared_barcodes <- intersect(names(sr_counts), names(lr_counts))
  message("Cells shared between SR and LR mitoClone2 base counts: ", length(shared_barcodes))
  if (length(shared_barcodes) == 0) {
    warning("No cells shared between SR and LR baseCounts for ", sample)
    return(NULL)
  }

  merged_counts <- lapply(shared_barcodes, function(bc) {
    sr_mat <- sr_counts[[bc]]; lr_mat <- lr_counts[[bc]]
    if (!identical(dim(sr_mat), dim(lr_mat)) || !identical(colnames(sr_mat), colnames(lr_mat))) {
      stop("SR/LR base-count matrices for cell ", bc, " have mismatched dimensions")
    }
    sr_mat + lr_mat
  })
  names(merged_counts) <- shared_barcodes

  mutCalls <- mutationCallsFromExclusionlist(
    merged_counts, min.af = 0.05, min.num.samples = 5,
    universal.var.cells = 0.5 * length(merged_counts), binarize = 0.1
  )

  pdf(file.path(out_dir, paste0(sample, ".merged_mitoclone2_heatmap.pdf")), width = 8, height = 10)
  clustered <- tryCatch(
    quick_cluster(mutCalls, binarize = TRUE, drop_empty = TRUE,
                  clustering.method = "ward.D2", show_colnames = FALSE, fontsize_row = 7),
    error = function(e) { warning("quick_cluster() failed for merged ", sample, ": ", conditionMessage(e)); NULL }
  )
  dev.off()
  if (is.null(clustered) || is.null(clustered$tree_col)) return(NULL)

  clone_labels <- cutree(clustered$tree_col, k = min(n_clones, length(clustered$tree_col$order)))
  clone_df <- data.frame(
    cell  = sub("-1$", "", names(clone_labels)),
    clone = paste0("mitoclone2_merged_", clone_labels),
    row.names = NULL
  )
  write_csv(clone_df, file.path(out_dir, paste0(sample, ".mitoclone2_merged_clones.csv")))
  clone_df
}

# =================================================================
# Section 6: cross-method comparison (ARI + alluvial, from
# 20a.compare_all_clone_methods.R, unchanged)
# =================================================================

adjusted_rand_index <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]; y <- y[keep]
  if (length(x) < 2) return(NA_real_)
  tab <- table(x, y)
  n <- sum(tab)
  a <- sum(choose(rowSums(tab), 2)); b <- sum(choose(colSums(tab), 2)); c_sum <- sum(choose(tab, 2))
  expected <- a * b / choose(n, 2); max_index <- (a + b) / 2
  if (max_index == expected) return(NA_real_)
  (c_sum - expected) / (max_index - expected)
}

build_method_wide_table <- function(donor_cells, method_tables) {
  base <- tibble(cell = donor_cells)
  for (nm in names(method_tables)) {
    tbl <- method_tables[[nm]]
    if (is.null(tbl)) next
    value_col <- setdiff(names(tbl), "cell")[1]
    tbl_sub <- tbl %>% filter(cell %in% donor_cells) %>% dplyr::select(cell, !!nm := all_of(value_col))
    base <- base %>% left_join(tbl_sub, by = "cell")
  }
  base
}

pairwise_ari_table <- function(wide_tbl, method_cols) {
  present <- method_cols[method_cols %in% names(wide_tbl)]
  if (length(present) < 2) return(tibble())
  combn(present, 2, simplify = FALSE) %>%
    map_dfr(function(pair) {
      x <- wide_tbl[[pair[1]]]; y <- wide_tbl[[pair[2]]]
      tibble(method_1 = pair[1], method_2 = pair[2],
             n_cells_compared = sum(!is.na(x) & !is.na(y)), ari = adjusted_rand_index(x, y))
    })
}

plot_alluvial <- function(wide_tbl, col1, col2, title, out_path) {
  if (!all(c(col1, col2) %in% names(wide_tbl))) return(invisible(NULL))
  d <- wide_tbl %>%
    filter(!is.na(.data[[col1]]), !is.na(.data[[col2]])) %>%
    mutate(across(all_of(c(col1, col2)), as.character)) %>%
    count(.data[[col1]], .data[[col2]], name = "count")
  if (nrow(d) == 0) return(invisible(NULL))
  names(d)[1:2] <- c("a", "b")
  p <- ggplot(d, aes(y = count, axis1 = a, axis2 = b)) +
    geom_alluvium(aes(fill = a), width = 1/6, alpha = 0.7) +
    geom_stratum(width = 1/6, fill = "grey90", color = "grey50") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_x_discrete(limits = c(col1, col2), expand = c(0.15, 0.05)) +
    scale_fill_brewer(palette = "Set3") +
    theme_bw(base_size = 12) + theme(legend.position = "none") +
    labs(title = title, y = "Number of cells")
  ggsave(out_path, p, width = 7, height = 6)
}

load_clone_post <- function(numbat_dir) {
  candidates <- list.files(numbat_dir, pattern = "^clone_post_\\d+\\.tsv$", full.names = TRUE)
  if (length(candidates) == 0) return(NULL)
  iterations <- as.integer(str_extract(basename(candidates), "\\d+"))
  read_tsv(candidates[which.max(iterations)], show_col_types = FALSE)
}

load_copykat_donor <- function(copykat_base, bare_donor) {
  path <- file.path(copykat_base, bare_donor, "tables", "copykat_prediction_with_metadata.csv")
  if (!file.exists(path)) return(NULL)
  read_csv(path, show_col_types = FALSE) %>%
    mutate(cell = sub("-1$", "", cell)) %>%
    dplyr::select(cell, copykat = copykat_call)
}

# =================================================================
# Section 7: per-donor discovery (new - replaces the hand-maintained
# donor_map in the old 20a.compare_all_clone_methods.R)
# =================================================================

# Returns one row per donor for the given SR sample, with everything needed
# to run the rest of this script: the donor's SR barcode file (already
# "-1"-suffixed, from the pipeline's own per-donor split), whether a
# matching long-read run exists, and the numbat directory naming (which
# uses a "<SR_SAMPLE_NO_GEX>_<donor>" prefix, confirmed against real
# directories, not guessed).
discover_donors <- function(run_id, results_dir, sr_sample) {
  lr_sample <- sub("-GEX$", "", sr_sample)

  comp_path <- file.path(results_dir, run_id, "08_annotate", sr_sample, "tables",
                          "composition_broad_by_sample_name.csv")
  if (!file.exists(comp_path)) stop("Composition table not found: ", comp_path)

  donors <- sort(unique(read_csv(comp_path, show_col_types = FALSE)$sample_name))

  barcodes_dir <- file.path(results_dir, run_id, "numbat", "barcodes_by_sample_name", "barcodes")
  lr_bam <- file.path(results_dir, "..", "long_read", lr_sample, "bam", "align2genome.bam")
  # results_dir is "<proj>/results_nf"; long_read lives at "<proj>/results/long_read"
  lr_bam <- file.path(dirname(results_dir), "results", "long_read", lr_sample, "bam", "align2genome.bam")
  has_lr <- file.exists(lr_bam)

  tibble(
    donor = donors,
    sr_sample = sr_sample,
    lr_sample = lr_sample,
    sr_barcodes_file = file.path(barcodes_dir, paste0(donors, "_barcodes.tsv")),
    has_lr = has_lr
  ) %>%
    filter(file.exists(sr_barcodes_file))
}

# =================================================================
# Section 8: master per-donor driver
# =================================================================

run_donor_analysis <- function(run_id, results_dir, project_dir, donor_row, n_clones = 4, ncores = 8) {

  donor <- donor_row$donor
  sr_sample <- donor_row$sr_sample
  lr_sample <- donor_row$lr_sample
  message("\n========== Donor: ", donor, " ==========")

  out_base <- file.path(project_dir, "results/mitochondrial_clones/per_patient", run_id, donor)
  dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

  sr_mt_bam <- file.path(project_dir, "results/mitochondrial_clones", run_id, sr_sample, paste0(sr_sample, ".mt.bam"))
  if (!file.exists(sr_mt_bam)) {
    warning("SR .mt.bam not found for ", sr_sample, " - run the whole-well mitochondrial extraction first")
    return(invisible(NULL))
  }

  method_tables <- list()

  # ---- SR mgatk ----
  sr_mgatk_dir <- file.path(out_base, "sr_mgatk")
  sr_mgatk_final <- run_mgatk_tenx(sr_mt_bam, donor_row$sr_barcodes_file, sr_mgatk_dir, donor, ncores, is_longread = FALSE)
  sr_signac <- if (!is.na(sr_mgatk_final)) mgatk_to_signac(sr_mgatk_final) else NA_character_
  if (!is.na(sr_signac)) {
    sr_mgatk_clones <- tryCatch(call_mgatk_clones(sr_signac, n_clones = n_clones), error = function(e) {
      warning("SR call_mgatk_clones() failed for ", donor, ": ", conditionMessage(e)); NULL
    })
    if (!is.null(sr_mgatk_clones)) {
      write_csv(sr_mgatk_clones, file.path(out_base, paste0(donor, ".sr_mgatk_clones.csv")))
      method_tables$mgatk_sr <- sr_mgatk_clones %>% dplyr::select(cell, mgatk_sr = mgatk_clone)
    }
  }

  # ---- SR mitoClone2 ----
  sr_mc2_dir <- file.path(out_base, "sr_mitoclone2")
  sr_mc2_clones <- call_mitoclone2_clones(sr_mt_bam, donor_row$sr_barcodes_file, sr_mc2_dir, donor, n_clones, ncores)
  if (!is.null(sr_mc2_clones)) method_tables$mitoclone2_sr <- sr_mc2_clones %>% dplyr::select(cell, mitoclone2_sr = clone)

  # ---- Long-read (if this GEM well has matching long-read data) ----
  if (isTRUE(donor_row$has_lr)) {
    lr_mt_bam <- file.path(project_dir, "results/mitochondrial_clones_longread", lr_sample, paste0(lr_sample, ".mt.bam"))
    lr_barcodes_file <- file.path(out_base, paste0(donor, "_barcodes_nosuffix.txt"))
    strip_barcode_suffix(donor_row$sr_barcodes_file, lr_barcodes_file)

    if (file.exists(lr_mt_bam)) {
      lr_mgatk_dir <- file.path(out_base, "lr_mgatk")
      lr_mgatk_final <- run_mgatk_tenx(lr_mt_bam, lr_barcodes_file, lr_mgatk_dir, donor, ncores, is_longread = TRUE)
      lr_signac <- if (!is.na(lr_mgatk_final)) mgatk_to_signac(lr_mgatk_final) else NA_character_
      if (!is.na(lr_signac)) {
        lr_mgatk_clones <- tryCatch(call_mgatk_clones(lr_signac, n_clones = n_clones), error = function(e) {
          warning("LR call_mgatk_clones() failed for ", donor, ": ", conditionMessage(e)); NULL
        })
        if (!is.null(lr_mgatk_clones)) {
          write_csv(lr_mgatk_clones, file.path(out_base, paste0(donor, ".lr_mgatk_clones.csv")))
          method_tables$mgatk_lr <- lr_mgatk_clones %>% dplyr::select(cell, mgatk_lr = mgatk_clone)
        }
        if (!is.na(sr_signac)) {
          merged <- tryCatch(call_mgatk_clones_merged(sr_signac, lr_signac, n_clones = n_clones), error = function(e) {
            warning("mgatk merge failed for ", donor, ": ", conditionMessage(e)); NULL
          })
          if (!is.null(merged)) {
            write_csv(merged, file.path(out_base, paste0(donor, ".merged_mgatk_clones.csv")))
            method_tables$mgatk_merged <- merged %>% dplyr::select(cell, mgatk_merged = mgatk_clone)
          }
        }
      }

      lr_mc2_dir <- file.path(out_base, "lr_mitoclone2")
      lr_mc2_clones <- call_mitoclone2_clones(lr_mt_bam, lr_barcodes_file, lr_mc2_dir, donor, n_clones, ncores)
      if (!is.null(lr_mc2_clones)) {
        method_tables$mitoclone2_lr <- lr_mc2_clones %>% dplyr::select(cell, mitoclone2_lr = clone)

        sr_basecounts <- file.path(sr_mc2_dir, paste0(donor, ".baseCounts.rds"))
        lr_basecounts <- file.path(lr_mc2_dir, paste0(donor, ".baseCounts.rds"))
        if (file.exists(sr_basecounts) && file.exists(lr_basecounts)) {
          merged_mc2 <- tryCatch(
            call_mitoclone2_clones_merged(sr_basecounts, lr_basecounts, file.path(out_base, "merged_mitoclone2"), donor, n_clones),
            error = function(e) { warning("mitoClone2 merge failed for ", donor, ": ", conditionMessage(e)); NULL }
          )
          if (!is.null(merged_mc2)) method_tables$mitoclone2_merged <- merged_mc2 %>% dplyr::select(cell, mitoclone2_merged = clone)
        }
      }
    } else {
      message("No long-read .mt.bam found at ", lr_mt_bam, " - skipping long-read for this donor")
    }
  }

  # ---- Numbat + CopyKAT (already per-donor - just load) ----
  numbat_dir <- file.path(results_dir, run_id, "09c_numbat_run", paste0(lr_sample, "_", donor), "numbat_final")
  numbat_tbl <- if (dir.exists(numbat_dir)) load_clone_post(numbat_dir) else NULL
  if (!is.null(numbat_tbl)) {
    method_tables$numbat <- numbat_tbl %>% mutate(cell = sub("-1$", "", cell)) %>%
      dplyr::select(cell, numbat = any_of("clone_opt"))
  }

  copykat_base <- file.path(results_dir, run_id, "09_copykat")
  copykat_tbl <- load_copykat_donor(copykat_base, donor)
  if (!is.null(copykat_tbl)) method_tables$copykat <- copykat_tbl

  # ---- Consolidated comparison for this donor ----
  donor_cells <- readLines(donor_row$sr_barcodes_file) %>% sub("-1$", "", .)
  wide <- build_method_wide_table(donor_cells, method_tables)
  write_csv(wide, file.path(out_base, paste0(donor, "_all_methods_wide.csv")))

  all_methods <- c("numbat", "copykat", "mgatk_sr", "mgatk_lr", "mgatk_merged",
                    "mitoclone2_sr", "mitoclone2_lr", "mitoclone2_merged")
  ari <- pairwise_ari_table(wide, all_methods) %>% mutate(donor = donor)
  write_csv(ari, file.path(out_base, paste0(donor, "_ari_summary.csv")))

  present <- all_methods[all_methods %in% names(wide)]
  if (length(present) >= 2) {
    for (pair in combn(present, 2, simplify = FALSE)) {
      plot_alluvial(wide, pair[1], pair[2], paste0(donor, ": ", pair[1], " vs ", pair[2]),
                    file.path(out_base, paste0(donor, "_", pair[1], "_vs_", pair[2], "_alluvial.pdf")))
    }
  }

  message("Donor ", donor, " done. Methods available: ", paste(present, collapse = ", "))
  invisible(list(wide = wide, ari = ari))
}

# =================================================================
# Section 9: CLI entry point - loops over every donor in a run
# =================================================================

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1) {
    stop("Usage: Rscript 15.mito_clone_analysis.R <run_id> [sr_sample] [results_dir] [exclude_donors_csv]")
  }

  RUN_ID <- args[1]
  SR_SAMPLE <- if (length(args) >= 2) args[2] else "LK2-GEX"
  RESULTS_DIR <- if (length(args) >= 3) args[3] else "/scratch/users/nbartonicek/projects/amgen/results_nf"
  PROJECT_DIR <- dirname(RESULTS_DIR)
  EXCLUDE_DONORS <- if (length(args) >= 4 && nzchar(args[4])) strsplit(args[4], ",")[[1]] else character(0)

  donors <- discover_donors(RUN_ID, RESULTS_DIR, SR_SAMPLE) %>% filter(!donor %in% EXCLUDE_DONORS)
  message("Donors found for ", RUN_ID, "/", SR_SAMPLE, ": ", paste(donors$donor, collapse = ", "))

  results <- list()
  for (i in seq_len(nrow(donors))) {
    results[[donors$donor[i]]] <- tryCatch(
      run_donor_analysis(RUN_ID, RESULTS_DIR, PROJECT_DIR, donors[i, ]),
      error = function(e) {
        message("FAILED for donor ", donors$donor[i], ": ", conditionMessage(e))
        NULL
      }
    )
  }

  message("\nAll donors processed. Failed: ",
          paste(names(results)[sapply(results, is.null)], collapse = ", "))
}
