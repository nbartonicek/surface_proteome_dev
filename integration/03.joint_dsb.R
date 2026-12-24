#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 03.joint_dsb.R <empty|report53> - protein normalisation over all runs
# together (joint DSB, no clipping: the method chosen in report 53).
#
# DSB measures each antibody's background on droplets without a cell. The two
# versions differ only in which droplets are used:
#   empty     droplets EmptyDrops did NOT call a cell, with little RNA (the
#             pipeline's own rule in cite_qc.R). Used for the main results.
#   report53  the rule of script 55: every droplet that is not a kept cell.
#             That includes real cells (doublets, unassigned cells, cells of
#             unused donors): 74% of the background used for LK1-LK6. Kept
#             so the two can be compared.
# ---------------------------------------------------------------------------
source("00.config.R")
version <- commandArgs(trailingOnly = TRUE)[1]
if (!version %in% c("empty", "report53")) stop("Give the background version: empty or report53")
set.seed(123)   # as script 55

# Counts of kept cells and of background droplets, per run.
parts <- lapply(RUNS, function(r) {
  x <- load_run(r)
  size_ok <- x$droplets$adt_log10 > 1.5 & x$droplets$adt_log10 < 4
  bg <- if (version == "empty") size_ok & !x$droplets$called_cell & x$droplets$rna_log10 < 2.5
        else size_ok & !x$droplets$cell %in% x$kept_cells
  list(cells = x$adt_raw[, intersect(x$md$cell, colnames(x$adt_raw))], bg = x$adt_raw[, x$droplets$cell[bg]],
       info = tibble(run = r, cells = nrow(x$md), background = sum(bg), background_real_cells = sum(bg & x$droplets$called_cell)))
})
info <- bind_rows(lapply(parts, `[[`, "info")); print(info)
if (any(info$background < 50)) stop("Fewer than 50 background droplets in a run")
tags <- Reduce(intersect, lapply(parts, function(p) rownames(p$cells)))
lost <- setdiff(unique(unlist(lapply(parts, function(p) rownames(p$cells)))), tags)
if (length(lost)) stop("Antibody panel differs between runs: ", paste(lost, collapse = ", "))
cells <- do.call(cbind, lapply(parts, function(p) p$cells[tags, ])); bg <- do.call(cbind, lapply(parts, function(p) p$bg[tags, ]))
rm(parts); invisible(gc())

# Drop antibodies never above 5 counts in any cell (pipeline rule), then run
# DSB with the isotype controls. This is a single call and the slow part.
low <- rownames(cells)[apply(cells, 1, max) <= 5]
if (length(low)) { message("Dropped, no signal: ", paste(low, collapse = ", ")); cells <- cells[!rownames(cells) %in% low, ]; bg <- bg[rownames(cells), ] }
# Isotype controls picked with the pipeline's own pattern. It also catches
# IgG-Fc, which is a real B-cell marker (report 36.1); kept as is, so the
# two versions differ only in the background droplets.
isotypes <- grep("isotype|igg|control", rownames(cells), ignore.case = TRUE, value = TRUE)
stopifnot(length(isotypes) >= 3)
m <- dsb::DSBNormalizeProtein(as.matrix(cells), as.matrix(bg), denoise.counts = TRUE, use.isotype.control = TRUE,
                              isotype.control.name.vec = isotypes, quantile.clipping = FALSE)
stopifnot(identical(colnames(m), colnames(cells)), all(is.finite(m)))
save_rds(list(dsb = m, version = version, background = info, isotypes = isotypes, dropped = low, signature = SIGNATURE),
         file.path(CACHE_DIR, paste0("joint_dsb_", version, ".rds")))
