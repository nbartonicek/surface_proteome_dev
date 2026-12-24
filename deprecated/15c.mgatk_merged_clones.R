#!/usr/bin/env Rscript

# CLI wrapper around call_mgatk_clones_merged() (see 15.mgatk.R) - pools
# filtered mgatk allele counts across the short-read and long-read runs, for
# cells present in both, then clusters once on the summed counts. Run this
# from the scripts/ directory (it sources 15.mgatk.R by relative path).
#
# Needs both 15.mgatk.sh (SR) and 15a.mgatk_longread.sh (LR) to have already
# produced their *.signac.rds outputs - this does not touch the BAMs.

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop(
    "Usage: Rscript 15c.mgatk_merged_clones.R <SR_signac_rds> <LR_signac_rds> <OUT_CSV> [N_CLONES]\n",
    "Example:\n",
    "  Rscript 15c.mgatk_merged_clones.R \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/260528_VH01624_464_222K7VKNX/LK2-GEX/mgatk/final/LK2-GEX.signac.rds \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones_longread/LK2/mgatk/final/LK2.signac.rds \\\n",
    "    /scratch/users/nbartonicek/projects/amgen/results/mitochondrial_clones/merged/LK2_mgatk_merged_clones.csv"
  )
}

SR_RDS   <- args[1]
LR_RDS   <- args[2]
OUT_CSV  <- args[3]
N_CLONES <- if (length(args) >= 4) as.integer(args[4]) else 4L

source("15.mgatk.R")

clone_df <- call_mgatk_clones_merged(SR_RDS, LR_RDS, n_clones = N_CLONES)

dir.create(dirname(OUT_CSV), recursive = TRUE, showWarnings = FALSE)
write.csv(clone_df, OUT_CSV, row.names = FALSE)

cat("Wrote merged mgatk clone table:", OUT_CSV, "\n")
