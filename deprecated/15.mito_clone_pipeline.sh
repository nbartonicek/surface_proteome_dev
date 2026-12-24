#!/bin/bash
#SBATCH -J mito_clone
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
#SBATCH --mail-type=FAIL

set -euo pipefail

# Thin orchestration wrapper around 15.mito_clone_analysis.R, which now
# contains ALL the logic previously spread across 15.mgatk.R / 15.mgatk.sh /
# 15a.mgatk_longread.sh / 15b.mitoclone2_calling.R+sh /
# 15c.mgatk_merged_clones.R / 15d.mitoclone2_merged_calling.R /
# 15e.mgatk_to_signac.R (all moved to scripts/deprecated/). Runs mgatk AND
# mitoClone2, for BOTH short- and long-read, PER DONOR, in one script -
# see 15.mito_clone_analysis.R's header comment for why per-donor scoping
# was necessary (per-run scoping was checked directly and found to silently
# drop 3 of 4 donors, dominated by whichever one donor's germline mtDNA
# background swamped the pooled-population variant filtering).
#
# IMPORTANT - environment requirement changed from the old scripts: because
# 15.mito_clone_analysis.R calls `mgatk` and `samtools` via system() from
# within the same R process, whatever environment you activate below needs
# ALL of the following on PATH/available simultaneously (previously these
# were split across a separate mgatk env and an R env):
#   - samtools
#   - mgatk (the CLI)
#   - R, with packages: Matrix, dplyr, tidyr, tibble, stringr, readr, purrr,
#     ggplot2, ggalluvial, mitoClone2, Signac
# If you don't already have one environment with all of this, the simplest
# fix is usually installing the missing half into whichever existing env is
# closer (e.g. `mamba install -c bioconda samtools` into your R/mitoClone2
# env, or installing mitoClone2+Signac into the mgatk env).

RUN_ID="${RUN_ID:-260528_VH01624_464_222K7VKNX}"
SR_SAMPLE="${SR_SAMPLE:-LK2-GEX}"
RESULTS_DIR="${RESULTS_DIR:-/scratch/users/nbartonicek/projects/amgen/results_nf}"
EXCLUDE_DONORS="${EXCLUDE_DONORS:-}"

mkdir -p logs

# ----------------------------
# Activate environment
# ----------------------------

# Example:
# mamba activate <env with samtools + mgatk + R/mitoClone2/Signac all available>

# See 15.mgatk.sh for why this matters: mgatk's internal Snakemake workflow
# shells out to helper scripts via a bare `python` subprocess call resolved
# via PATH. Spack's lmod-managed python can end up ahead of the conda env's
# bin/ in PATH even after `mamba activate`, breaking pysam imports in those
# subprocesses. Forcing the active env's bin/ to the front of PATH fixes it.
if [[ -n "${CONDA_PREFIX:-}" ]]; then
  export PATH="${CONDA_PREFIX}/bin:${PATH}"
fi

echo "Run: ${RUN_ID}"
echo "SR sample: ${SR_SAMPLE}"
echo "Results dir: ${RESULTS_DIR}"
echo "Exclude donors: ${EXCLUDE_DONORS:-none}"

Rscript 15.mito_clone_analysis.R \
  "${RUN_ID}" \
  "${SR_SAMPLE}" \
  "${RESULTS_DIR}" \
  "${EXCLUDE_DONORS}"

echo "Done."
