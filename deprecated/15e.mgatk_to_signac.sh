#!/bin/bash
#SBATCH -J mgatk_signac
#SBATCH --partition=rhel_short
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
#SBATCH --mail-type=FAIL

set -euo pipefail

# sbatch wrapper around 15e.mgatk_to_signac.R - converts both long-read
# mgatk final/ directories (LK1, LK2) to *.signac.rds in one job. Cheap
# (reading small per-base txt.gz count tables), hence the short partition
# and modest resources compared to the mgatk/mitoClone2 jobs.

PROJ="/scratch/users/nbartonicek/projects/amgen"

mkdir -p logs

# ----------------------------
# Activate environment
# ----------------------------

# Example:
# mamba activate <your R env with Signac installed>

Rscript 15e.mgatk_to_signac.R \
  "${PROJ}/results/mitochondrial_clones_longread/LK1/mgatk/final" \
  "${PROJ}/results/mitochondrial_clones_longread/LK2/mgatk/final"

echo "Done."
