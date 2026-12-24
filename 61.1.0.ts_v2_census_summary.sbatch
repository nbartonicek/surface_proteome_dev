#!/bin/bash
#SBATCH --job-name=ts_v2_census
#SBATCH --partition=rhel_long
#SBATCH --time=06:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --array=1-20
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/ts_v2_census_%A_%a.log
# Tabula Sapiens v2 summaries from CELLxGENE Census for script 61.1.1.
# A Slurm array: the genes are split into N_PARTS parts (one per array task,
# run at the same time); script 61.1.1 checks all parts are there and combines
# them. The number of array tasks must equal N_PARTS (default 20).
# Submit with the env's python and a pinned Census release, e.g.
#   sbatch --export=ALL,PY=/path/to/cellxgene_census/bin/python,CENSUS_VERSION=2025-11-08 61.1.0.ts_v2_census_summary.sbatch
# Test run on a few genes first: add MAX_GENES=200,N_PARTS=2 to --export and
# --array=1-2 to sbatch (writes to ts_v2_test).

set -euo pipefail

# Required settings: no defaults, so the env and the release are always explicit.
: "${PY:?Set PY to the cellxgene_census env python (full path)}"
: "${CENSUS_VERSION:?Set CENSUS_VERSION to a pinned Census release}"
: "${SLURM_ARRAY_TASK_ID:?Submit as an array job (sbatch --array)}"
MAX_GENES="${MAX_GENES:-0}"
N_PARTS="${N_PARTS:-20}"

# The array size must match the number of parts, or genes would be skipped.
if [ "${SLURM_ARRAY_TASK_COUNT}" != "${N_PARTS}" ]; then
  echo "Array has ${SLURM_ARRAY_TASK_COUNT} tasks but N_PARTS=${N_PARTS}; they must match" >&2; exit 1
fi

AMGEN="/scratch/users/nbartonicek/projects/amgen"
OUT="${AMGEN}/annotation/normal_atlas/ts_v2"
if [ "${MAX_GENES}" != "0" ]; then OUT="${OUT}_test"; fi

# Python by full path, so the ColabFold python on PATH is never picked up.
"${PY}" -c "import cellxgene_census, sys; print('python', sys.executable, '| census', cellxgene_census.__version__)"
"${PY}" "${AMGEN}/scripts/61.1.0.ts_v2_census_summary.py" \
  --census-version "${CENSUS_VERSION}" \
  --genes-csv "${AMGEN}/results/candidate_prioritisation/tables/candidate_ranking_all_genes.csv" \
  --out-dir "${OUT}" \
  --max-genes "${MAX_GENES}" \
  --n-parts "${N_PARTS}" \
  --part "${SLURM_ARRAY_TASK_ID}"
