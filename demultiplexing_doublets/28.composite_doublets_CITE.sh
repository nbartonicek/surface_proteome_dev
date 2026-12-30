#!/bin/bash
#SBATCH -J composite_doublets
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
#SBATCH --mail-type=FAIL

set -euo pipefail

# sbatch wrapper around 28.composite_doublets_CITE.py - runs COMPOSITE
# (sccomposite) doublet calling on the CITE-seq ADT modality plus RNA for one
# sample, and benchmarks it against the HTO / vireo / scDblFinder calls already
# in results_nf.
#
# Needs a python env with: sccomposite==1.0.0, torch, scipy, scikit-learn,
# pandas, matplotlib. COMPOSITE will use a GPU if it finds one but does not
# need one; everything below is sized for CPU.
#
# RNA_SOURCE selects whether ambient RNA is removed. Outputs go to separate
# trees - <outroot>/<run>/<sample>/rna_<source>/adt_<mode>/ - so ambient-retained
# and ambient-removed results can never be confused for one another.
#   cellbender      ambient REMOVED (denoised h5). Needs h5py.
#   cellranger_raw  ambient RETAINED. What scDblFinder itself saw, so this is
#                   the only true like-for-like comparison against it.
# On cellranger_raw the RNA modality called 31-40% of cells doublets with ~0%
# vireo confirmation - see the docstring in the .py.
#
# Memory/time notes:
#  * Reading the indexed CellBender h5 replaced a line-by-line stream of the
#    456 MB gzipped raw matrix, so the RNA read is now minutes, not ~10-20.
#  * COMPOSITE's select_stable() densifies whatever matrix it is given. The
#    python script pre-filters RNA genes to those detected in >50% of cells
#    (exactly select_stable()'s own first step) so the dense array stays around
#    1 GB rather than ~10 GB, but the autograd graph over 33k cells still wants
#    room - hence 64G. Drop to 32G if you use --subsample.
#
# ADT_MODE:
#   raw                 raw ADT UMI counts - the paper's validated input
#   ambient_subtracted  crude per-marker background subtraction first
# DSB-normalised ADT is deliberately not an option; see the docstring in
# 28.composite_doublets_CITE.py for why it cannot work.
#
# Override at submit time, e.g.:
#   sbatch --export=ALL,RNA_SOURCE=cellranger_raw 28.composite_doublets_CITE.sh
#   sbatch --export=ALL,ADT_MODE=ambient_subtracted 28.composite_doublets_CITE.sh
#   sbatch --export=ALL,SUBSAMPLE=3000 28.composite_doublets_CITE.sh   # smoke test

RUN_ID="${RUN_ID:-260528_VH01624_464_222K7VKNX}"
SAMPLE="${SAMPLE:-LK2-GEX}"
SAMPLE_SHORT="${SAMPLE_SHORT:-LK2}"
RESULTS_NF="${RESULTS_NF:-/scratch/users/nbartonicek/projects/amgen/results_nf}"
OUTROOT="${OUTROOT:-/scratch/users/nbartonicek/projects/amgen/results/composite_doublets}"
# cellbender = ambient REMOVED (default); cellranger_raw = ambient RETAINED,
# which is what scDblFinder saw. Separate output trees - they never mix.
RNA_SOURCE="${RNA_SOURCE:-cellbender}"
ADT_MODE="${ADT_MODE:-raw}"
# scdblfinder = the same droplets scDblFinder scored. Note the COUNTS depend on
# RNA_SOURCE above; only cellranger_raw is a true like-for-like against it.
CELL_SET="${CELL_SET:-scdblfinder}"
EXCLUDE_FEATURES="${EXCLUDE_FEATURES:-}"
SUBSAMPLE="${SUBSAMPLE:-0}"

mkdir -p ../logs

# ----------------------------
# Activate environment
# ----------------------------

# Call the env's interpreter by absolute path rather than relying on
# `conda activate` + a bare `python`. localcolabfold prepends itself to PATH in
# .bashrc AFTER conda's init, so an activated env does NOT win the `python`
# lookup - that silently ran this against colabfold-conda's python once
# already. An absolute path cannot be shadowed.
CONDA_ROOT="${CONDA_ROOT:-/home/nbartonicek/miniconda3}"
PYTHON="${PYTHON:-${CONDA_ROOT}/envs/composite_env/bin/python}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

echo "Run:          ${RUN_ID}"
echo "Sample:       ${SAMPLE} (${SAMPLE_SHORT})"
echo "results_nf:   ${RESULTS_NF}"
echo "Output root:  ${OUTROOT}"
echo "RNA source:   ${RNA_SOURCE}"
echo "ADT mode:     ${ADT_MODE}"
echo "Cell set:     ${CELL_SET}"
echo "Exclude:      ${EXCLUDE_FEATURES:-none}"
echo "Subsample:    ${SUBSAMPLE}"
echo "Threads:      ${OMP_NUM_THREADS}"

if [[ ! -x "${PYTHON}" ]]; then
  echo "ERROR: no interpreter at ${PYTHON}" >&2
  echo "       Check 'conda env list' and override with PYTHON=/path/to/python" >&2
  exit 1
fi

echo "Python:       ${PYTHON}"
"${PYTHON}" -c "import sys; print('Resolved to: ', sys.executable)"

if ! "${PYTHON}" -c "import sccomposite, h5py" 2>/dev/null; then
  echo "ERROR: sccomposite and/or h5py not importable in ${PYTHON}" >&2
  echo "       ${PYTHON} -m pip install sccomposite==1.0.0 h5py" >&2
  echo "       (use '<python> -m pip', never bare 'pip' - PATH is not reliable here)" >&2
  exit 1
fi

ARGS=(
  --run-id "${RUN_ID}"
  --sample "${SAMPLE}"
  --sample-short "${SAMPLE_SHORT}"
  --results-nf "${RESULTS_NF}"
  --outroot "${OUTROOT}"
  --rna-source "${RNA_SOURCE}"
  --adt-mode "${ADT_MODE}"
  --cell-set "${CELL_SET}"
)

if [[ -n "${EXCLUDE_FEATURES}" ]]; then
  # shellcheck disable=SC2206
  ARGS+=(--exclude-features ${EXCLUDE_FEATURES//,/ })
fi

if [[ "${SUBSAMPLE}" -gt 0 ]]; then
  ARGS+=(--subsample "${SUBSAMPLE}")
fi

"${PYTHON}" 28.composite_doublets_CITE.py "${ARGS[@]}"

echo "Done."
