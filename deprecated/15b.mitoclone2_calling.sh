#!/bin/bash
#SBATCH -J mitoclone2
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --array=0-2
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err
#SBATCH --mail-type=FAIL

set -euo pipefail

# sbatch wrapper around 15b.mitoclone2_calling.R - runs it as an array job
# over the three .mt.bam files that already exist (SR LK2-GEX, LR LK1, LR
# LK2), so all three mitoClone2 base-count/cluster runs can go unattended.
# Output paths match exactly what 20a.compare_all_clone_methods.R expects
# to read (SR_MITOCLONE2_CSV / LR_MITOCLONE2_CSV).

PROJ="/scratch/users/nbartonicek/projects/amgen"
RUN="260528_VH01624_464_222K7VKNX"
BARCODES="HBDN376_barcodes.txt"

module load samtools 
mkdir -p logs

# index: BAM_IN | OUT_DIR | SAMPLE
case "${SLURM_ARRAY_TASK_ID}" in
  0)
    BAM_IN="${PROJ}/results/mitochondrial_clones/${RUN}/LK2-GEX/LK2-GEX.mt.bam"
    OUT_DIR="${PROJ}/results/mitochondrial_clones/${RUN}/LK2-GEX/mitoclone2"
    SAMPLE="LK2-GEX"
    ;;
  1)
    BAM_IN="${PROJ}/results/mitochondrial_clones_longread/LK1/LK1.mt.bam"
    OUT_DIR="${PROJ}/results/mitochondrial_clones_longread/LK1/mitoclone2"
    SAMPLE="LK1"
    ;;
  2)
    BAM_IN="${PROJ}/results/mitochondrial_clones_longread/LK2/LK2.mt.bam"
    OUT_DIR="${PROJ}/results/mitochondrial_clones_longread/LK2/mitoclone2"
    SAMPLE="LK2"
    ;;
  *)
    echo "ERROR: unexpected SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
    exit 1
    ;;
esac

# ----------------------------
# Activate environment
# ----------------------------

# Example:
# mamba activate <your R env with mitoClone2 installed>

# Required tools:
# samtools
# R with: mitoClone2, dplyr

if [[ ! -s "${BAM_IN}" ]]; then
  echo "ERROR: BAM not found: ${BAM_IN}"
  exit 1
fi

if [[ ! -s "${BARCODES}" ]]; then
  echo "ERROR: barcode whitelist not found: ${BARCODES}"
  echo "(run this script from the scripts/ directory, or edit BARCODES to an absolute path)"
  exit 1
fi

# The whitelist is short-read/CellRanger convention (every barcode has a
# "-1" GEM-well suffix); the FLAMES/minimap2 long-read BAMs' CB tags have
# no suffix at all (confirmed directly against the real BAM - this is the
# same mismatch that made 15a.mgatk_longread.sh report "Kept 0" for every
# barcode chunk before it was fixed there). 15b's own whitelist-filter step
# uses the same `samtools view -D CB:<file>` mechanism, so LR tasks need
# the suffix stripped too, or they'll filter every cell out silently.
if [[ "${SLURM_ARRAY_TASK_ID}" == "1" || "${SLURM_ARRAY_TASK_ID}" == "2" ]]; then
  mkdir -p "${OUT_DIR}"   # not yet created at this point otherwise - 15b.mitoclone2_calling.R creates it later
  BARCODES_NOSUFFIX="${OUT_DIR}/$(basename "${BARCODES}" .txt)_nosuffix.txt"
  sed 's/-1$//' "${BARCODES}" > "${BARCODES_NOSUFFIX}"
  BARCODES="${BARCODES_NOSUFFIX}"
fi

echo "Task ${SLURM_ARRAY_TASK_ID}: ${SAMPLE}"
echo "BAM: ${BAM_IN}"
echo "Output: ${OUT_DIR}"

Rscript 15b.mitoclone2_calling.R "${BAM_IN}" "${OUT_DIR}" "${SAMPLE}" "${BARCODES}" 4

echo "Done: ${SAMPLE}"
