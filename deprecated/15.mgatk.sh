#!/bin/bash
#SBATCH -J mt_clone
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -o logs/%j.out
#SBATCH -e logs/%j.err
#SBATCH --mail-type=FAIL


# ----------------------------
# Parameters
# ----------------------------

RUN="260528_VH01624_464_222K7VKNX"
SAMPLE="LK2-GEX"

PROJ="/scratch/users/nbartonicek/projects/amgen"

BAM="${PROJ}/results/cellranger_withbam/${RUN}/${SAMPLE}/outs/possorted_genome_bam.bam"

# Use your final high-confidence cell barcodes if available
BARCODES="HBDN376_barcodes.txt"

OUT_DIR="${PROJ}/results/mitochondrial_clones/${RUN}/${SAMPLE}"

CORES=8

mkdir -p "${OUT_DIR}" logs

# ----------------------------
# Activate environment
# ----------------------------

# Example:
# mamba activate mgatk_env

# Required tools:
# samtools
# mgatk

# mgatk's internal Snakemake workflow shells out to its own helper scripts
# (e.g. chunk_barcoded_bam.py) via a bare `python` subprocess call, which
# resolves via PATH rather than any hardcoded interpreter. On this cluster,
# spack's lmod-managed python ends up ahead of the conda env's bin/ in PATH
# even after `mamba activate`, so those subprocess calls silently pick up a
# python with no pysam installed and mgatk fails partway through with
# "ModuleNotFoundError: No module named 'pysam'". Forcing the active env's
# bin/ to the very front of PATH here fixes it for every subprocess mgatk
# spawns, not just the top-level `mgatk` command (whose own shebang is fine
# regardless, since that part IS hardcoded).
if [[ -n "${CONDA_PREFIX:-}" ]]; then
  export PATH="${CONDA_PREFIX}/bin:${PATH}"
fi

# ----------------------------
# Checks
# ----------------------------

if [[ ! -s "${BAM}" ]]; then
  echo "ERROR: BAM not found:"
  echo "${BAM}"
  exit 1
fi

if [[ ! -s "${BAM}.bai" ]]; then
  echo "BAM index not found. Indexing..."
  samtools index -@ "${CORES}" "${BAM}"
fi

if [[ ! -s "${BARCODES}" ]]; then
  echo "ERROR: barcode file not found:"
  echo "${BARCODES}"
  echo "Create this from Seurat using:"
  echo 'writeLines(colnames(seu), "singlet_barcodes.txt")'
  exit 1
fi

echo "Input BAM:"
echo "${BAM}"
echo "Barcode file:"
echo "${BARCODES}"
echo "Output:"
echo "${OUT_DIR}"

# ----------------------------
# Check mitochondrial contig name
# ----------------------------

MT_CONTIG=$(samtools idxstats "${BAM}" | awk '$1 == "chrM" || $1 == "MT" || $1 == "M" {print $1; exit}')

if [[ -z "${MT_CONTIG}" ]]; then
  echo "ERROR: Could not identify mitochondrial contig."
  echo "Available contigs:"
  samtools idxstats "${BAM}" | head
  exit 1
fi

echo "Detected mitochondrial contig: ${MT_CONTIG}"

# ----------------------------
# Extract mitochondrial reads
# ----------------------------

MT_BAM="${OUT_DIR}/${SAMPLE}.mt.bam"

if [[ -s "${MT_BAM}" ]]; then
  echo "MT BAM already exists, skipping extraction: ${MT_BAM}"
else
  echo "Extracting mitochondrial reads..."
  samtools view \
    -@ "${CORES}" \
    -b \
    "${BAM}" \
    "${MT_CONTIG}" \
    > "${MT_BAM}"

  samtools index -@ "${CORES}" "${MT_BAM}"
fi

echo "Mitochondrial read counts:"
samtools idxstats "${MT_BAM}"

# ----------------------------
# Run mgatk
# ----------------------------

mgatk tenx \
  -i "${MT_BAM}" \
  -o "${OUT_DIR}/mgatk" \
  -n "${SAMPLE}" \
  -c "${CORES}" \
  -b "${BARCODES}" \
  --barcode-tag CB \
  --umi-barcode UB

echo "mgatk complete."

# ----------------------------
# Useful output locations
# ----------------------------

echo "Key outputs should be under:"
echo "${OUT_DIR}/mgatk"

find "${OUT_DIR}/mgatk" -maxdepth 3 -type f | head -50

echo "Done."