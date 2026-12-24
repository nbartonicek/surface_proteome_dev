#!/bin/bash
#SBATCH -J mt_clone_lr
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -o logs/%j.out
#SBATCH -e logs/%j.err
#SBATCH --mail-type=FAIL

# Long-read counterpart of 15.mgatk.sh - runs mgatk on the FLAMES/minimap2
# aligned ONT long-read BAM instead of the short-read CellRanger BAM, so
# the resulting per-cell mitochondrial genotypes can be compared against
# the short-read mgatk clones for the same patients/cells (matched on CB).
#
# Confirmed compatible with mgatk's expectations (checked directly against
# the actual BAM before writing this):
#   - CB:Z: and UB:Z: tags are present on reads, same as the short-read BAM
#   - chrM is present and named "chrM" (not "MT"), same convention as short-read
#   - reference is 10x's own GRCh38-2024-A build, same family as short-read
#
# A first run of this script (defaults for --NMmax/--NHmax) produced a
# "successful" mgatk log but essentially empty final output (*.A/C/G/T/
# coverage.txt.gz all ~30 bytes) - mgatk's own success message just means
# the process didn't crash, not that any bases survived its read filters.
# Root-caused directly against the real BAM (results/long_read/LK1/bam/
# align2genome.bam), not guessed:
#   - --base-qual defaults to 0 (no filtering) - NOT the cause, despite an
#     earlier version of this comment speculating it might be.
#   - --NMmax defaults to 4 (max mismatches/read) - confirmed too tight for
#     ONT: sampling 200k chrM reads, median NM is 5 (just above the cutoff),
#     mean 8.9, and only 42% of reads have NM <= 4 vs 99.6% at NM <= 100.
#   - --NHmax defaults to 1, gated on an NH tag - confirmed the FLAMES/
#     minimap2 BAM sets NH on zero of 200k sampled reads (unlike the
#     short-read CellRanger BAM), unlike NM this couldn't be directly
#     confirmed as the cause (unclear how mgatk treats a missing NH tag
#     internally without reading its source), but raising it is low-risk
#     in case a missing tag is being treated as "fails the check".
# Both loosened below. If output is still empty after this, that points at
# the NH-tag-missing case actually being fatal regardless of --NHmax's
# value, which would need a look at mgatk's source or its GitHub issues.

# ----------------------------
# Parameters
# ----------------------------

# Override at submit time without editing this file - include ALL alongside
# SAMPLE, otherwise sbatch's --export replaces rather than extends the
# environment (losing PATH, an activated conda env, etc.):
#   sbatch --export=ALL,SAMPLE=LK1 15a.mgatk_longread.sh
#   sbatch --export=ALL,SAMPLE=LK2 15a.mgatk_longread.sh
SAMPLE="${SAMPLE:-LK2}"   # matches long_read/<SAMPLE>/bam/align2genome.bam

PROJ="/scratch/users/nbartonicek/projects/amgen"

BAM="${PROJ}/results/long_read/${SAMPLE}/bam/align2genome.bam"

# Use the same high-confidence cell barcodes you use for the short-read run
# of this GEM well, so the two modalities are directly comparable cell-for-cell.
BARCODES="HBDN376_barcodes.txt"

OUT_DIR="${PROJ}/results/mitochondrial_clones_longread/${SAMPLE}"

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

# See 15.mgatk.sh for why this is here: mgatk's internal Snakemake workflow
# shells out to helper scripts (e.g. chunk_barcoded_bam.py) via a bare
# `python` subprocess call that resolves via PATH. Spack's lmod-managed
# python ends up ahead of the conda env's bin/ in PATH on this cluster even
# after `mamba activate`, breaking pysam imports inside those subprocesses.
# Forcing the active env's bin/ to the front of PATH fixes it.
if [[ -n "${CONDA_PREFIX:-}" ]]; then
  export PATH="${CONDA_PREFIX}/bin:${PATH}"
fi

# ----------------------------
# Checks
# ----------------------------

if [[ ! -s "${BAM}" ]]; then
  echo "ERROR: long-read BAM not found:"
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

# The whitelist is short-read/CellRanger convention (every barcode has a
# "-1" GEM-well suffix), but the FLAMES/minimap2 long-read BAM's CB tags
# have no suffix at all (confirmed directly: zero of the whitelist's 7367
# "-1"-suffixed barcodes matched any CB tag sampled from the real BAM) -
# this is why the first two mgatk runs against this BAM reported
# "Kept 0, Removed 0" in every barcode-filter chunk despite CB tags being
# present and well-formed. Strip the suffix here so the whitelist actually
# matches this BAM's barcode format.
BARCODES_NOSUFFIX="${OUT_DIR}/$(basename "${BARCODES}" .txt)_nosuffix.txt"
sed 's/-1$//' "${BARCODES}" > "${BARCODES_NOSUFFIX}"
BARCODES="${BARCODES_NOSUFFIX}"

echo "Input long-read BAM:"
echo "${BAM}"
echo "Barcode file (suffix-stripped for long-read):"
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

# mgatk's internal Snakemake workflow triggers rules off output-file
# existence, not correctness - if final/ already has files in it (even
# broken/empty ones from a previous attempt made before a script fix), it
# treats those steps as already done and skips straight to the last rule,
# silently re-using the stale input. Hit this exact trap twice already
# (once across a dependency fix, once across the barcode-suffix fix above)
# - always start from a clean output dir so a script change always actually
# takes effect on the next run.
rm -rf "${OUT_DIR}/mgatk"

mgatk tenx \
  -i "${MT_BAM}" \
  -o "${OUT_DIR}/mgatk" \
  -n "${SAMPLE}" \
  -c "${CORES}" \
  -b "${BARCODES}" \
  --barcode-tag CB \
  --umi-barcode UB \
  --NMmax 100 \
  --NHmax 100

echo "mgatk complete."

# ----------------------------
# Useful output locations
# ----------------------------

echo "Key outputs should be under:"
echo "${OUT_DIR}/mgatk"

find "${OUT_DIR}/mgatk" -maxdepth 3 -type f | head -50

echo "Done."
