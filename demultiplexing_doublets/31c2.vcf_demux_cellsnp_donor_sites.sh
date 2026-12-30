#!/bin/bash
#SBATCH --job-name=vcfdemux_cellsnp
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/vcfdemux_cellsnp_%j.log
#
# 31c2.vcf_demux_cellsnp_donor_sites.sh   *** OPTIONAL ***
#
# You only need this if 31d shows that too few patient variants are covered
# by the existing cellSNP run. The existing matrices only cover 1000G common
# SNPs, so any patient variant outside that panel - which is most of a
# somatic call set - has no allele counts at all. This job re-runs
# cellsnp-lite over the union of the 1000G panel AND every patient variant
# position, so the genotype-aware vireo modes get counts everywhere they
# could possibly use them.
#
# It reads the 34 GB BAM, so it is the one expensive step in the chain -
# hours, not minutes. Do not run it speculatively; run 31a-31c and 31d first
# and let the site-coverage funnel tell you whether it is worth it.
#
# Usage:
#   sbatch /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31c2.vcf_demux_cellsnp_donor_sites.sh
# Then re-run 31c (it picks up ${CELLSNP_DIR} automatically) and re-render 31d.

set -euo pipefail

SCRIPT_DIR="/scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/31_config_vcf_demux.sh"

load_bcftools
mkdir -p "${CELLSNP_DIR}" "${SCRIPTS}/../logs"

SITES_TSV="${DONOR_VCF_DIR}/donor_sites_union.tsv"
for f in "${BAM}" "${BARCODES}" "${PANEL_VCF}" "${SITES_TSV}"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: missing input: $f" >&2
        exit 1
    fi
done

# ---------------------------------------------------------------------
# Build the region VCF: 1000G panel + patient variant sites
# ---------------------------------------------------------------------
# Keeping the panel in means the genotype-free baseline stays comparable to
# the production pipeline; adding the patient sites is the whole point.
PATIENT_VCF="${CELLSNP_DIR}/patient_sites.vcf.gz"
COMBINED_VCF="${CELLSNP_DIR}/regions_panel_plus_patient.vcf.gz"

echo "--- building region VCF ---"
{
    echo '##fileformat=VCFv4.2'
    awk '{ name=$1; sub(/^chr/, "", name); print "##contig=<ID=" name ",length=" $2 ">" }' "${FASTA}.fai"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    # skip the header line written by fwrite in 31b
    awk 'NR > 1 { printf "%s\t%s\t.\t%s\t%s\t.\t.\t.\n", $1, $2, $3, $4 }' "${SITES_TSV}"
} | bcftools sort -Oz -o "${PATIENT_VCF}"
bcftools index -f -t "${PATIENT_VCF}"

bcftools concat -a -d none -Oz -o "${COMBINED_VCF}" "${PANEL_VCF}" "${PATIENT_VCF}"
bcftools index -f -t "${COMBINED_VCF}"

echo "  panel sites   : $(bcftools view -H "${PANEL_VCF}" | wc -l)"
echo "  patient sites : $(bcftools view -H "${PATIENT_VCF}" | wc -l)"
echo "  combined      : $(bcftools view -H "${COMBINED_VCF}" | wc -l)"

# ---------------------------------------------------------------------
# cellsnp-lite
# ---------------------------------------------------------------------
# shellcheck disable=SC1090
source "${CONDA_SH}"
conda activate "${CELLSNP_ENV}"

echo ""
echo "--- cellsnp-lite over ${BAM} ---"
# No MAF/count floor: we want the patient sites retained even where they are
# not variable in this pool, so the report can tell "not covered" apart from
# "covered and uninformative". Filtering happens later, in vireo and 31d.
cellsnp-lite \
    -s "${BAM}" \
    -b "${BARCODES}" \
    -O "${CELLSNP_DIR}" \
    -R "${COMBINED_VCF}" \
    -p "${SLURM_CPUS_PER_TASK:-${CELLSNP_THREADS}}" \
    --minCOUNT "${CELLSNP_DS_MIN_COUNT}" \
    --minMAF "${CELLSNP_DS_MIN_MAF}" \
    --cellTAG CB \
    --UMItag UB \
    --gzip

N_OUT="$(gzip -cd "${CELLSNP_DIR}/cellSNP.base.vcf.gz" | grep -vc '^#')"
echo ""
echo "cellsnp-lite produced ${N_OUT} sites -> ${CELLSNP_DIR}"
if [[ "${N_OUT}" -eq 0 ]]; then
    echo "ERROR: zero sites. Almost always a contig-naming mismatch between" >&2
    echo "       the region VCF and the BAM - check that ${COMBINED_VCF}" >&2
    echo "       uses the same convention cellsnp-lite expects for this BAM." >&2
    exit 1
fi

echo ""
echo "Next: re-run 31c (it will use ${CELLSNP_DIR} automatically), then 31d."
