#!/bin/bash
#
# 31_config_vcf_demux.sh
#
# Shared configuration for the 31* chain.
#
# QUESTION THE CHAIN ANSWERS
#   Can the clinical/research NGS genotype VCFs be used to put real patient
#   names onto cellSNP/vireo donor clusters, instead of relying on HTOs?
#   And how much does it matter whether the VCF is the filtered (variants
#   passing somatic filters) or the unfiltered call set?
#
# WHY LK2 IS THE TEST CASE
#   LK2 (run 260528) pools 4 donors, 3 of which have a VCF:
#       HBDN498-TP53  = lab ID 16436319   (filtered AND unfiltered VCF)
#       APOP576-TP53  = lab ID 13262677   (filtered only; unfiltered is xlsx)
#       HBDN376-TP53  = lab ID 15872129   (filtered only)
#       normal-01     = no VCF            -> must fall out by elimination
#   LK2 also has HTOs, so we have an independent ground truth to score
#   against. That is what makes this a benchmark rather than a guess.
#
#   NOTE ON LK1: LK1's donors are MOLM13 + HBDN206-MN-pCT + HBDN392-MDS +
#   HBDN501-KMT2A. None of those three patients has a VCF in VCF_DIR, so
#   LK1 cannot validate donor naming - every donor would come back
#   unmatched. It is still usable as a negative control (see bottom).
#
# THE GENOTYPE LAYER ALREADY EXISTS - NOTHING NEEDS RE-RUNNING
#   nextflow/modules/cellsnp.nf deliberately does not publish cellsnp/ or
#   vireo/GT_donors.vireo.vcf.gz (no ethics approval to retain patient
#   genotype data in the pipeline results), and nextflow/work/ has been
#   cleaned. BUT an earlier standalone run kept the whole genotype layer at
#   EXISTING_CELLSNP / EXISTING_VIREO below - AD/DP/OTH matrices and the
#   per-donor consensus genotypes. So this chain does NOT have to re-run
#   cellsnp-lite over the 34 GB BAM; 31c runs vireo on the matrices that
#   are already there, in minutes.
#
#   IMPORTANT CAVEAT: that standalone run is not the run whose results were
#   published to results_nf/. It used a different barcode set and its
#   donor0..donor3 labels are permuted relative to the published
#   donor_ids.tsv (old run: 10559/4220/8803/2732 cells; published:
#   11330/10806/4448/2709). So the published vireo->HTO map cannot be
#   applied to it directly. 31d re-derives the ground truth by joining on
#   cell barcode instead - see TRUTH_CELLS.
#
# GENOTYPE DATA WARNING
#   This chain reads and writes real patient genotype data. Everything it
#   produces goes to OUT_DIR, outside results_nf/, and OUT_DIR should be
#   deleted once the question has been answered. Do not copy anything from
#   OUT_DIR into results_nf/.
#
# Usage: sourced by the 31* scripts, not run directly.
#   source /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31_config_vcf_demux.sh

# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------
PROJ="/scratch/users/nbartonicek/projects/amgen"
SCRIPTS="${PROJ}/scripts/demultiplexing_doublets"
ANNOT="${PROJ}/annotation"

# Genotype VCFs from the NGS panels. Not under PROJ - shared team folder.
VCF_DIR="/team_folders/surface_proteome/vcfs"

# Everything this chain produces. Contains real genotype data - see warning.
OUT_DIR="${PROJ}/results/vcf_demux_validation"

# Reference used by cellranger, so BAM/VCF coordinates must agree with it.
FASTA="${ANNOT}/refdata-gex-GRCh38-2024-A/fasta/genome.fa"

# The common-SNP panel the production pipeline feeds to cellsnp-lite.
PANEL_VCF="${ANNOT}/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz"

# ---------------------------------------------------------------------
# Sample under test
# ---------------------------------------------------------------------
RUN="260528_VH01624_464_222K7VKNX"
SAMPLE_SHORT="LK2"
SAMPLE_NAME="LK2-GEX"
N_DONORS=4

RESULTS_NF="${PROJ}/results_nf/${RUN}"
CR_OUTS="${RESULTS_NF}/01_cellranger/${SAMPLE_NAME}/${SAMPLE_NAME}/outs"
BAM="${CR_OUTS}/possorted_genome_bam.bam"
BARCODES="${RESULTS_NF}/02_emptydrops/${SAMPLE_NAME}/barcodes/emptydrops_barcodes.txt"

# Retained genotype layer from the earlier standalone run - the reason this
# chain is cheap. Read-only; never write into these.
EXISTING_GENO_DIR="${PROJ}/results/genotype_demux/${RUN}/${SAMPLE_NAME}"
EXISTING_CELLSNP="${EXISTING_GENO_DIR}/cellsnp"
EXISTING_VIREO="${EXISTING_GENO_DIR}/vireo"
EXISTING_GT_DONORS="${EXISTING_VIREO}/GT_donors.vireo.vcf.gz"

# Ground truth: per-cell HTO labels from the published pipeline. Joined to
# the standalone vireo run on barcode (see caveat above).
TRUTH_CELLS="${RESULTS_NF}/06_demux_comparison/${SAMPLE_NAME}/tables/cell_metadata_HTO_vireo_combined_positive_quantile_0.99_with_sample_name_unfiltered.csv"
# The published run's own vireo->HTO map, for reference/cross-checking only.
TRUTH_MAP_PUBLISHED="${RESULTS_NF}/06_demux_comparison/${SAMPLE_NAME}/tables/vireo_to_hto_sample_name_map_positive_quantile_0.99.csv"

# ---------------------------------------------------------------------
# Donors: study ID -> lab ID used in the VCF filenames
#
# VCF filenames carry a sequencing-run suffix that differs per donor, so the
# scripts glob on the lab ID rather than hardcoding full filenames:
#   filtered   = ${VCF_DIR}/${LAB_ID}.*.vcf   (excluding *unfiltered*)
#   unfiltered = ${VCF_DIR}/${LAB_ID}.*unfiltered.vcf
# ---------------------------------------------------------------------
DONOR_STUDY_IDS=("HBDN498" "APOP576" "HBDN376")
DONOR_LAB_IDS=("16436319" "13262677" "15872129")
DONOR_SAMPLE_NAMES=("HBDN498-TP53" "APOP576-TP53" "HBDN376-TP53")

# The LK2 donor with no VCF - the one that has to be resolved by elimination.
DONOR_NO_VCF="normal-01"

# Every study ID <-> lab ID pair we know about. 31a prepares ALL VCFs it
# finds in VCF_DIR, not just LK2's three, because the patients who are NOT
# in LK2 are the negative control: matching a LK2 vireo cluster to AWE21
# (an LK3 donor) should be indistinguishable from noise. Without that
# baseline a concordance of, say, 0.72 means nothing.
ALL_STUDY_IDS=("HBDN498" "APOP576" "HBDN376" "HBDN590" "AWE21_26-17")
ALL_LAB_IDS=(  "16436319" "13262677" "15872129" "16945932" "14005160")
#   HBDN590     = 16945932  (no VCF present in VCF_DIR at all)
#   AWE21/26-17 = 14005160  (that is WEI21_26-17_NK, an LK3 donor)

# Map a lab ID to its study ID; echoes the lab ID back if unknown.
study_id_for() {
    local lab_id="$1" i
    for i in "${!ALL_LAB_IDS[@]}"; do
        if [[ "${ALL_LAB_IDS[$i]}" == "${lab_id}" ]]; then
            echo "${ALL_STUDY_IDS[$i]}"; return 0
        fi
    done
    echo "UNKNOWN_${lab_id}"
}

# Is this study ID one of LK2's donors (i.e. a real test) or a control?
is_lk2_donor() {
    local sid="$1" d
    for d in "${DONOR_STUDY_IDS[@]}"; do
        [[ "${d}" == "${sid}" ]] && return 0
    done
    return 1
}

# ---------------------------------------------------------------------
# cellsnp-lite settings - only used by the OPTIONAL 31c2 BAM re-run
# ---------------------------------------------------------------------
# Production pipeline values, for reference:
CELLSNP_MIN_COUNT=20
CELLSNP_MIN_MAF=0.10
# Donor-site run: we want counts at the patient variant sites whether or not
# they look variable in this pool, so no MAF/count floor.
CELLSNP_DS_MIN_COUNT=1
CELLSNP_DS_MIN_MAF=0.00
CELLSNP_THREADS=8

# ---------------------------------------------------------------------
# Environments (same ones the production pipeline uses)
# ---------------------------------------------------------------------
CONDA_SH="/home/nbartonicek/miniconda3/etc/profile.d/conda.sh"
CELLSNP_ENV="/home/nbartonicek/miniconda3/envs/mamba/envs/cellsnp_env"
R_ENV="/home/nbartonicek/miniconda3/envs/r_env"

# ---------------------------------------------------------------------
# Derived output layout
# ---------------------------------------------------------------------
VCF_LIFTED_DIR="${OUT_DIR}/00_lifted"       # 31a2: hg19 -> GRCh38 liftover
VCF_PREP_DIR="${OUT_DIR}/01_vcf_prep"       # 31a: normalised per-donor VCFs
DONOR_VCF_DIR="${OUT_DIR}/02_donor_vcf"     # 31b: merged multi-sample VCFs
CELLSNP_DIR="${OUT_DIR}/03_cellsnp"         # 31c2: optional BAM re-run only
VIREO_DIR="${OUT_DIR}/04_vireo"             # 31c: one dir per vireo mode
TABLES_DIR="${OUT_DIR}/tables"
FIGURES_DIR="${OUT_DIR}/figures"

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

# Make bcftools available, whichever way this cluster provides it.
load_bcftools() {
    if command -v bcftools >/dev/null 2>&1; then return 0; fi
    module load bcftools 2>/dev/null || true
    if command -v bcftools >/dev/null 2>&1; then return 0; fi
    # cellsnp_env ships bcftools/htslib as a dependency
    # shellcheck disable=SC1090
    source "${CONDA_SH}" && conda activate "${CELLSNP_ENV}" 2>/dev/null || true
    if command -v bcftools >/dev/null 2>&1; then return 0; fi
    echo "ERROR: bcftools not found (tried PATH, 'module load bcftools', ${CELLSNP_ENV})." >&2
    return 1
}

# Resolve the filtered VCF for a lab ID. Prints the path, or nothing.
vcf_filtered_for() {
    local lab_id="$1"
    find "${VCF_DIR}" -maxdepth 1 -name "${lab_id}.*.vcf" \
        ! -name "*unfiltered*" 2>/dev/null | sort | head -1
}

# Resolve the unfiltered VCF for a lab ID. Most donors do not have one, and
# callers must cope with an empty result.
vcf_unfiltered_for() {
    local lab_id="$1"
    find "${VCF_DIR}" -maxdepth 1 -name "${lab_id}.*unfiltered.vcf" 2>/dev/null | sort | head -1
}

# ---------------------------------------------------------------------
# Running this chain on LK1 instead (negative control)
# ---------------------------------------------------------------------
# Point RUN/SAMPLE_* at LK1 and empty the donor arrays. Every donor should
# then come back unmatched: if any LK1 donor matches HBDN498/APOP576/HBDN376
# above the noise floor, the matching statistic in 31d is not specific and
# the approach needs rethinking. LK1's genotype layer is also retained, at
# results/genotype_demux/260522_VH01624_461_222JLJVNX/LK1-GEX/.
#   RUN="260522_VH01624_461_222JLJVNX"
#   SAMPLE_SHORT="LK1"; SAMPLE_NAME="LK1-GEX"; N_DONORS=4
#
# Do NOT use results/genotype_demux/260423_VH01624_453_222HWMYNX - that run
# is superseded.
