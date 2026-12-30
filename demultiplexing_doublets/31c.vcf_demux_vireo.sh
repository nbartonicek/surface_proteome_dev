#!/bin/bash
#
# 31c.vcf_demux_vireo.sh
#
# Step 3 of the 31* chain: run vireo against the patient genotype VCFs and
# see whether it lands on the same donors the HTOs did.
#
# This reuses the cellSNP allele-count matrices that the earlier standalone
# run left at ${EXISTING_CELLSNP}, so it does NOT touch the 34 GB BAM and
# finishes in minutes. Re-running cellsnp-lite is only needed if you want
# counts at patient variant sites that are absent from the 1000G common-SNP
# panel - that is the optional 31c2 script.
#
# Modes run here:
#   genotype_free           vireo -N 4 with no genotypes. The baseline the
#                           production pipeline uses. Already exists from the
#                           standalone run; re-run here with a fixed seed so
#                           the whole comparison is reproducible.
#   gt_filtered_missing     -d filtered call sets,   absent site -> ./.
#   gt_filtered_reffill     -d filtered call sets,   absent site -> 0/0
#   gt_union_missing        -d + unfiltered set,     absent site -> ./.
#   gt_union_reffill        -d + unfiltered set,     absent site -> 0/0
#
# The donor VCFs carry 3 donors but the pool has 4, so vireo is given -N 4
# and asked to add the extra donor itself. If this works, the added donor is
# normal-01 and the three named ones match the HTO labels.
#
# Usage - on an interactive node, never the login node:
#   sinteractive --mem 32G --cpus-per-task 4 --time 2:00:00
#   bash /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31c.vcf_demux_vireo.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/31_config_vcf_demux.sh"

mkdir -p "${VIREO_DIR}" "${TABLES_DIR}"

# ---------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------
CELLSNP_IN="${EXISTING_CELLSNP}"
# If 31c2 was run, prefer its output: it covers the patient sites too.
if [[ -f "${CELLSNP_DIR}/cellSNP.base.vcf.gz" ]]; then
    echo "note: using the 31c2 re-run at ${CELLSNP_DIR} (covers patient sites)"
    CELLSNP_IN="${CELLSNP_DIR}"
fi

for f in "${CELLSNP_IN}/cellSNP.base.vcf.gz" "${CELLSNP_IN}/cellSNP.tag.AD.mtx" \
         "${CELLSNP_IN}/cellSNP.tag.DP.mtx" "${CELLSNP_IN}/cellSNP.samples.tsv"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: missing cellSNP input: $f" >&2
        exit 1
    fi
done

echo "cellSNP input : ${CELLSNP_IN}"
echo "  sites   : $(gzip -cd "${CELLSNP_IN}/cellSNP.base.vcf.gz" | grep -vc '^#')"
echo "  barcodes: $(wc -l < "${CELLSNP_IN}/cellSNP.samples.tsv")"
echo ""

# shellcheck disable=SC1090
source "${CONDA_SH}"
conda activate "${CELLSNP_ENV}"

if ! command -v vireo >/dev/null 2>&1; then
    echo "ERROR: vireo not found in ${CELLSNP_ENV}" >&2
    exit 1
fi

# ---------------------------------------------------------------------
# Baseline: genotype-free, fixed seed
# ---------------------------------------------------------------------
run_mode() {
    local mode="$1"; shift
    local out="${VIREO_DIR}/${mode}"
    if [[ -f "${out}/donor_ids.tsv" ]]; then
        echo "--- ${mode}: already done, skipping (delete ${out} to redo)"
        return 0
    fi
    echo "--- ${mode}"
    mkdir -p "${out}"
    # Keep going if one mode fails - a donor VCF with too few informative
    # sites makes vireo exit, and that is itself a result worth recording
    # rather than a reason to abandon the other modes.
    if vireo -c "${CELLSNP_IN}" -o "${out}" --randSeed 1 "$@" \
            > "${out}/vireo_stdout.log" 2>&1; then
        echo "    ok: $(awk 'NR>1 {printf "%s=%s ", $1, $2}' "${out}/summary.tsv")"
    else
        echo "    FAILED - see ${out}/vireo_stdout.log" >&2
        tail -20 "${out}/vireo_stdout.log" | sed 's/^/      /' >&2
        echo "FAILED" > "${out}/FAILED"
    fi
}

run_mode "genotype_free" -N "${N_DONORS}"

# ---------------------------------------------------------------------
# Genotype-aware modes
# ---------------------------------------------------------------------
for vcf in donors_filtered_missing donors_filtered_reffill \
           donors_union_missing   donors_union_reffill; do
    dvcf="${DONOR_VCF_DIR}/${vcf}.vcf.gz"
    if [[ ! -f "${dvcf}" ]]; then
        echo "--- gt_${vcf#donors_}: donor VCF missing (${dvcf}) - run 31b first, skipping" >&2
        continue
    fi
    n_sites="$(gzip -cd "${dvcf}" | grep -vc '^#' || true)"
    echo "    ${vcf}: ${n_sites} informative sites"
    run_mode "gt_${vcf#donors_}" -d "${dvcf}" -N "${N_DONORS}"
done

# ---------------------------------------------------------------------
# Collect what happened
# ---------------------------------------------------------------------
SUMM="${TABLES_DIR}/31c_vireo_mode_summary.tsv"
printf 'mode\tstatus\tdonor_label\tn_cells\n' > "${SUMM}"
for out in "${VIREO_DIR}"/*/; do
    mode="$(basename "${out}")"
    if [[ -f "${out}/FAILED" ]]; then
        printf '%s\tFAILED\tNA\tNA\n' "${mode}" >> "${SUMM}"
        continue
    fi
    [[ -f "${out}/summary.tsv" ]] || continue
    awk -v m="${mode}" 'NR>1 { printf "%s\tOK\t%s\t%s\n", m, $1, $2 }' \
        "${out}/summary.tsv" >> "${SUMM}"
done

echo ""
echo "======================================================================"
column -t -s $'\t' "${SUMM}"
echo "======================================================================"
echo ""
echo "In the genotype-aware modes, look at the donor labels: vireo names the"
echo "donors it was given (HBDN498/APOP576/HBDN376) and calls the one it had"
echo "to add something like 'donor3'. That added donor should be normal-01,"
echo "and the three named ones should carry roughly the cell counts the HTOs"
echo "gave them. 31d scores that properly, per cell, against the HTO truth."
echo ""
echo "Next: render ${SCRIPTS}/31d.vcf_demux_report.Rmd"
