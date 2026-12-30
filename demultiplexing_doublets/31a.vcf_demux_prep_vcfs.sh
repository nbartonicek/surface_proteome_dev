#!/bin/bash
#
# 31a.vcf_demux_prep_vcfs.sh
#
# Step 1 of the 31* chain: look at what is actually inside the patient VCFs,
# then normalise them into a form cellsnp-lite/vireo can use.
#
# This step is deliberately diagnostic-first. The VCFs come from somatic
# variant calling on clinical NGS panels, which is not what vireo expects -
# vireo wants common germline SNPs. Before trusting any donor assignment we
# want hard numbers on:
#   * reference build       - a hg19 panel against a GRCh38 BAM is unusable
#                             without liftover, and would fail silently
#   * sample names/columns  - somatic VCFs often carry tumour+normal columns
#   * is there a GT field   - vireo needs genotypes, some callers emit none
#   * how many SNVs         - a few hundred sites cannot separate 4 donors
#   * how many are common germline SNPs (overlap with the 1000G panel) -
#     this is the number that actually predicts whether this will work
#
# Every VCF in VCF_DIR is prepared, not just LK2's three donors. The
# patients who are NOT in LK2 (e.g. AWE21_26-17, an LK3 donor) are the
# negative control: matching an LK2 donor cluster to them should look like
# noise, and without that baseline the concordance numbers in 31d are
# uninterpretable.
#
# Output
#   ${VCF_PREP_DIR}/<STUDY_ID>.<filtered|unfiltered>.norm.vcf.gz  (+ .tbi)
#   ${TABLES_DIR}/31a_vcf_characterisation.tsv
#
# Cheap - minutes, no BAM access. Run it on an interactive node, never on
# the login node:
#   sinteractive --mem 8G --time 1:00:00
#   bash /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31a.vcf_demux_prep_vcfs.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/31_config_vcf_demux.sh"

load_bcftools

mkdir -p "${VCF_PREP_DIR}" "${TABLES_DIR}"

if [[ ! -d "${VCF_DIR}" ]]; then
    echo "ERROR: VCF_DIR does not exist or is not readable: ${VCF_DIR}" >&2
    echo "       Fix VCF_DIR in 31_config_vcf_demux.sh, or copy the VCFs" >&2
    echo "       somewhere readable under ${PROJ}." >&2
    exit 1
fi

# The delivered VCFs are hg19. Once 31a2 has lifted them to GRCh38 its
# output supersedes the originals, so prefer it whenever it exists - that
# way re-running this script after a liftover just works.
SRC_DIR="${VCF_DIR}"
if compgen -G "${VCF_LIFTED_DIR}/*.vcf" > /dev/null 2>&1; then
    SRC_DIR="${VCF_LIFTED_DIR}"
    echo "Using GRCh38-lifted VCFs from 31a2: ${SRC_DIR}"
else
    echo "Using original VCFs: ${SRC_DIR}"
    echo "  (if these are hg19, run 31a2.vcf_demux_liftover_hg19.sh first)"
fi

# GRCh38 vs hg19 discriminator: length of chromosome 1.
GRCH38_CHR1_LEN=248956422
HG19_CHR1_LEN=249250621

# ---------------------------------------------------------------------
# Contig rename maps, derived from the cellranger reference so they can
# never drift from it. bcftools --rename-chrs wants "old new" per line.
# ---------------------------------------------------------------------
MAP_ADD_CHR="${VCF_PREP_DIR}/rename_to_chr.txt"
MAP_DROP_CHR="${VCF_PREP_DIR}/rename_from_chr.txt"
awk '{ name=$1; short=name; sub(/^chr/, "", short); print short, name }' \
    "${FASTA}.fai" > "${MAP_ADD_CHR}"
awk '{ name=$1; short=name; sub(/^chr/, "", short); print name, short }' \
    "${FASTA}.fai" > "${MAP_DROP_CHR}"

CHAR_TSV="${TABLES_DIR}/31a_vcf_characterisation.tsv"
printf 'study_id\tlab_id\tin_LK2\tvcf_set\tvcf_file\tref_build\tchr_style\tvcf_samples\thas_GT\tformat_fields\tn_records\tn_pass\tn_snv\tn_snv_norm\tn_ref_mismatch\tn_in_1000G_panel\tpct_in_1000G_panel\n' > "${CHAR_TSV}"

# ---------------------------------------------------------------------
# Characterise + normalise one VCF.
#   $1 study ID, $2 lab ID, $3 in_LK2, $4 set label, $5 path
# ---------------------------------------------------------------------
prep_one_vcf() {
    local study_id="$1" lab_id="$2" in_lk2="$3" set_label="$4" src="$5"
    local tag="${study_id}.${set_label}"
    local out="${VCF_PREP_DIR}/${tag}.norm.vcf.gz"

    echo ""
    echo "======================================================================"
    echo " ${study_id} (${lab_id}) - ${set_label}  [LK2 donor: ${in_lk2}]"
    echo " ${src}"
    echo "======================================================================"

    # --- header inspection ------------------------------------------------
    local hdr chr1_len ref_build chr_style samples has_gt fmt_fields
    hdr="$(bcftools view -h "${src}")"

    chr1_len="$(printf '%s\n' "${hdr}" \
        | awk -F'[<,=>]' '/^##contig=/ && ($0 ~ /ID=chr1,/ || $0 ~ /ID=1,/) {
              for (i = 1; i <= NF; i++) if ($i == "length") { print $(i+1); exit }
          }')"
    if [[ -z "${chr1_len}" ]]; then
        ref_build="unknown_no_contig_header"
    elif [[ "${chr1_len}" == "${GRCH38_CHR1_LEN}" ]]; then
        ref_build="GRCh38"
    elif [[ "${chr1_len}" == "${HG19_CHR1_LEN}" ]]; then
        ref_build="hg19"
    else
        ref_build="unknown_chr1_len_${chr1_len}"
    fi

    # Naming style taken from the data, not the header - headers lie. Read the
    # raw file rather than going through bcftools: if the header and records
    # disagree about contig naming, bcftools fails to parse at all and every
    # file would be mis-detected as 'nochr', which is exactly the case this
    # check exists to catch.
    local first_rec
    if [[ "${src}" == *.gz ]]; then
        first_rec="$(gzip -cd "${src}" | grep -v '^#' | head -1 || true)"
    else
        first_rec="$(grep -v '^#' "${src}" | head -1 || true)"
    fi
    if [[ "${first_rec}" == chr* ]]; then
        chr_style="chr"
    else
        chr_style="nochr"
    fi

    samples="$(bcftools query -l "${src}" 2>/dev/null | paste -sd';' - || true)"
    [[ -z "${samples}" ]] && samples="NONE"

    fmt_fields="$(printf '%s\n' "${hdr}" \
        | awk -F'[<,=]' '/^##FORMAT=/ { for (i = 1; i <= NF; i++) if ($i == "ID") { printf "%s;", $(i+1); break } }')"
    [[ -z "${fmt_fields}" ]] && fmt_fields="NONE"
    if printf '%s\n' "${hdr}" | grep -q '^##FORMAT=<ID=GT,'; then
        has_gt="yes"
    else
        has_gt="no"
    fi

    echo "  reference build : ${ref_build}"
    echo "  contig style    : ${chr_style}"
    echo "  sample columns  : ${samples}"
    echo "  FORMAT fields   : ${fmt_fields}"
    echo "  FORMAT/GT       : ${has_gt}"

    # --- counts -----------------------------------------------------------
    local n_records n_pass n_snv
    n_records="$(bcftools view -H "${src}" | wc -l | tr -d ' ')"
    n_pass="$(bcftools view -H -f PASS "${src}" 2>/dev/null | wc -l | tr -d ' ')"
    n_snv="$(bcftools view -H -v snps "${src}" 2>/dev/null | wc -l | tr -d ' ')"
    echo "  records         : ${n_records} (PASS ${n_pass}, SNV ${n_snv})"
    echo "  FILTER breakdown:"
    bcftools query -f '%FILTER\n' "${src}" | sort | uniq -c | sort -rn | head -10 | sed 's/^/    /'

    # A build mismatch is fatal: coordinates would be wrong everywhere
    # downstream and cellsnp-lite would quietly return near-zero counts.
    if [[ "${ref_build}" == "hg19" ]]; then
        echo ""
        echo "  ERROR: ${src} is on hg19, but the cellranger BAM is GRCh38." >&2
        echo "         Lift this VCF over (e.g. CrossMap / Picard LiftoverVcf" >&2
        echo "         with hg19ToHg38.over.chain) before re-running 31a." >&2
        echo "         Skipping this file - it is NOT in the prepared set." >&2
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\tNA\n' \
            "${study_id}" "${lab_id}" "${in_lk2}" "${set_label}" "$(basename "${src}")" \
            "${ref_build}" "${chr_style}" "${samples}" "${has_gt}" "${fmt_fields}" \
            "${n_records}" "${n_pass}" "${n_snv}" >> "${CHAR_TSV}"
        return 0
    fi

    # --- normalise --------------------------------------------------------
    # Split multiallelics, keep SNVs only, check REF against the cellranger
    # FASTA (dropping records that disagree rather than silently rewriting
    # them), then emit in the same no-chr naming as PANEL_VCF.
    local norm_log="${VCF_PREP_DIR}/${tag}.norm.log"
    local pre="${VCF_PREP_DIR}/${tag}.tmp_chr.vcf.gz"

    # Sort here too, and do not build a tabix index. bcftools norm streams, so
    # it never needed one, and indexing is what fails on a lifted VCF: liftover
    # is not order-preserving, so positions can come back out of order.
    if [[ "${chr_style}" == "nochr" ]]; then
        bcftools annotate --rename-chrs "${MAP_ADD_CHR}" -Ou "${src}" \
            | bcftools sort -Oz -o "${pre}"
    else
        bcftools sort -Oz -o "${pre}" "${src}"
    fi

    bcftools norm -m -any -f "${FASTA}" -c x -Ou "${pre}" 2> "${norm_log}" \
        | bcftools view -v snps -Ou \
        | bcftools annotate --rename-chrs "${MAP_DROP_CHR}" -Ou \
        | bcftools sort -Oz -o "${out}" 2>> "${norm_log}"
    bcftools index -f -t "${out}"
    rm -f "${pre}" "${pre}.tbi"

    local n_snv_norm n_ref_mismatch
    n_snv_norm="$(bcftools view -H "${out}" | wc -l | tr -d ' ')"
    # bcftools norm reports this on ONE line, as
    #   Lines   total/split/joined/realigned/skipped:	1239/0/0/15/0
    # so take the last field and pull the trailing "skipped" count off it.
    # Skipped records are those whose REF disagreed with the reference, which
    # is the number that would betray a bad liftover.
    n_ref_mismatch="$(awk '/^Lines/ { n = split($NF, a, "/"); print a[n]; exit }' "${norm_log}" 2>/dev/null || true)"
    [[ -z "${n_ref_mismatch}" ]] && n_ref_mismatch="NA"

    # --- overlap with the common-SNP panel --------------------------------
    # The single most predictive number in this whole step. cellsnp-lite in
    # the production pipeline only ever sees 1000G common SNPs; a patient
    # variant that is not a common germline SNP is unlikely to be both
    # covered in scRNA and informative between donors.
    local n_in_panel pct_in_panel
    n_in_panel="$(bcftools isec -n=2 -w1 -Ou "${out}" "${PANEL_VCF}" 2>/dev/null | bcftools view -H 2>/dev/null | wc -l | tr -d ' ' || echo 0)"
    if [[ "${n_snv_norm}" -gt 0 ]]; then
        pct_in_panel="$(awk -v a="${n_in_panel}" -v b="${n_snv_norm}" 'BEGIN { printf "%.2f", 100 * a / b }')"
    else
        pct_in_panel="0.00"
    fi

    echo "  normalised SNVs : ${n_snv_norm} (REF-mismatch dropped: ${n_ref_mismatch})"
    echo "  in 1000G panel  : ${n_in_panel} (${pct_in_panel}%)"
    echo "  -> ${out}"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${study_id}" "${lab_id}" "${in_lk2}" "${set_label}" "$(basename "${src}")" \
        "${ref_build}" "${chr_style}" "${samples}" "${has_gt}" "${fmt_fields}" \
        "${n_records}" "${n_pass}" "${n_snv}" "${n_snv_norm}" \
        "${n_ref_mismatch}" "${n_in_panel}" "${pct_in_panel}" >> "${CHAR_TSV}"
}

# ---------------------------------------------------------------------
# Walk every VCF in VCF_DIR
# ---------------------------------------------------------------------
n_prepared=0
shopt -s nullglob
for src in "${SRC_DIR}"/*.vcf; do
    fname="$(basename "${src}")"
    lab_id="${fname%%.*}"
    study_id="$(study_id_for "${lab_id}")"

    if is_lk2_donor "${study_id}"; then
        in_lk2="yes"
    else
        in_lk2="no_control"
    fi

    if [[ "${fname}" == *unfiltered* ]]; then
        set_label="unfiltered"
    else
        set_label="filtered"
    fi

    prep_one_vcf "${study_id}" "${lab_id}" "${in_lk2}" "${set_label}" "${src}"
    n_prepared=$((n_prepared + 1))
done
shopt -u nullglob

if [[ "${n_prepared}" -eq 0 ]]; then
    echo "ERROR: no *.vcf files found in ${SRC_DIR}" >&2
    exit 1
fi

# ---------------------------------------------------------------------
# What is missing, stated explicitly rather than left to be noticed later
# ---------------------------------------------------------------------
echo ""
echo "--- coverage of the LK2 donors ---"
for i in "${!DONOR_STUDY_IDS[@]}"; do
    sid="${DONOR_STUDY_IDS[$i]}"
    lid="${DONOR_LAB_IDS[$i]}"
    f="${VCF_PREP_DIR}/${sid}.filtered.norm.vcf.gz"
    u="${VCF_PREP_DIR}/${sid}.unfiltered.norm.vcf.gz"
    printf '  %-10s (%s)  filtered:%s  unfiltered:%s\n' "${sid}" "${lid}" \
        "$([[ -f "${f}" ]] && echo yes || echo NO)" \
        "$([[ -f "${u}" ]] && echo yes || echo no)"
done
echo "  ${DONOR_NO_VCF}   - no VCF by design; must fall out by elimination"
echo ""
echo "note: only 16436319 (HBDN498) ships an unfiltered VCF. APOP576's"
echo "      unfiltered call set exists only as"
echo "      13262677_intermediates/*_Unfiltered Variants_Somatic.xlsx and"
echo "      would need converting to VCF before it could be used here, so"
echo "      the filtered-vs-unfiltered comparison rests on HBDN498 alone."

echo ""
echo "======================================================================"
echo " 31a summary"
echo "======================================================================"
column -t -s $'\t' "${CHAR_TSV}" | cut -c1-200
echo ""
echo "Prepared ${n_prepared} VCF(s) -> ${VCF_PREP_DIR}"
echo "Characterisation table       -> ${CHAR_TSV}"
echo ""
echo "Read n_in_1000G_panel before going further. As a rough guide, vireo"
echo "needs on the order of hundreds of informative, expressed sites per"
echo "donor. If a VCF contributes only tens of common-SNP sites it will not"
echo "usefully name a donor on its own, and 31d quantifies how far short."
echo ""
echo "Next: Rscript ${SCRIPTS}/31b.vcf_demux_build_donor_vcf.R"
