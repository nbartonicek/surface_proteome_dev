#!/bin/bash
#
# 31a2.vcf_demux_liftover_hg19.sh
#
# Every VCF in VCF_DIR turned out to be on hg19, while the cellranger BAM,
# the 1000G SNP panel and the existing cellSNP output are all GRCh38. Nothing
# downstream can run until that is fixed, so this step lifts the VCFs over.
#
# This is not cosmetic. hg19 and GRCh38 coordinates differ by megabases in
# places; using them directly would not error, it would simply match almost
# nothing, and the chain would report "these VCFs are useless" for the wrong
# reason.
#
# Output
#   ${VCF_LIFTED_DIR}/<original_name>.vcf        lifted to GRCh38
#   ${VCF_LIFTED_DIR}/<original_name>.unmap.vcf  records that failed to lift
#   ${TABLES_DIR}/31a2_liftover_summary.tsv
#
# 31a picks up ${VCF_LIFTED_DIR} automatically once it contains VCFs, so the
# sequence is: 31a2, then re-run 31a, then carry on with 31b.
#
# Usage - on an interactive node, never the login node:
#   sinteractive --mem 16G --time 2:00:00
#   bash /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31a2.vcf_demux_liftover_hg19.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/31_config_vcf_demux.sh"

# ---------------------------------------------------------------------
# Resolve the liftover tool FIRST, to an absolute path.
#
# This has to happen before anything activates a conda env. You will
# normally run this from inside your own crossmap env, and activating
# another env underneath you would hide the very tool you just installed.
# Resolving to an absolute path also means later env switches (load_bcftools
# may activate cellsnp_env) cannot take it away again.
# ---------------------------------------------------------------------
LIFT_TOOL=""
for cand in CrossMap CrossMap.py; do
    if command -v "${cand}" >/dev/null 2>&1; then
        LIFT_TOOL="$(command -v "${cand}")"
        break
    fi
done
if [[ -z "${LIFT_TOOL}" ]]; then
    for cand in "${CROSSMAP_BIN:-}" \
                "${HOME}/miniconda3/envs/crossmap/bin/CrossMap" \
                "${HOME}/miniconda3/envs/crossmap/bin/CrossMap.py" \
                "${HOME}/miniconda3/envs/mamba/envs/crossmap/bin/CrossMap"; do
        if [[ -n "${cand}" && -x "${cand}" ]]; then
            LIFT_TOOL="${cand}"
            break
        fi
    done
fi
if [[ -z "${LIFT_TOOL}" ]] && command -v picard >/dev/null 2>&1; then
    LIFT_TOOL="$(command -v picard)"
fi

if [[ -z "${LIFT_TOOL}" ]]; then
    echo "ERROR: no liftover tool found (looked for CrossMap, CrossMap.py, picard" >&2
    echo "       on PATH, then in ~/miniconda3/envs/crossmap/bin)." >&2
    echo "       Install one, e.g.:" >&2
    echo "         conda create -n crossmap -c bioconda -c conda-forge crossmap" >&2
    echo "       or point CROSSMAP_BIN at the executable:" >&2
    echo "         CROSSMAP_BIN=~/miniconda3/envs/crossmap/bin/CrossMap bash \$0" >&2
    exit 1
fi
LIFT_KIND="$(basename "${LIFT_TOOL}")"

load_bcftools
mkdir -p "${VCF_LIFTED_DIR}" "${TABLES_DIR}"

CHAIN="${ANNOT}/hg19ToHg38.over.chain.gz"
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"

# ---------------------------------------------------------------------
# Chain file
# ---------------------------------------------------------------------
if [[ ! -f "${CHAIN}" ]]; then
    echo "--- fetching liftover chain ---"
    if command -v curl >/dev/null 2>&1 && curl -fsSL "${CHAIN_URL}" -o "${CHAIN}.part"; then
        mv "${CHAIN}.part" "${CHAIN}"
    elif command -v wget >/dev/null 2>&1 && wget -q "${CHAIN_URL}" -O "${CHAIN}.part"; then
        mv "${CHAIN}.part" "${CHAIN}"
    else
        rm -f "${CHAIN}.part"
        echo "ERROR: could not download the chain file (no internet on this node?)." >&2
        echo "       Fetch it elsewhere and put it at:" >&2
        echo "         ${CHAIN}" >&2
        echo "       Source: ${CHAIN_URL}" >&2
        exit 1
    fi
fi
echo "chain file: ${CHAIN}"

echo "liftover tool: ${LIFT_TOOL}"

# Picard needs a .dict beside the FASTA.
if [[ "${LIFT_KIND}" == "picard" ]]; then
    DICT="${FASTA%.fa}.dict"
    if [[ ! -f "${DICT}" ]]; then
        echo "--- creating sequence dictionary ---"
        picard CreateSequenceDictionary -R "${FASTA}" -O "${DICT}"
    fi
fi

# ---------------------------------------------------------------------
# The VCFs are hg19 with no 'chr' prefix; the UCSC chain is chr-prefixed.
# Add the prefix first, or every record silently fails to lift.
# ---------------------------------------------------------------------
MAP_ADD_CHR="${VCF_LIFTED_DIR}/rename_to_chr.txt"
awk '{ name=$1; short=name; sub(/^chr/, "", short); print short, name }' \
    "${FASTA}.fai" > "${MAP_ADD_CHR}"

SUMM="${TABLES_DIR}/31a2_liftover_summary.tsv"
printf 'vcf_file\tn_in\tn_lifted\tn_unmapped\tpct_lifted\tn_snv_in\tn_snv_lifted\tpct_snv_lifted\n' > "${SUMM}"

# Count biallelic SNV records on stdin (a headerless VCF body).
count_snv() { awk -F'\t' 'length($4)==1 && length($5)==1' | wc -l | tr -d ' '; }

shopt -s nullglob
for src in "${VCF_DIR}"/*.vcf; do
    fname="$(basename "${src}")"
    stem="${fname%.vcf}"
    echo ""
    echo "======================================================================"
    echo " ${fname}"
    echo "======================================================================"

    chr_vcf="${VCF_LIFTED_DIR}/${stem}.hg19chr.vcf.gz"
    out_vcf="${VCF_LIFTED_DIR}/${stem}.vcf"

    if [[ -f "${out_vcf}" ]]; then
        echo "  already lifted, skipping (delete ${out_vcf} to redo)"
        continue
    fi

    # Add chr prefix only where the record is not already prefixed, and sort
    # while we are here.
    #
    # No tabix index is built: CrossMap reads the file sequentially and does
    # not need one. Indexing it would also fail outright on these clinical
    # VCFs - the unfiltered call set interleaves chromosomes rather than
    # emitting them in contiguous blocks, which tabix rejects.
    if bcftools view -H "${src}" | head -1 | grep -q '^chr'; then
        bcftools view -Ou "${src}" | bcftools sort -Oz -o "${chr_vcf}"
    else
        bcftools annotate --rename-chrs "${MAP_ADD_CHR}" -Ou "${src}" \
            | bcftools sort -Oz -o "${chr_vcf}"
    fi

    n_in="$(bcftools view -H "${chr_vcf}" | wc -l | tr -d ' ')"
    n_snv_in="$(gzip -cd "${chr_vcf}" | grep -v '^#' | count_snv)"
    echo "  input records: ${n_in} (${n_snv_in} SNVs)"

    case "${LIFT_KIND}" in
        CrossMap|CrossMap.py)
            # CrossMap writes <out> and <out>.unmap.
            #
            # PYTHONPATH/PYTHONHOME are stripped for this call. The cluster's
            # module system puts a spack-built numpy (compiled for Python
            # 3.11) on PYTHONPATH, and it takes precedence over the crossmap
            # env's own site-packages - so CrossMap's Python 3.13 imports a
            # numpy whose C extensions it cannot load, and dies. Clearing
            # them just for this subprocess leaves the caller's environment
            # untouched.
            env -u PYTHONPATH -u PYTHONHOME \
                "${LIFT_TOOL}" vcf "${CHAIN}" "${chr_vcf}" "${FASTA}" "${out_vcf}"
            unmap="${out_vcf}.unmap"
            ;;
        picard)
            unmap="${VCF_LIFTED_DIR}/${stem}.unmap.vcf"
            picard LiftoverVcf \
                -I "${chr_vcf}" \
                -O "${out_vcf}" \
                -CHAIN "${CHAIN}" \
                -REJECT "${unmap}" \
                -R "${FASTA}" \
                --WARN_ON_MISSING_CONTIG true \
                --RECOVER_SWAPPED_REF_ALT true
            ;;
    esac

    # CrossMap rebuilds the header contigs using the INPUT VCF's naming - no
    # 'chr' prefix - while writing chr-prefixed records, because we had to add
    # that prefix for the UCSC chain. The result is a VCF whose header and
    # body disagree, which bcftools rejects outright. Rewrite the contig lines
    # from the target FASTA index so the two agree.
    #
    # The output also has to be re-sorted. Liftover is not order-preserving:
    # hg19-adjacent positions can land out of order in GRCh38, so CrossMap
    # emits an unsorted file even though its input was sorted. Reheader first,
    # because sorting needs a header the parser accepts.
    if [[ -f "${out_vcf}" ]]; then
        bcftools reheader -f "${FASTA}.fai" "${out_vcf}" > "${out_vcf}.reheader" \
            && mv "${out_vcf}.reheader" "${out_vcf}"
        bcftools sort -Ov -o "${out_vcf}.sorted" "${out_vcf}" \
            && mv "${out_vcf}.sorted" "${out_vcf}"
    fi

    n_out=0;   [[ -f "${out_vcf}" ]] && n_out="$(grep -vc '^#' "${out_vcf}" || true)"
    n_unmap=0; [[ -f "${unmap}"   ]] && n_unmap="$(grep -vc '^#' "${unmap}" || true)"
    pct="$(awk -v a="${n_out}" -v b="${n_in}" 'BEGIN { if (b > 0) printf "%.2f", 100*a/b; else print "0.00" }')"

    # SNV retention is the number that matters. vireo uses biallelic SNVs and
    # nothing else, and CrossMap's allele-consistency pre-filter drops most
    # multi-base indels - so overall record retention understates the liftover
    # badly, while SNV retention reflects what is actually usable.
    n_snv_out=0
    [[ -f "${out_vcf}" ]] && n_snv_out="$(grep -v '^#' "${out_vcf}" | count_snv)"
    pct_snv="$(awk -v a="${n_snv_out}" -v b="${n_snv_in}" 'BEGIN { if (b > 0) printf "%.2f", 100*a/b; else print "0.00" }')"

    echo "  all records: ${n_out} lifted / ${n_unmap} unmapped (${pct}%)"
    echo "  SNVs       : ${n_snv_out} / ${n_snv_in} (${pct_snv}%)   <- the one that matters"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${fname}" "${n_in}" "${n_out}" \
        "${n_unmap}" "${pct}" "${n_snv_in}" "${n_snv_out}" "${pct_snv}" >> "${SUMM}"

    rm -f "${chr_vcf}" "${chr_vcf}.tbi"

    # Where the failures land matters more than the rate. These are targeted
    # gene panels, so the same handful of positions fails in every file -
    # that is a property of the panel and the chain, not a broken input. A
    # genuinely wrong build assumption looks different: failures scattered
    # across every contig, and a rate far below anything seen here.
    if [[ -f "${unmap}" && "${n_unmap}" -gt 0 ]]; then
        echo "  unmapped by contig:"
        grep -v '^#' "${unmap}" | cut -f1 | sort | uniq -c | sort -rn | head -5 | sed 's/^/    /'
    fi
    if awk -v p="${pct_snv}" 'BEGIN { exit !(p < 95) }'; then
        echo "  WARNING: under 95% of SNVs lifted. That is low for a coding panel -" >&2
        echo "           check that this VCF really is hg19 and that the failures" >&2
        echo "           above are Fail(REF==ALT) rather than Fail(Unmap)." >&2
    fi
done
shopt -u nullglob

echo ""
echo "======================================================================"
column -t -s $'\t' "${SUMM}"
echo "======================================================================"
echo ""
echo "Lifted VCFs -> ${VCF_LIFTED_DIR}"
echo ""
echo "Next: re-run 31a. It will use the lifted VCFs automatically."
echo "  bash ${SCRIPTS}/31a.vcf_demux_prep_vcfs.sh"
