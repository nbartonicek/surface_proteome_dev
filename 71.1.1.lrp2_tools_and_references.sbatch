#!/bin/bash
#SBATCH --job-name=lrp2_setup
#SBATCH --partition=rhel_long
#SBATCH --time=04:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/lrp2_setup_%j.log
# 71.1.1. One-off setup for LRP2 (script 71.2). Works around problems seen in
# the first test runs (jobs 30103433, 30110339 and 30115879):
#
# 1. FragPipe tools. LRP2 downloads the latest versions, but those released on
#    2026-12-15 do not work with its FragPipe 24.0. This script fills LRP2's
#    fragpipe_tools folder with versions that do:
#      - MSFragger 4.4.1. Version 4.5 writes a peptide sequence into a score
#        field (isf_parent_peptide), which crashes the spectral library step.
#      - diaTracer 2.2.1. Version 3.1.5 has no .jar. diaTracer is only for
#        Bruker timsTOF data and is off in LRP2's DIA workflow, but FragPipe
#        will not start without a real one.
#      - IonQuant 1.17.3, as LRP2 downloaded it. The DIA workflow never runs it.
#    Download the MSFragger and diaTracer zips by hand first (each needs a
#    licence agreement): https://fragpipe.info/msfragger/ and
#    https://fragpipe.info/diatracer/
# 2. GENCODE references. The EBI server cuts connections, which broke the
#    downloads inside Nextflow. Here they are resumed until complete and checked
#    against GENCODE's MD5 sums. v44 is for our data, v50 for LRP2's own test.
#
# Submit from amgen/scripts:
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MSFRAGGER_ZIP=/path/to/MSFragger-4.4.1.zip,DIATRACER_ZIP=/path/to/diaTracer-2.2.1.zip 71.1.1.lrp2_tools_and_references.sbatch
# Safe to submit again: finished parts are skipped, and a zip is only needed
# until its tool is installed.

set -euo pipefail

# Required setting: the LRP2 folder, with no default.
: "${LRP2_DIR:?Set LRP2_DIR to the LRP2 folder (full path)}"
[ -f "${LRP2_DIR}/main.nf" ] || { echo "No main.nf in ${LRP2_DIR}" >&2; exit 1; }
AMGEN="/scratch/users/nbartonicek/projects/amgen"

# --- 1. FragPipe tools ---
TOOLS="${LRP2_DIR}/fragpipe_tools"
if [ -s "${TOOLS}/versions.yml" ]; then
  echo "Tools folder already there: ${TOOLS}"
else
  [ ! -e "${TOOLS}" ] || { echo "Incomplete tools folder, check and move away: ${TOOLS}" >&2; exit 1; }

  # IonQuant, as downloaded by the failed step of the first test run.
  ION="$(ls "${AMGEN}"/results/lrp2/run_test/work/a1/430a7e*/ionquant/IonQuant-1.17.3.jar)"

  # Build in a temporary folder and rename at the end, so LRP2 never sees a
  # half-finished one. Check that the copy is identical and intact.
  TMP="${TOOLS}_tmp_${SLURM_JOB_ID:?Submit with sbatch}"
  mkdir -p "${TMP}/msfragger" "${TMP}/ionquant" "${TMP}/diatracer"
  cp "${ION}" "${TMP}/ionquant/"
  cmp "${ION}" "${TMP}/ionquant/IonQuant-1.17.3.jar"
  unzip -tq "${TMP}/ionquant/IonQuant-1.17.3.jar"

  # The versions file LRP2 expects.
  printf '%s\n' '"SHEYNKMANLAB_LRP2:LRP2:PROTEOMICS:FRAGPIPE_AUTHENTICATE":' \
    '    msfragger: 4.4.1' '    ionquant: 1.17.3' '    diatracer: 2.2.1' > "${TMP}/versions.yml"
  mv "${TMP}" "${TOOLS}"
  echo "IonQuant ready: ${TOOLS}"
fi

# Install one tool's .jar from a zip downloaded by hand.
# Arguments: folder, .jar name, program file FragPipe looks for, zip, and an
# older .jar to remove (LRP2 must find exactly one per tool).
install_jar() {
  local dir="${TOOLS}/$1" jar="$2" class="$3" zip="$4" old="$5" in_zip
  if [ -s "${dir}/${jar}" ]; then echo "Already there: ${dir}/${jar}"; return 0; fi
  [ -n "${zip}" ] || { echo "${jar} is not installed: set its zip (see the top of this script)" >&2; return 1; }
  [ -s "${zip}" ] || { echo "Zip not found: ${zip}" >&2; return 1; }

  # Take the .jar out of the zip, under a temporary name.
  in_zip="$(unzip -Z1 "${zip}" | awk -F/ -v jar="${jar}" '$NF == jar')"
  [ -n "${in_zip}" ] || { echo "No ${jar} in ${zip}" >&2; return 1; }
  unzip -p "${zip}" "${in_zip}" > "${dir}/${jar}.part" || return 1

  # Check that it is intact and is the right program, then put it in place.
  unzip -tq "${dir}/${jar}.part" || return 1
  [ -n "$(unzip -Z1 "${dir}/${jar}.part" | awk -F/ -v class="${class}" 'tolower($NF) == tolower(class)')" ] \
    || { echo "${jar} in ${zip} does not contain ${class}" >&2; return 1; }
  mv "${dir}/${jar}.part" "${dir}/${jar}"
  rm -f "${dir}/${old}"
  echo "Installed: ${dir}/${jar}"
}
install_jar msfragger MSFragger-4.4.1.jar MSFragger.class "${MSFRAGGER_ZIP:-}" MSFragger-4.5.jar
install_jar diatracer diaTracer-2.2.1.jar diaTracerMainClass.class "${DIATRACER_ZIP:-}" diaTracer-placeholder.jar

# Correct the versions file if an earlier version of this script wrote it.
sed -i -e 's/msfragger: 4\.5$/msfragger: 4.4.1/' -e 's/diatracer: placeholder$/diatracer: 2.2.1/' "${TOOLS}/versions.yml"

# --- 2. GENCODE references ---
# Download one file, resuming after each dropped connection, until its MD5 sum
# is right. Gives up after 50 tries.
fetch() {
  local url="$1" out="$2" md5="$3" try rc
  if [ -s "${out}" ]; then echo "Already there: ${out}"; return 0; fi
  for try in $(seq 1 50); do
    rc=0
    curl --fail --silent --show-error --location --connect-timeout 30 \
         --speed-limit 1000 --speed-time 60 -C - -o "${out}.part" "${url}" || rc=$?
    if [ -s "${out}.part" ] && echo "${md5}  ${out}.part" | md5sum --check --status; then
      mv "${out}.part" "${out}"; echo "Downloaded and verified after ${try} tries: ${out}"; return 0
    fi
    # Complete but wrong (0), or the server refuses to resume (22, 33, 36): start over.
    case "${rc}" in 0|22|33|36) rm -f "${out}.part" ;; esac
    sleep 5
  done
  echo "Could not download ${url}" >&2; return 1
}

# MD5 sums are from GENCODE's own MD5SUMS file for each release.
URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"
get_release() {
  local v="$1" md5_genome="$2" md5_gtf="$3" md5_protein="$4"
  local dir="${AMGEN}/annotation/gencode/v${v}"
  mkdir -p "${dir}"
  fetch "${URL}/release_${v}/GRCh38.primary_assembly.genome.fa.gz" "${dir}/GRCh38.primary_assembly.genome.fa.gz" "${md5_genome}"
  fetch "${URL}/release_${v}/gencode.v${v}.annotation.gtf.gz"      "${dir}/gencode.v${v}.annotation.gtf.gz"      "${md5_gtf}"
  fetch "${URL}/release_${v}/gencode.v${v}.pc_translations.fa.gz"  "${dir}/gencode.v${v}.pc_translations.fa.gz"  "${md5_protein}"

  # Nextflow settings that point LRP2 at these files. LRP2's own options for
  # local references (--local_reference_gtf/fasta) are not used, because they
  # leave the GENCODE proteins out of the search database.
  cat > "${dir}/lrp2_references.config" <<EOF
params {
    gtf   = '${dir}/gencode.v${v}.annotation.gtf.gz'
    fasta = '${dir}/GRCh38.primary_assembly.genome.fa.gz'
    gencode_refs {
        'GRCh38.p14.v${v}' {
            gtf           = '${dir}/gencode.v${v}.annotation.gtf.gz'
            fasta         = '${dir}/GRCh38.primary_assembly.genome.fa.gz'
            protein_fasta = '${dir}/gencode.v${v}.pc_translations.fa.gz'
        }
    }
}
EOF
  echo "References ready: ${dir}"
}
# Arguments: release, then the MD5 of the genome, annotation and protein files.
get_release 50 da1a11258be075cfa7af718162c894e7 2d273848c6068682fabea72fae4896a9 509a89a4c3bb8c594baac50d4d57e589
get_release 44 9c3fc2ca260a767530dddb0f26721a6b ee330cfe6d0654ba9b9cf434d5c1bfb1 03e5cf2313e06addf50641005a3a8062
echo "Setup complete"
