#!/bin/bash

# ------------------------------------------------------------------
# Stage LK10 and LK11 FASTQs into raw/
#
# Symlinks the facility delivery (Pool-10-*, Pool-11-*) into the project's raw/
# tree under the LKn names the pipeline expects. Same two-step link as
# 0a.stage_fastqs_LK7_LK8.sh:
#
#   Pool-10-GEX_S1_R1_001.fastq.gz  ->  /pipeline/.../Pool-10-GEX_S1_R1_001.fastq.gz  (provenance)
#   LK10-GEX_S1_R1_001.fastq.gz     ->  Pool-10-GEX_S1_R1_001.fastq.gz                (rename, relative)
#
# DIFFERENCES FROM THE LK7/LK8 DELIVERY
#
# - The facility names the libraries "HASH" and "EPI" this time (LK7/LK8 had
#   "Hashing" and "Surface"). The pipeline (modules/cite_seq_count.nf) hardcodes
#   TotalSeqA-HTO / TotalSeqA-ADT, so they are renamed here:
#       Pool-N-GEX   -> LKN-GEX
#       Pool-N-HASH  -> LKN-TotalSeqA-HTO
#       Pool-N-EPI   -> LKN-TotalSeqA-ADT   (EPI = surface antibodies)
# - Both pools come from one sequencing run (261208) but are separate pipeline
#   runs. Each gets its own raw/ folder, <RUN>_LK10 / <RUN>_LK11, and that name
#   is its `run` value in conf/samples.csv.
# - All source files are checked before any folder or link is made.
#
# LK9 is not in this delivery.
#
# SAFE TO RE-RUN. Existing links are left alone, and every link is resolved
# at the end.
#
# Run on the cluster (sinteractive), where /pipeline is visible.
# ------------------------------------------------------------------

set -euo pipefail

PROJ=/scratch/users/nbartonicek/projects/amgen
RUN=261208_VH01624_532_222MJGTNX

# Project folder name is taken from the LK7/LK8 delivery; the script stops below if it differs
PIPE=/pipeline/Runs/NextSeq/${RUN}/ProjectFolders/Project_Emily-Gruber
RAW=${PROJ}/raw

# The run folder must be reachable before anything is created
if [[ ! -d "${PIPE}" ]]; then
  echo "SOURCE FOLDER NOT FOUND: ${PIPE}" >&2
  exit 1
fi

# find_source <pool number> <facility library> <R1|R2>
# Prints the single matching FASTQ. Anything other than one match (lanes split,
# reruns) stops the script, because CITE-seq-Count takes one file per read.
find_source() {
  local n="$1" fac="$2" R="$3"
  local src_dir="${PIPE}/Sample_Pool-${n}-${fac}"
  local hits=( "${src_dir}"/Pool-${n}-${fac}_S*_${R}_001.fastq.gz )
  if [[ ${#hits[@]} -ne 1 || ! -e "${hits[0]}" ]]; then
    echo "EXPECTED ONE ${R} FILE IN ${src_dir}, FOUND: ${hits[*]}" >&2
    return 1
  fi
  echo "${hits[0]}"
}

# link_once <target> <destination dir> <basename>
# Makes the link unless it is already there.
link_once() {
  local target="$1" dst_dir="$2" name="$3"
  if [[ -L "${dst_dir}/${name}" ]]; then
    echo "  exists: ${name}"
  else
    ln -s "${target}" "${dst_dir}/${name}"
    echo "  linked: ${name} -> ${target}"
  fi
}

# stage_library <pool number> <facility library> <pipeline library>
# e.g. stage_library 10 HASH TotalSeqA-HTO
stage_library() {
  local n="$1" fac="$2" pip="$3"
  local dst_dir="${RAW}/${RUN}_LK${n}/Sample_LK${n}-${pip}"
  local R src src_name
  mkdir -p "${dst_dir}"
  echo "LK${n} ${pip} (from Pool-${n}-${fac}):"
  for R in R1 R2; do
    src=$(find_source "${n}" "${fac}" "${R}")
    src_name=$(basename "${src}")
    # provenance link, then the rename: only the library prefix changes
    link_once "${src}" "${dst_dir}" "${src_name}"
    link_once "${src_name}" "${dst_dir}" "LK${n}-${pip}${src_name#Pool-${n}-${fac}}"
  done
}

# ------------------------------------------------------------------
# Check all 12 source files first, so a missing one leaves nothing half-staged
# ------------------------------------------------------------------

for N in 10 11; do
  for FAC in GEX HASH EPI; do
    for R in R1 R2; do
      SRC=$(find_source "${N}" "${FAC}" "${R}")
      echo "found: ${SRC}"
    done
  done
done
echo

# ------------------------------------------------------------------
# LK10 and LK11 - all three libraries each, from 261208
# ------------------------------------------------------------------

for N in 10 11; do
  echo "=== LK${N} ==="
  stage_library ${N} GEX  GEX
  stage_library ${N} HASH TotalSeqA-HTO
  stage_library ${N} EPI  TotalSeqA-ADT
  echo
done

# ------------------------------------------------------------------
# Verify - 24 links expected (2 pools x 3 libraries x 2 reads x 2 links)
# ------------------------------------------------------------------

echo "=== Verifying every link resolves ==="

BROKEN=0
TOTAL=0
while IFS= read -r link; do
  TOTAL=$((TOTAL + 1))
  if [[ ! -e "$link" ]]; then
    echo "BROKEN: $link -> $(readlink "$link")"
    BROKEN=$((BROKEN + 1))
  fi
done < <(find "${RAW}/${RUN}_LK10" "${RAW}/${RUN}_LK11" -type l)

echo "links checked: ${TOTAL} (expected 24), broken: ${BROKEN}"

if [[ ${BROKEN} -gt 0 || ${TOTAL} -ne 24 ]]; then
  echo "Fix the links before running the pipeline." >&2
  exit 1
fi

# Final layout, to compare against raw/261126_VH01624_526_222MGKGNX_LK7
echo
echo "=== Layout ==="
ls -l "${RAW}/${RUN}"_LK*/Sample_LK*/LK*
