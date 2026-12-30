#!/bin/bash

# ------------------------------------------------------------------
# Stage LK9 FASTQs into raw/
#
# Symlinks the facility delivery (Pool-9-*) into the project's raw/ tree under
# the LK9 names the pipeline expects. Same two-step link as
# 0b.stage_fastqs_LK10_LK11.sh:
#
#   Pool-9-GEX_S1_R1_001.fastq.gz  ->  /pipeline/.../Pool-9-GEX_S1_R1_001.fastq.gz  (provenance)
#   LK9-GEX_S1_R1_001.fastq.gz     ->  Pool-9-GEX_S1_R1_001.fastq.gz                (rename, relative)
#
# Libraries are renamed because modules/cite_seq_count.nf hardcodes the names:
#       Pool-9-GEX   -> LK9-GEX
#       Pool-9-HASH  -> LK9-TotalSeqA-HTO
#       Pool-9-EPI   -> LK9-TotalSeqA-ADT   (EPI = surface antibodies)
#
# This sequencing run holds one pool, so raw/ uses the plain run name, as for
# LK1 to LK6. The same name is the `run` value in conf/samples.csv.
#
# SAFE TO RE-RUN. Existing links are left alone, and every link is resolved
# at the end.
#
# Run on the cluster (sinteractive), where /pipeline is visible.
# ------------------------------------------------------------------

set -euo pipefail

PROJ=/scratch/users/nbartonicek/projects/amgen
RUN=261222_VH01624_540_222N5WMNX
N=9

PIPE=/pipeline/Runs/NextSeq/${RUN}/ProjectFolders/Project_Emily-Gruber
RAW=${PROJ}/raw

# The run folder must be reachable before anything is created
if [[ ! -d "${PIPE}" ]]; then
  echo "SOURCE FOLDER NOT FOUND: ${PIPE}" >&2
  exit 1
fi

# find_source <facility library> <R1|R2>
# Prints the single matching FASTQ. Anything other than one match (lanes split,
# reruns) stops the script, because CITE-seq-Count takes one file per read.
find_source() {
  local fac="$1" R="$2"
  local src_dir="${PIPE}/Sample_Pool-${N}-${fac}"
  local hits=( "${src_dir}"/Pool-${N}-${fac}_S*_${R}_001.fastq.gz )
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

# stage_library <facility library> <pipeline library>
# e.g. stage_library HASH TotalSeqA-HTO
stage_library() {
  local fac="$1" pip="$2"
  local dst_dir="${RAW}/${RUN}/Sample_LK${N}-${pip}"
  local R src src_name
  mkdir -p "${dst_dir}"
  echo "LK${N} ${pip} (from Pool-${N}-${fac}):"
  for R in R1 R2; do
    src=$(find_source "${fac}" "${R}")
    src_name=$(basename "${src}")
    # provenance link, then the rename: only the library prefix changes
    link_once "${src}" "${dst_dir}" "${src_name}"
    link_once "${src_name}" "${dst_dir}" "LK${N}-${pip}${src_name#Pool-${N}-${fac}}"
  done
}

# Check all 6 source files first, so a missing one leaves nothing half-staged
for FAC in GEX HASH EPI; do
  for R in R1 R2; do
    SRC=$(find_source "${FAC}" "${R}")
    echo "found: ${SRC}"
  done
done
echo

# Link the three libraries
stage_library GEX  GEX
stage_library HASH TotalSeqA-HTO
stage_library EPI  TotalSeqA-ADT
echo

# Verify: 12 links expected (3 libraries x 2 reads x 2 links)
echo "=== Verifying every link resolves ==="
BROKEN=0
TOTAL=0
while IFS= read -r link; do
  TOTAL=$((TOTAL + 1))
  if [[ ! -e "$link" ]]; then
    echo "BROKEN: $link -> $(readlink "$link")"
    BROKEN=$((BROKEN + 1))
  fi
done < <(find "${RAW}/${RUN}" -type l)

echo "links checked: ${TOTAL} (expected 12), broken: ${BROKEN}"
if [[ ${BROKEN} -gt 0 || ${TOTAL} -ne 12 ]]; then
  echo "Fix the links before running the pipeline." >&2
  exit 1
fi

# Final layout, to compare against LK10
echo
ls -l "${RAW}/${RUN}"/Sample_LK9*/LK9*
