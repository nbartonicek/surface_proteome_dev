#!/bin/bash

# ------------------------------------------------------------------
# Stage LK7 and LK8 FASTQs into raw/
#
# Symlinks the facility delivery (Pool-7-*, Pool-8-*) into the project's raw/
# tree under the LKn names the pipeline expects. Same two-step link as
# scripts/lab_archives/13.Run_report-LK-4/01.stage_fastqs_LK4_LK5.sh:
#
#   Pool-7-GEX_S1_R1_001.fastq.gz  ->  /pipeline/.../Pool-7-GEX_S1_R1_001.fastq.gz   (provenance)
#   LK7-GEX_S1_R1_001.fastq.gz     ->  Pool-7-GEX_S1_R1_001.fastq.gz                 (rename, relative)
#
# DIFFERENCES FROM THE LK4/LK5 DELIVERY
#
# - The facility now names the libraries "Hashing" and "Surface" instead of
#   "TotalSeqA-HTO" and "TotalSeqA-ADT". The pipeline (modules/cite_seq_count.nf)
#   hardcodes the TotalSeqA-HTO / TotalSeqA-ADT folder and file names, so they
#   are renamed here:
#       Pool-N-GEX      -> LKN-GEX
#       Pool-N-Hashing  -> LKN-TotalSeqA-HTO
#       Pool-N-Surface  -> LKN-TotalSeqA-ADT
# - LK7 and LK8 come from the same sequencing run (261126) but are processed as
#   separate pipeline runs. Each pool gets its own raw/ folder, named
#   <RUN>_LK7 / <RUN>_LK8, and that same name is its `run` value in
#   conf/samples.csv. The pipeline keys both inputs (raw/${run}) and outputs
#   (results_nf/${run}) on that value, so the two pools stay fully apart.
# - The S-numbers are not hardcoded. They are picked up by glob, and the script
#   stops unless exactly one R1 and one R2 match per library.
#
# LK9 (sample sheet "run 9") is not in this delivery.
#
# SAFE TO RE-RUN. Existing links are left alone, and every link is resolved
# at the end.
#
# Run on the cluster (sinteractive), where /pipeline is visible.
# ------------------------------------------------------------------

set -euo pipefail

PROJ=/scratch/users/nbartonicek/projects/amgen
RUN=261126_VH01624_526_222MGKGNX

PIPE=/pipeline/Runs/NextSeq/${RUN}/ProjectFolders/Project_Emily-Gruber
# one raw/ folder per pool; stage_library writes into raw/${RUN}_LK<N>
RAW=${PROJ}/raw

# link_source <absolute source> <destination dir> <basename>
# Records where the reads came from.
link_source() {
  local src="$1" dst_dir="$2" name="$3"
  if [[ ! -e "$src" ]]; then
    echo "MISSING SOURCE: $src" >&2
    return 1
  fi
  if [[ -L "${dst_dir}/${name}" ]]; then
    echo "  exists: ${name}"
  else
    ln -s "$src" "${dst_dir}/${name}"
    echo "  linked: ${name}"
  fi
}

# link_rename <destination dir> <existing basename> <new basename>
# The rename, relative so it resolves from inside the directory.
link_rename() {
  local dst_dir="$1" from="$2" to="$3"
  if [[ -L "${dst_dir}/${to}" ]]; then
    echo "  exists: ${to}"
  else
    ln -s "$from" "${dst_dir}/${to}"
    echo "  renamed: ${to} -> ${from}"
  fi
}

# stage_library <pool number> <facility library> <pipeline library>
# e.g. stage_library 7 Hashing TotalSeqA-HTO
# Finds the single R1/R2 pair in Sample_Pool-N-<facility library>/ and links it
# into Sample_LKN-<pipeline library>/ under both names.
stage_library() {
  local n="$1" fac="$2" pip="$3"
  local src_dir="${PIPE}/Sample_Pool-${n}-${fac}"
  local dst_dir="${RAW}/${RUN}_LK${n}/Sample_LK${n}-${pip}"
  mkdir -p "${dst_dir}"
  echo "LK${n} ${pip} (from Pool-${n}-${fac}):"
  for R in R1 R2; do
    # exactly one file per read is expected; anything else (lanes split, reruns) needs a look first
    local hits=( "${src_dir}"/Pool-${n}-${fac}_S*_${R}_001.fastq.gz )
    if [[ ${#hits[@]} -ne 1 || ! -e "${hits[0]}" ]]; then
      echo "EXPECTED ONE ${R} FILE IN ${src_dir}, FOUND: ${hits[*]}" >&2
      return 1
    fi
    local src_name; src_name=$(basename "${hits[0]}")
    # swap only the library prefix, keeping the S-number and read suffix
    local new_name="LK${n}-${pip}${src_name#Pool-${n}-${fac}}"
    link_source "${hits[0]}" "${dst_dir}" "${src_name}"
    link_rename "${dst_dir}" "${src_name}" "${new_name}"
  done
}

# ------------------------------------------------------------------
# LK7 and LK8 - all three libraries each, from 261126
# ------------------------------------------------------------------

for N in 7 8; do
  echo "=== LK${N} ==="
  stage_library ${N} GEX     GEX
  stage_library ${N} Hashing TotalSeqA-HTO
  stage_library ${N} Surface TotalSeqA-ADT
  echo
done

# ------------------------------------------------------------------
# Verify - a broken link here becomes a confusing Cell Ranger error later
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
done < <(find "${RAW}/${RUN}_LK7" "${RAW}/${RUN}_LK8" -type l)

echo "links checked: ${TOTAL}, broken: ${BROKEN}"

if [[ ${BROKEN} -gt 0 ]]; then
  echo "Fix the broken links before running the pipeline." >&2
  exit 1
fi

# Final layout, to compare against raw/260903_VH01624_488_222LJHVNX (LK6)
echo
echo "=== Layout ==="
ls -l "${RAW}/${RUN}"_LK*/Sample_LK*/LK*

# No read counting here: decompressing the GEX files takes a long time, and
# Cell Ranger / CITE-seq-Count report read counts early in the pipeline anyway.
