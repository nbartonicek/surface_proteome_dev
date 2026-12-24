#!/bin/bash

# ------------------------------------------------------------------
# Run report: LK-4 - step 01
#
# Stages the LK4 and LK5 FASTQs out of the sequencing facility's delivery into
# the project's raw/ tree, renaming them from the facility's "Pool-N" naming to
# the project's "LKn" naming.
#
# WHY THIS EXISTS
#
# The facility delivers libraries named Pool-4-* and Pool-5-* under a project
# folder named for the submitter, not for us. The pipeline's samplesheet keys on
# sample_name = LK4-GEX / LK5-GEX, and Cell Ranger matches FASTQs by the
# --sample prefix, so the reads have to be reachable under the LKn name. Rather
# than copy hundreds of GB, everything is symlinked.
#
# THE TWO-STEP LINK IS DELIBERATE. For each library there are two links:
#
#   Pool-4-GEX_S3_R1_001.fastq.gz  ->  /pipeline/.../Pool-4-GEX_S3_R1_001.fastq.gz
#   LK4-GEX_S3_R1_001.fastq.gz     ->  Pool-4-GEX_S3_R1_001.fastq.gz
#
# The first records where the data actually came from; the second is the rename.
# Keeping both means the provenance stays visible in the directory listing
# instead of being buried in this script. The second link is relative, so it
# resolves from inside the directory and survives the tree being moved.
#
# THE THING MOST LIKELY TO CAUSE TROUBLE LATER
#
# LK4's libraries do not all come from the same sequencing run:
#
#   LK4 GEX + HTO  ->  260820_VH01624_484_222KYVGNX
#   LK4 ADT        ->  260825_VH01624_486_222LJKFNX   <-- different run
#
# The ADT is symlinked *into* the 260820 tree so the pipeline, which has one
# `run` per samplesheet row, sees a single coherent run. That is the right call
# for making it work, but it means the 260820 directory contains reads that were
# not sequenced in 260820, and nothing downstream will say so. If LK4's ADT ever
# looks different from its GEX in a way that tracks sequencing batch, this is
# why. LK5 has no such split - all three of its libraries come from 260825.
#
# Both runs also have an unhashed donor, like LK3: HBDN267 for LK4, AWEI486 for
# LK5. See conf/samples.csv - the empty slots in donor_ids are HTO positions
# that were not used.
#
# SAFE TO RE-RUN. Existing links are left alone rather than overwritten, and
# every link is resolved at the end so a broken one is reported rather than
# discovered later by Cell Ranger.
#
# Run on the cluster, where /pipeline is visible.
# ------------------------------------------------------------------

set -euo pipefail

PROJ=/scratch/users/nbartonicek/projects/amgen

PIPE1=/pipeline/Runs/NextSeq/260820_VH01624_484_222KYVGNX/ProjectFolders/Project_Emily-Gruber
PIPE2=/pipeline/Runs/NextSeq/260825_VH01624_486_222LJKFNX/ProjectFolders/Project_Emily-Gruber

BASE4=${PROJ}/raw/260820_VH01624_484_222KYVGNX
BASE5=${PROJ}/raw/260825_VH01624_486_222LJKFNX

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

# ------------------------------------------------------------------
# LK4 - GEX and HTO from 260820, ADT from 260825
# ------------------------------------------------------------------

echo "=== LK4 ==="
mkdir -p ${BASE4}/Sample_LK4-GEX \
         ${BASE4}/Sample_LK4-TotalSeqA-HTO \
         ${BASE4}/Sample_LK4-TotalSeqA-ADT

echo "LK4 GEX (from 260820):"
for R in R1 R2; do
  link_source "${PIPE1}/Sample_Pool-4-GEX/Pool-4-GEX_S3_${R}_001.fastq.gz" \
              "${BASE4}/Sample_LK4-GEX" "Pool-4-GEX_S3_${R}_001.fastq.gz"
  link_rename "${BASE4}/Sample_LK4-GEX" \
              "Pool-4-GEX_S3_${R}_001.fastq.gz" "LK4-GEX_S3_${R}_001.fastq.gz"
done

echo "LK4 HTO (from 260820):"
for R in R1 R2; do
  link_source "${PIPE1}/Sample_Pool-4-TotalSeqA-HTO/Pool-4-TotalSeqA-HTO_S4_${R}_001.fastq.gz" \
              "${BASE4}/Sample_LK4-TotalSeqA-HTO" "Pool-4-TotalSeqA-HTO_S4_${R}_001.fastq.gz"
  link_rename "${BASE4}/Sample_LK4-TotalSeqA-HTO" \
              "Pool-4-TotalSeqA-HTO_S4_${R}_001.fastq.gz" "LK4-TotalSeqA-HTO_S4_${R}_001.fastq.gz"
done

echo "LK4 ADT (from 260825 - DIFFERENT RUN, see header):"
for R in R1 R2; do
  link_source "${PIPE2}/Sample_Pool-4-TotalSeqA-ADT/Pool-4-TotalSeqA-ADT_S3_${R}_001.fastq.gz" \
              "${BASE4}/Sample_LK4-TotalSeqA-ADT" "Pool-4-TotalSeqA-ADT_S3_${R}_001.fastq.gz"
  link_rename "${BASE4}/Sample_LK4-TotalSeqA-ADT" \
              "Pool-4-TotalSeqA-ADT_S3_${R}_001.fastq.gz" "LK4-TotalSeqA-ADT_S3_${R}_001.fastq.gz"
done

# ------------------------------------------------------------------
# LK5 - everything from 260825
# ------------------------------------------------------------------

echo
echo "=== LK5 ==="
mkdir -p ${BASE5}/Sample_LK5-GEX \
         ${BASE5}/Sample_LK5-TotalSeqA-HTO \
         ${BASE5}/Sample_LK5-TotalSeqA-ADT

echo "LK5 GEX:"
for R in R1 R2; do
  link_source "${PIPE2}/Sample_Pool-5-GEX/Pool-5-GEX_S2_${R}_001.fastq.gz" \
              "${BASE5}/Sample_LK5-GEX" "Pool-5-GEX_S2_${R}_001.fastq.gz"
  link_rename "${BASE5}/Sample_LK5-GEX" \
              "Pool-5-GEX_S2_${R}_001.fastq.gz" "LK5-GEX_S2_${R}_001.fastq.gz"
done

echo "LK5 HTO:"
for R in R1 R2; do
  link_source "${PIPE2}/Sample_Pool-5-TotalSeqA-HTO/Pool-5-TotalSeqA-HTO_S5_${R}_001.fastq.gz" \
              "${BASE5}/Sample_LK5-TotalSeqA-HTO" "Pool-5-TotalSeqA-HTO_S5_${R}_001.fastq.gz"
  link_rename "${BASE5}/Sample_LK5-TotalSeqA-HTO" \
              "Pool-5-TotalSeqA-HTO_S5_${R}_001.fastq.gz" "LK5-TotalSeqA-HTO_S5_${R}_001.fastq.gz"
done

echo "LK5 ADT:"
for R in R1 R2; do
  link_source "${PIPE2}/Sample_Pool-5-TotalSeqA-ADT/Pool-5-TotalSeqA-ADT_S4_${R}_001.fastq.gz" \
              "${BASE5}/Sample_LK5-TotalSeqA-ADT" "Pool-5-TotalSeqA-ADT_S4_${R}_001.fastq.gz"
  link_rename "${BASE5}/Sample_LK5-TotalSeqA-ADT" \
              "Pool-5-TotalSeqA-ADT_S4_${R}_001.fastq.gz" "LK5-TotalSeqA-ADT_S4_${R}_001.fastq.gz"
done

# ------------------------------------------------------------------
# Verify - a broken link here becomes a confusing Cell Ranger error later
# ------------------------------------------------------------------

echo
echo "=== Verifying every link resolves ==="

BROKEN=0
TOTAL=0

for BASE in "${BASE4}" "${BASE5}"; do
  while IFS= read -r link; do
    TOTAL=$((TOTAL + 1))
    if [[ ! -e "$link" ]]; then
      echo "BROKEN: $link -> $(readlink "$link")"
      BROKEN=$((BROKEN + 1))
    fi
  done < <(find "${BASE}" -type l)
done

echo "links checked: ${TOTAL}, broken: ${BROKEN}"

if [[ ${BROKEN} -gt 0 ]]; then
  echo "Fix the broken links before running the pipeline." >&2
  exit 1
fi

# Read counts, so the staging can be sanity-checked against the facility's
# own numbers before committing a multi-hour Cell Ranger run.
echo
echo "=== Read counts (R1, from the LKn-named links) ==="
for BASE in "${BASE4}" "${BASE5}"; do
  for f in $(find "${BASE}" -name "LK*_R1_001.fastq.gz" | sort); do
    n=$(( $(zcat "$f" | wc -l) / 4 ))
    printf "%-70s %12d reads\n" "$(basename "$f")" "$n"
  done
done

echo
echo "Done. Samplesheet rows for these runs are already in nextflow/conf/samples.csv:"
echo "  260820_VH01624_484_222KYVGNX,LK4,LK4-GEX,4,;HBDN557;AWEI80;HBDN619,HBDN267"
echo "  260825_VH01624_486_222LJKFNX,LK5,LK5-GEX,4,AWEI474;;AWEI501;HBDN601,AWEI486"
