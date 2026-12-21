#!/bin/bash
#SBATCH --job-name=wehi_unzip
#SBATCH --partition=rhel_long
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/wehi_unzip_%j.log
# 71.0. Unzip the 8 WEHI mass spec files (Thermo .raw, DIA) for LRP2.
# Needs about 20 GB of free space. The zip is kept.
#
# Submit from amgen/scripts:  sbatch 71.0.lrp2_unzip_wehi_raw.sbatch

set -euo pipefail

# Input zip and final folder.
WEHI="/scratch/users/nbartonicek/projects/amgen/proteome/WEHI"
ZIP="${WEHI}/transfer_3677340_files_563b2be5.zip"
RAW="${WEHI}/raw"

# Stop if the zip is missing or the files were already unzipped.
[ -s "${ZIP}" ] || { echo "Zip not found: ${ZIP}" >&2; exit 1; }
[ ! -e "${RAW}" ] || { echo "Already exists: ${RAW}" >&2; exit 1; }

# Unzip into a temporary folder first, so an interrupted job never leaves
# half-written files in the final folder. unzip checks each file's checksum
# and fails if one is damaged.
TMP="${WEHI}/raw_unzipping_${SLURM_JOB_ID:?Submit with sbatch}"
mkdir "${TMP}"
unzip "${ZIP}" -d "${TMP}"

# Check that exactly the 8 expected files are there, then rename the folder.
for f in HBDN206_1 HBDN206_2 HBDN474_1 HBDN474_2 HBDN474_3 HBDN474_4 HBDN557_1 HBDN557_2; do
  [ -s "${TMP}/P5830_${f}.raw" ] || { echo "Missing: P5830_${f}.raw" >&2; exit 1; }
done
N=$(find "${TMP}" -type f -name '*.raw' | wc -l)
[ "${N}" -eq 8 ] || { echo "Expected 8 raw files, found ${N}" >&2; exit 1; }
mv "${TMP}" "${RAW}"
ls -l "${RAW}"
