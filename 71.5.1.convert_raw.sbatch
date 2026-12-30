#!/bin/bash -l
#SBATCH --job-name=convert_raw
#SBATCH --partition=rhel_long
#SBATCH --time=04:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/convert_%A_%a.log
# 71.5.1. Convert the HBDN474 and HBDN557 raw mass spec files to mzML, the format
# DIA-NN can read on Linux. One small job per file, about 15 minutes each.
#
# The two HBDN206 files were already converted by LRP2. This uses the same program,
# container and setting as LRP2, so all eight files are treated the same way.
# Files that are already converted are skipped, so it is safe to submit again.
#
# Normally submitted together with 71.5; see the command at the top of that script.

# Same environment as 71.2, which provides singularity. Done before the strict
# settings, because the login profile may use unset variables.
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }

set -euo pipefail
command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

# The file this job converts: the array number picks one from the list.
SAMPLES=(HBDN474_1 HBDN474_2 HBDN474_3 HBDN474_4 HBDN557_1 HBDN557_2)
SAMPLE="${SAMPLES[${SLURM_ARRAY_TASK_ID:?Submit with sbatch, as a job array}]}"

AMGEN="/scratch/users/nbartonicek/projects/amgen"
RAW="${AMGEN}/proteome/WEHI/raw/P5830_${SAMPLE}.raw"
IMAGE="${AMGEN}/LRP2/work/singularity/docker.io-proteowizard-pwiz-skyline-i-agree-to-the-vendor-licenses-3.0.26121-ed8dc8a.img"
OUT="${AMGEN}/results/lrp2/mzml"

# Same naming as LRP2: patient, then the original file name.
NAME="${SAMPLE%_*}_P5830_${SAMPLE}.mzML"
for f in "${RAW}" "${IMAGE}"; do
  [ -s "${f}" ] || { echo "Missing input: ${f}" >&2; exit 1; }
done
if [ -s "${OUT}/${NAME}" ]; then echo "Already converted: ${OUT}/${NAME}"; exit 0; fi

# Work on a copy in a temporary folder, as LRP2 does, so the original raw file is
# never touched. The temporary folder is removed when the job ends.
mkdir -p "${OUT}"
WORK="$(mktemp -d "${OUT}/converting_${SAMPLE}_XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
command cp "${RAW}" "${WORK}/"
cd "${WORK}"

# Convert. "peakPicking" reduces each peak to a single point, as in LRP2.
env - PATH="${PATH}" singularity exec --no-home --pid -B "${AMGEN}" --disable-cache --userns \
  "${IMAGE}" /bin/bash -c "cd '${WORK}' && wine msconvert 'P5830_${SAMPLE}.raw' --outdir . --filter 'peakPicking true 1-'"

# A complete mzML file ends with this tag. Only then move it into place.
tail -c 200 "P5830_${SAMPLE}.mzML" | grep -q "</indexedmzML>" || { echo "Conversion incomplete: ${SAMPLE}" >&2; exit 1; }
mv "P5830_${SAMPLE}.mzML" "${OUT}/${NAME}"
echo "Finished: ${OUT}/${NAME}"
