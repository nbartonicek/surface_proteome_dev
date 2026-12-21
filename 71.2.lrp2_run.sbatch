#!/bin/bash -l
#SBATCH --job-name=lrp2
#SBATCH --partition=rhel_long
#SBATCH --time=36:00:00
#SBATCH --mem=40G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/lrp2_%j.log
# 71.2. Run LRP2 (Schertzer et al. 2026) with its default "novel" filters.
# This job only steers Nextflow; LRP2 submits the heavy steps as its own jobs.
#
# MODE sets what is run. Do them in this order:
#   test     LRP2's own small DIA example, to check the installation
#   HBDN206  our transcripts + the 2 HBDN206 mass spec files
#   all      our transcripts + all 8 mass spec files (reuses finished steps)
#
# Before the first run:
#   - LRP2 cloned to a folder of your choice (LRP2_DIR) at the pinned commit:
#       git clone https://github.com/sheynkman-lab/LRP2.git && cd LRP2 && git checkout 9825c3f8e0
#     (newer than release v2.0.0, which lacks the DIA test and a fix for
#     transcripts that share a junction chain, as Bambu transcripts can)
#   - 71.0 and 71.1 finished (not needed for MODE=test)
#   - FragPipe academic licence accepted and a 6-digit token requested (see the
#     LRP2 README). The token expires quickly, so request it just before
#     submitting. It is only needed until the FragPipe tools are downloaded.
#
# Submit from amgen/scripts:
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=test,FRAGPIPE_TOKEN=123456 71.2.lrp2_run.sbatch
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=HBDN206 71.2.lrp2_run.sbatch
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=all 71.2.lrp2_run.sbatch
# If a run stops, submit the same line again: it continues where it stopped.

# Nextflow environment, as in amgen/nextflow/run_nextflow.sh ("bash -l" above
# loads the login profile, which provides mamba). Done before the strict
# settings, because the profile may use unset variables.
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }

set -euo pipefail

# Required settings: no defaults, so the LRP2 copy and the mode are explicit.
: "${LRP2_DIR:?Set LRP2_DIR to the LRP2 folder (full path)}"
: "${MODE:?Set MODE to test, HBDN206 or all}"
[ -f "${LRP2_DIR}/main.nf" ] || { echo "No main.nf in ${LRP2_DIR}" >&2; exit 1; }
command -v nextflow    >/dev/null || { echo "nextflow not found" >&2; exit 1; }
command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

# Only run the LRP2 version these scripts were written for.
LRP2_COMMIT="9825c3f8e0"
HEAD_COMMIT="$(git -C "${LRP2_DIR}" rev-parse HEAD)"
[[ "${HEAD_COMMIT}" == "${LRP2_COMMIT}"* ]] || { echo "LRP2 is at ${HEAD_COMMIT}, expected ${LRP2_COMMIT}" >&2; exit 1; }

# The FragPipe tools are downloaded once into the LRP2 folder. Until they are
# there, a token is required.
TOKEN_ARGS=()
if ! ls "${LRP2_DIR}"/fragpipe_tools/msfragger/MSFragger*.jar >/dev/null 2>&1; then
  : "${FRAGPIPE_TOKEN:?FragPipe tools not downloaded yet: set FRAGPIPE_TOKEN}"
  TOKEN_ARGS=(--fragpipe_token "${FRAGPIPE_TOKEN}")
fi

# Input and output folders. HBDN206 and all share one work folder, so the
# transcript steps are not repeated.
RESULTS="/scratch/users/nbartonicek/projects/amgen/results/lrp2"
INPUT="${RESULTS}/input"

# Settings for each mode. Our runs use GENCODE v44, the release our transcripts
# were built with (LRP2 defaults to v50).
# The dataset name is the same for HBDN206 and all, so that finished transcript
# steps can be reused.
case "${MODE}" in
  test)
    RUN_DIR="${RESULTS}/run_test"
    PROFILE="test_dia,singularity,slurm"
    RUN_ARGS=(--outdir "${RESULTS}/test")
    ;;
  HBDN206|all)
    RUN_DIR="${RESULTS}/run_default_filters"
    PROFILE="singularity,slurm"
    SHEET="${INPUT}/samplesheet_${MODE}.csv"
    for f in "${SHEET}" "${INPUT}/isoforms.lrp2.gtf.gz" "${INPUT}/counts.lrp2.tsv"; do
      [ -s "${f}" ] || { echo "Missing input (run 71.1 first): ${f}" >&2; exit 1; }
    done
    # Every raw file named in the sample sheet must exist.
    while IFS=, read -r _ path _ type _; do
      if [ "${type}" = "protein" ] && [ ! -s "${path}" ]; then
        echo "Missing raw file (run 71.0 first): ${path}" >&2; exit 1
      fi
    done < "${SHEET}"
    RUN_ARGS=(--input "${SHEET}"
              --S2_custom_gtf "${INPUT}/isoforms.lrp2.gtf.gz"
              --S2_custom_counts "${INPUT}/counts.lrp2.tsv"
              --genome GRCh38.p14.v44
              --protein_search fragpipe
              --dataset_name amgen
              --outdir "${RESULTS}/default_filters_${MODE}")
    ;;
  *)
    echo "MODE must be test, HBDN206 or all, not '${MODE}'" >&2; exit 1
    ;;
esac

# Record the versions used, then run. Nextflow keeps its log and work files in
# the folder it is started from.
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"
echo "LRP2 commit: ${HEAD_COMMIT}"
nextflow -version
nextflow run "${LRP2_DIR}" \
  -profile "${PROFILE}" \
  -work-dir "${RUN_DIR}/work" \
  -resume \
  --hpc_queue rhel_long \
  "${RUN_ARGS[@]}" \
  ${TOKEN_ARGS[@]+"${TOKEN_ARGS[@]}"}
