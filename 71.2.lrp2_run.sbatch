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
#   HBDN206_novel_genes, all_novel_genes
#            the same, but also searching novel genes, which the original LRP2
#            always drops (sheynkman-lab/LRP2 issue 193). Needs our modified copy,
#            amgen/LRP2_novel_genes, and has its own work and output folders.
#
# Before the first run:
#   - LRP2 cloned to a folder of your choice (LRP2_DIR) at the pinned commit:
#       git clone https://github.com/sheynkman-lab/LRP2.git && cd LRP2 && git checkout 9825c3f8e0
#     (newer than release v2.0.0, which lacks the DIA test and a fix for
#     transcripts that share a junction chain, as Bambu transcripts can)
#   - 71.1.1 finished (FragPipe tools and GENCODE references)
#   - 71.0 and 71.1 finished (not needed for MODE=test)
#
# Submit from amgen/scripts:
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=test 71.2.lrp2_run.sbatch
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=HBDN206 71.2.lrp2_run.sbatch
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2,MODE=all 71.2.lrp2_run.sbatch
#   sbatch --export=ALL,LRP2_DIR=/path/to/LRP2_novel_genes,MODE=HBDN206_novel_genes 71.2.lrp2_run.sbatch
# If a run stops, submit the same line again: it continues where it stopped.

# Nextflow environment, as in amgen/nextflow/run_nextflow.sh ("bash -l" above
# loads the login profile, which provides mamba). Done before the strict
# settings, because the profile may use unset variables.
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }

set -euo pipefail

# Required settings: no defaults, so the LRP2 copy and the mode are explicit.
: "${LRP2_DIR:?Set LRP2_DIR to the LRP2 folder (full path)}"
: "${MODE:?Set MODE to test, HBDN206, all, HBDN206_novel_genes or all_novel_genes}"
[ -f "${LRP2_DIR}/main.nf" ] || { echo "No main.nf in ${LRP2_DIR}" >&2; exit 1; }
command -v nextflow    >/dev/null || { echo "nextflow not found" >&2; exit 1; }
command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

# Only run the LRP2 version these scripts were written for.
LRP2_COMMIT="9825c3f8e0"
HEAD_COMMIT="$(git -C "${LRP2_DIR}" rev-parse HEAD)"
[[ "${HEAD_COMMIT}" == "${LRP2_COMMIT}"* ]] || { echo "LRP2 is at ${HEAD_COMMIT}, expected ${LRP2_COMMIT}" >&2; exit 1; }

# The mode must match the LRP2 copy: novel genes need the modified one, and the
# other modes must use the original, so the two sets of results are never mixed up.
SAMPLES="${MODE%_novel_genes}"
HAS_OPTION=no
if grep -q "keep_novel_genes" "${LRP2_DIR}/nextflow.config"; then HAS_OPTION=yes; fi
if [ "${SAMPLES}" != "${MODE}" ]; then
  [ "${HAS_OPTION}" = "yes" ] || { echo "${MODE} needs the modified LRP2 (amgen/LRP2_novel_genes)" >&2; exit 1; }
else
  [ "${HAS_OPTION}" = "no" ] || { echo "${MODE} needs the original LRP2, not the modified copy" >&2; exit 1; }
fi

# The FragPipe tools must be in place, in versions that work with FragPipe 24.0,
# so LRP2 skips its own download of the latest ones. The modified copy shares the
# tools and containers installed with the original.
ORIGINAL="/scratch/users/nbartonicek/projects/amgen/LRP2"
TOOLS_DIR="${LRP2_DIR}/fragpipe_tools"
if [ "${HAS_OPTION}" = "yes" ]; then
  TOOLS_DIR="${ORIGINAL}/fragpipe_tools"
  mkdir -p "${LRP2_DIR}/work"
  [ -e "${LRP2_DIR}/work/singularity" ] || ln -s "${ORIGINAL}/work/singularity" "${LRP2_DIR}/work/singularity"
fi
for JAR in msfragger/MSFragger-4.4.1.jar diatracer/diaTracer-2.2.1.jar; do
  [ -s "${TOOLS_DIR}/${JAR}" ] || { echo "${JAR} not set up: run 71.1.1 first" >&2; exit 1; }
done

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
    RELEASE=50
    PROFILE="test_dia,singularity,slurm"
    RUN_ARGS=(--outdir "${RESULTS}/test")
    ;;
  HBDN206|all|HBDN206_novel_genes|all_novel_genes)
    # Separate folders, so the finished run with the original LRP2 stays as it is.
    FILTERS="default_filters"
    EXTRA_ARGS=()
    if [ "${HAS_OPTION}" = "yes" ]; then
      FILTERS="novel_genes"
      EXTRA_ARGS=(--keep_novel_genes --fragpipe_tools_dir "${TOOLS_DIR}")
    fi
    RUN_DIR="${RESULTS}/run_${FILTERS}"
    RELEASE=44
    PROFILE="singularity,slurm"
    SHEET="${INPUT}/samplesheet_${SAMPLES}.csv"
    for f in "${SHEET}" "${INPUT}/isoforms.lrp2.gtf.gz" "${INPUT}/counts.lrp2.tsv"; do
      [ -s "${f}" ] || { echo "Missing input (run 71.1 first): ${f}" >&2; exit 1; }
    done

    # Two things in our transcript file stop LRP2: it crashes at start-up on a
    # gzipped file (a bug in its main.nf, line 170), and it does not allow
    # underscores in gene IDs. So give it an unzipped copy in which novel genes
    # are named LK6-BambuGene7921 instead of LK6_BambuGene7921. Made once, under
    # a temporary name first, so a half-written copy is never used.
    GTF="${INPUT}/isoforms.lrp2.renamed_genes.gtf"
    if [ ! -s "${GTF}" ]; then
      gzip -dc "${INPUT}/isoforms.lrp2.gtf.gz" \
        | sed -E 's/(gene_id "LK[0-9]+)_BambuGene/\1-BambuGene/' > "${GTF}.part"
      mv "${GTF}.part" "${GTF}"
    fi

    # Stop now, not 25 minutes into the run, if any ID still has an underscore.
    if grep -qE '(gene_id|transcript_id) "[^"]*_' "${GTF}"; then
      echo "Underscore left in a gene or transcript ID: ${GTF}" >&2; exit 1
    fi

    # Every raw file named in the sample sheet must exist.
    while IFS=, read -r _ path _ type _; do
      if [ "${type}" = "protein" ] && [ ! -s "${path}" ]; then
        echo "Missing raw file (run 71.0 first): ${path}" >&2; exit 1
      fi
    done < "${SHEET}"
    RUN_ARGS=(--input "${SHEET}"
              --S2_custom_gtf "${GTF}"
              --S2_custom_counts "${INPUT}/counts.lrp2.tsv"
              --genome GRCh38.p14.v44
              --protein_search fragpipe
              --dataset_name amgen
              --outdir "${RESULTS}/${FILTERS}_${SAMPLES}"
              ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"})
    ;;
  *)
    echo "MODE must be test, HBDN206, all, HBDN206_novel_genes or all_novel_genes, not '${MODE}'" >&2; exit 1
    ;;
esac

# Local GENCODE files (71.1.1). Check that LRP2 will really use them, rather
# than download its own copies.
REF_DIR="/scratch/users/nbartonicek/projects/amgen/annotation/gencode/v${RELEASE}"
REF_CONFIG="${REF_DIR}/lrp2_references.config"
[ -s "${REF_CONFIG}" ] || { echo "References not set up: run 71.1.1 first" >&2; exit 1; }
SETTINGS="$(nextflow -c "${REF_CONFIG}" config "${LRP2_DIR}" -profile "${PROFILE}" -flat)"
for want in "params.gtf = '${REF_DIR}/gencode.v${RELEASE}.annotation.gtf.gz'" \
            "params.fasta = '${REF_DIR}/GRCh38.primary_assembly.genome.fa.gz'" \
            "protein_fasta = '${REF_DIR}/gencode.v${RELEASE}.pc_translations.fa.gz'"; do
  grep -qF "${want}" <<< "${SETTINGS}" || { echo "LRP2 did not pick up: ${want}" >&2; exit 1; }
done

# Record the versions used, then run. Nextflow keeps its log and work files in
# the folder it is started from.
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"
# LRP2's test sample sheet uses paths relative to the folder it is started from.
if [ "${MODE}" = "test" ]; then ln -sfn "${LRP2_DIR}/test_data" test_data; fi

# Memory for the FragPipe search in our own runs. LRP2 asks for 500 GB, then
# 1,000 GB on a retry. The long_partition limit is 1,024 GB over all of a
# user's jobs, so 1,000 GB could never start next to this job (40 GB), and
# 500 GB could not start next to a 512 GB weekly_nf job. LRP2 also switches off
# retries for FragPipe, so switch one back on for when the job is killed for
# using too much memory (exit code 137). LRP2's test sets its own, smaller limits.
CONFIGS=(-c "${REF_CONFIG}")
if [ "${MODE}" != "test" ]; then
  cat > lrp2_memory.config <<'EOC'
process {
    withName: 'FRAGPIPE' {
        memory        = { task.attempt == 1 ? 360.GB : 740.GB }
        errorStrategy = { task.exitStatus == 137 ? 'retry' : 'finish' }
        maxRetries    = 1
    }
}
EOC
  CONFIGS+=(-c "${RUN_DIR}/lrp2_memory.config")
fi

echo "LRP2 commit: ${HEAD_COMMIT}"
# Keep a record of our changes to LRP2 next to the run that used them.
if [ "${HAS_OPTION}" = "yes" ]; then
  git -C "${LRP2_DIR}" -c core.fileMode=false diff > "${RUN_DIR}/lrp2_changes.patch"
  [ -s "${RUN_DIR}/lrp2_changes.patch" ] || { echo "Could not record the LRP2 changes" >&2; exit 1; }
  echo "Modified LRP2: keeping novel genes, changes saved in ${RUN_DIR}/lrp2_changes.patch"
fi
nextflow -version
nextflow "${CONFIGS[@]}" run "${LRP2_DIR}" \
  -profile "${PROFILE}" \
  -work-dir "${RUN_DIR}/work" \
  -resume \
  --hpc_queue rhel_long \
  "${RUN_ARGS[@]}"
