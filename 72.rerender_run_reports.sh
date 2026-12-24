#!/bin/bash
# Re-render the per-run QC reports with the current nextflow/bin/qc_report.Rmd,
# without re-running the pipeline. One Slurm job per run.
#
# Submitting is fine from the login node; the rendering runs on compute nodes.
#   bash 72.rerender_run_reports.sh             # every run that has a report
#   bash 72.rerender_run_reports.sh LK10 LK8    # only these runs
#
# The current HTML is kept as QC_report_<run>.before_<YYMMDD>.html, and is only
# replaced once the new one has rendered. The small summary CSVs in the run
# folder are rewritten by the report itself, as in the pipeline.

set -euo pipefail

PROJ=/scratch/users/nbartonicek/projects/amgen
RMD=${PROJ}/nextflow/bin/qc_report.Rmd
SAMPLES=${PROJ}/nextflow/conf/samples.csv
RESULTS=${PROJ}/results_nf
LOGS=${PROJ}/logs/rerender_run_reports

# ------------------------------------------------------------------
# Part 2, runs inside the Slurm job: render one run
# ------------------------------------------------------------------
if [[ "${1:-}" == "--render" ]]; then
  RUN=$2
  # Environment activation as in 69.submit_render_LK1-8.sh; conda's own
  # scripts use unset variables, so "set -u" is off while it runs
  set +u
  source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
  conda activate r_env
  set -u
  # conda sometimes fails quietly: stop if this is not r_env's R
  [[ "$(command -v Rscript)" == */envs/r_env/bin/Rscript ]] || { echo "r_env not active: $(command -v Rscript)" >&2; exit 1; }

  # Render a copy in a private folder, so parallel jobs don't share temp files
  WORK=${LOGS}/tmp_${RUN}_${SLURM_JOB_ID}
  mkdir -p "${WORK}"
  cp "${RMD}" "${WORK}/qc_report.Rmd"
  cd "${WORK}"
  Rscript -e "rmarkdown::render('qc_report.Rmd', params = list(run_id = '${RUN}', results_dir = '${RESULTS}'), output_file = 'QC_report_${RUN}.html')"

  # Only now touch the published report; never overwrite an existing backup
  NEW=${WORK}/QC_report_${RUN}.html
  OLD=${RESULTS}/${RUN}/QC_report_${RUN}.html
  [[ -s "${NEW}" ]] || { echo "No HTML was produced for ${RUN}" >&2; exit 1; }
  BACKUP=${OLD%.html}.before_$(date +%y%m%d).html
  if [[ -e "${OLD}" && ! -e "${BACKUP}" ]]; then cp -p "${OLD}" "${BACKUP}"; fi
  cp "${NEW}" "${OLD}"
  echo "DONE ${RUN}: ${OLD}"
  exit 0
fi

# ------------------------------------------------------------------
# Part 1: pick the runs and submit one job each
# ------------------------------------------------------------------
mkdir -p "${LOGS}"
N=0
while IFS=, read -r RUN SHORT REST; do
  [[ "${RUN}" == "run" || -z "${RUN}" ]] && continue
  # with names on the command line, take only those
  if [[ $# -gt 0 && " $* " != *" ${SHORT} "* ]]; then continue; fi
  # no report yet means the pipeline has not finished this run
  if [[ ! -e "${RESULTS}/${RUN}/QC_report_${RUN}.html" ]]; then
    echo "${SHORT}: skipped, no report yet"
    continue
  fi
  # same resources as QC_REPORT in nextflow.config
  JOB=$(sbatch --parsable -J "qcrep_${SHORT}" -p rhel_long --cpus-per-task=4 --mem=64G --time=06:00:00 \
    -o "${LOGS}/${SHORT}_%j.out" -e "${LOGS}/${SHORT}_%j.err" "${PROJ}/scripts/72.rerender_run_reports.sh" --render "${RUN}")
  echo "${SHORT}: job ${JOB}"
  N=$((N + 1))
done < "${SAMPLES}"
echo "${N} job(s) submitted. Logs: ${LOGS}"
[[ ${N} -gt 0 ]] || exit 1
