#!/bin/bash
# ---------------------------------------------------------------------------
# submit_integration.sh - submit the whole integration to Slurm.
#
#   01 extract (one job per run) --> 02 RNA map, 03 joint DSB (x2), 04 stem map
#   --> 05 one object --> 06 copy number --> 07 biotin --> 08 HTML report
#
# Submitting from the login node is fine; all work runs on compute nodes.
#
#   bash submit_integration.sh                          all runs marked "yes"
#   INTEGRATION_RUNS=LK1,LK2,LK10 bash submit_integration.sh    only these runs
#   START_AT=05 bash submit_integration.sh              repeat from a step (01, 02, 05, 06 or 08;
#                                                       02 also repeats 03 and 04)
# ---------------------------------------------------------------------------
set -euo pipefail

# Project paths and Slurm partition, as in 69.submit_render_LK1-8.sh.
PROJ=/scratch/users/nbartonicek/projects/amgen
HERE=${PROJ}/scripts/integration
LOGS=${PROJ}/logs/integration
PARTITION=rhel_long
START_AT=${START_AT:-01}
case ${START_AT} in 01|02|05|06|08) ;; *) echo "START_AT must be 01, 02, 05, 06 or 08" >&2; exit 1 ;; esac
mkdir -p "${LOGS}"
cd "${HERE}"

# Environment: activated inside each job, then checked, because activation
# sometimes fails quietly and leaves another R in place.
ACTIVATE='source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh && conda activate r_env && [[ $(command -v Rscript) == */envs/r_env/bin/Rscript ]]'

# Runs to include: INTEGRATION_RUNS if given, else the runs marked "yes".
LIST=${PROJ}/annotation/integration_runs.csv
if [[ -n ${INTEGRATION_RUNS:-} ]]; then RUNS=${INTEGRATION_RUNS//,/ }; else RUNS=$(awk -F, 'NR > 1 && $3 == "yes" { print $1 }' "${LIST}" | xargs); fi

# Stop before submitting anything if a run is not finished.
missing=0
for r in ${RUNS}; do
  folder=$(awk -F, -v r="$r" '$1 == r { print $2 }' "${LIST}")
  f=${PROJ}/results_nf/${folder}/rds/11_final/${r}-GEX/rds/${r}_final.rds
  if [[ -z ${folder} || ! -s ${f} ]]; then echo "Not finished: ${r}  (${f})" >&2; missing=1; fi
done
if (( missing )); then echo "Nothing submitted. Wait for the pipeline, or choose runs with INTEGRATION_RUNS." >&2; exit 1; fi

# submit <name> <memory> <time> <cpus> <job IDs to wait for, colon-separated> <command>
# Prints the job ID.
submit() {
  local dep=()
  [[ -n $5 ]] && dep=(--dependency="afterok:$5" --kill-on-invalid-dep=yes)
  sbatch --parsable -J "integ_$1" -p "${PARTITION}" --mem="$2" --time="$3" --cpus-per-task="$4" --mail-type=FAIL \
    -o "${LOGS}/$1_%j.out" -e "${LOGS}/$1_%j.err" ${dep[@]+"${dep[@]}"} <<JOB
#!/bin/bash
${ACTIVATE} || { echo "r_env could not be activated" >&2; exit 1; }
cd "${HERE}" && $6
JOB
}

export INTEGRATION_RUNS=${INTEGRATION_RUNS:-}
W1=""; W2=""; W5=""; W6=""; W7=""

# 01: independent runs side by side.
if [[ ${START_AT} == 01 ]]; then
  for r in ${RUNS}; do W1=${W1:+${W1}:}$(submit "01_${r}" 32G 02:00:00 2 "" "Rscript 01.extract_run.R ${r}"); done
fi
# 02, 03 (two background versions) and 04 need only step 01, so they run at the same time.
if [[ ${START_AT} == 01 || ${START_AT} == 02 ]]; then
  W2=$(submit 02_rna 160G 12:00:00 8 "${W1}" "Rscript 02.integrate_rna.R")
  W2=${W2}:$(submit 03_dsb_empty 64G 12:00:00 2 "${W1}" "Rscript 03.joint_dsb.R empty")
  W2=${W2}:$(submit 03_dsb_report53 64G 12:00:00 2 "${W1}" "Rscript 03.joint_dsb.R report53")
  W2=${W2}:$(submit 04_stem 128G 12:00:00 8 "${W1}" "Rscript 04.stem_progenitor.R")
fi
if [[ ${START_AT} == 01 || ${START_AT} == 02 || ${START_AT} == 05 ]]; then W5=$(submit 05_finalise 128G 06:00:00 2 "${W2}" "Rscript 05.finalise.R"); fi
if [[ ${START_AT} != 08 ]]; then
  W6=$(submit 06_copy_number 96G 06:00:00 2 "${W5}" "Rscript 06.copy_number.R")
  W7=$(submit 07_biotin 96G 06:00:00 2 "${W6}" "Rscript 07.biotin.R")
fi
W8=$(submit 08_report 48G 04:00:00 2 "${W7}" "Rscript render_report.R")

echo "Runs:   ${RUNS}"
echo "Jobs:   ${W1:+${W1}:}${W2:+${W2}:}${W5:+${W5}:}${W6:+${W6}:}${W7:+${W7}:}${W8}"
echo "Logs:   ${LOGS}"
echo "Report: ${HERE}/integration_report_<runs>.html"
