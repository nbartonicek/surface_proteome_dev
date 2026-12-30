#!/bin/bash
# Submit the LK1-8 render chain to Slurm as dependent jobs.
#
#   36.1 DSB slim caches + biotin check   ─┐
#   32.1 joint Harmony UMAP ─> 34.1 HSC/LMPP ─┤
#   40.2 oncoprint table                   ─┴─> 40.3 cohort/TP53 ─> 44.1 stem/progenitor
#
# 50.7 is NOT submitted: its named_groups param has to be filled in from the
# 44.1 cluster composition first (it stops on purpose while NULL).
#
# Usage (submitting is fine from the login node; the work runs on compute nodes):
#   bash 69.submit_render_LK1-8.sh
# Start part-way through, e.g. if 36.1/32.1/34.1/40.2 already rendered:
#   START_AT=40.3 bash 69.submit_render_LK1-8.sh
# Make every submitted job also wait for jobs already queued (colon-separated IDs):
#   START_AT=40.3 AFTER=29958229 bash 69.submit_render_LK1-8.sh

set -euo pipefail

# Project paths; logs go outside scripts/
PROJ=/scratch/users/nbartonicek/projects/amgen
SCRIPTS=${PROJ}/scripts
LOGS=${PROJ}/logs/render_LK1-8
PARTITION=rhel_long
START_AT=${START_AT:-36.1}
AFTER=${AFTER:-}
mkdir -p "${LOGS}"

# Environment activation copied from 29d.velocity_plots.sh
ACTIVATE="source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh && conda activate r_env"

# Order of steps, used only to decide what to skip with START_AT
ORDER=(36.1 32.1 34.1 40.2 40.3 44.1)
skip() {  # true if step $1 comes before START_AT
  local s
  for s in "${ORDER[@]}"; do
    [[ $s == "$START_AT" ]] && return 1
    [[ $s == "$1" ]] && return 0
  done
  return 1
}

# Submit one Rmd render; args: step, Rmd file, mem, time, cpus, dependency job IDs...
# Prints the job ID (empty if skipped)
submit() {
  local step=$1 rmd=$2 mem=$3 time=$4 cpus=$5; shift 5
  if skip "$step"; then echo ""; return; fi
  local deps=() d
  for d in "$@" ${AFTER//:/ }; do [[ -n $d ]] && deps+=("$d"); done
  local dep_opt=()
  if (( ${#deps[@]} )); then
    dep_opt=(--dependency="afterok:$(IFS=:; echo "${deps[*]}")" --kill-on-invalid-dep=yes)
  fi
  sbatch --parsable -J "r${step}_LK1-8" -p "${PARTITION}" \
    --mem="${mem}" --time="${time}" --cpus-per-task="${cpus}" \
    -o "${LOGS}/${step}_%j.out" -e "${LOGS}/${step}_%j.err" --mail-type=FAIL \
    ${dep_opt[@]+"${dep_opt[@]}"} \
    --wrap="bash -c '${ACTIVATE} && cd ${SCRIPTS} && Rscript -e \"rmarkdown::render(\\\"${rmd}\\\")\"'"
}

# Check every Rmd exists before submitting anything
for f in 36.1.DSB_normalisation_LK1-8.Rmd 32.1.joint_umap_LK1-8.Rmd 34.1.hsc_lmpp_umap_LK1-8.Rmd \
         40.2.oncoprint_LK1-8.Rmd 40.3.cohort_oncoprint_biotin_TP53_LK1-8.Rmd 44.1.stem_progenitor_umap_LK1-8.Rmd; do
  [[ -f ${SCRIPTS}/$f ]] || { echo "Missing ${SCRIPTS}/$f" >&2; exit 1; }
done

# Submit the chain; skipped steps return "" and drop out of the dependency lists
J36=$(submit 36.1 36.1.DSB_normalisation_LK1-8.Rmd             64G  12:00:00 4)
J32=$(submit 32.1 32.1.joint_umap_LK1-8.Rmd                   128G 12:00:00 8)
J34=$(submit 34.1 34.1.hsc_lmpp_umap_LK1-8.Rmd                 64G  08:00:00 4 "$J32")
J402=$(submit 40.2 40.2.oncoprint_LK1-8.Rmd                    16G  02:00:00 2)
J403=$(submit 40.3 40.3.cohort_oncoprint_biotin_TP53_LK1-8.Rmd 128G 24:00:00 8 "$J36" "$J32" "$J34" "$J402")
J44=$(submit 44.1 44.1.stem_progenitor_umap_LK1-8.Rmd          128G 12:00:00 8 "$J403")

# Summary of what was submitted
printf '%-5s %s\n' 36.1 "${J36:-skipped}" 32.1 "${J32:-skipped}" 34.1 "${J34:-skipped}" \
  40.2 "${J402:-skipped}" 40.3 "${J403:-skipped}" 44.1 "${J44:-skipped}"
echo "Logs: ${LOGS}"
echo "50.7 not submitted: set named_groups from the 44.1 clusters first."
