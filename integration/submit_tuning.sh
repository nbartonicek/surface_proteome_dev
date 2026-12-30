#!/bin/bash
# ---------------------------------------------------------------------------
# submit_tuning.sh - score settings for the two cell maps (tune_maps.R) on a
# finished integration. Only needed when runs are added.
#
#   INTEGRATION_RUNS=LK1,LK2 bash submit_tuning.sh    a finished set of runs
# ---------------------------------------------------------------------------
set -euo pipefail

# Paths, partition and environment check as in submit_integration.sh.
PROJ=/scratch/users/nbartonicek/projects/amgen
HERE=${PROJ}/scripts/integration
LOGS=${PROJ}/logs/integration
ACTIVATE='source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh && conda activate r_env && [[ $(command -v Rscript) == */envs/r_env/bin/Rscript ]]'
if [[ -z ${INTEGRATION_RUNS:-} ]]; then echo "Set INTEGRATION_RUNS to a finished set of runs." >&2; exit 1; fi
export INTEGRATION_RUNS
mkdir -p "${LOGS}"

# submit <name> <memory> <cpus> <job to wait for, or empty> <command>
submit() {
  local dep=()
  [[ -n $4 ]] && dep=(--dependency="afterok:$4" --kill-on-invalid-dep=yes)
  sbatch --parsable -J "integ_$1" -p rhel_long --mem="$2" --time=12:00:00 --cpus-per-task="$3" --mail-type=FAIL \
    -o "${LOGS}/$1_%j.out" -e "${LOGS}/$1_%j.err" ${dep[@]+"${dep[@]}"} <<JOB
#!/bin/bash
${ACTIVATE} || { echo "r_env could not be activated" >&2; exit 1; }
cd "${HERE}" && $5
JOB
}

T1=$(submit tune_stem 64G 4 "" "Rscript tune_maps.R stem")
T2=$(submit tune_all 96G 4 "" "Rscript tune_maps.R all")
echo "Map scores: ${T1} ${T2}"
echo "Logs: ${LOGS}"
