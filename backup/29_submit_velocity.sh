#!/bin/bash
# 29_submit_velocity.sh
# Chains: velocyto (serial) -> export (single) -> scVelo (parallel)
# Usage: bash 29_submit_velocity.sh

NF_RESULTS="/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
SCRIPTS="/scratch/users/nbartonicek/projects/amgen/scripts"

mkdir -p "${SCRIPTS}/logs"

N_SAMPLES=$(ls -d "${NF_RESULTS}/01_cellranger"/*/ | wc -l)
ARRAY_RANGE="0-$((N_SAMPLES - 1))"

echo "Found ${N_SAMPLES} GEX sample(s). Array range: ${ARRAY_RANGE}"

JOB_A=$(sbatch --array="${ARRAY_RANGE}" --parsable "${SCRIPTS}/29a.velocyto.sh")
echo "Submitted 29a (velocyto): job ${JOB_A}"

JOB_B=$(sbatch --dependency=afterok:${JOB_A} --parsable "${SCRIPTS}/29b.export_for_scvelo.sh")
echo "Submitted 29b (export):   job ${JOB_B} (depends on ${JOB_A})"

JOB_C=$(sbatch --array="${ARRAY_RANGE}" --dependency=afterok:${JOB_B} --parsable "${SCRIPTS}/29c.scvelo.sh")
echo "Submitted 29c (scVelo):   job ${JOB_C} (depends on ${JOB_B})"

echo ""
echo "Monitor: squeue -u \$USER"
echo "Logs:    ${SCRIPTS}/logs/"
