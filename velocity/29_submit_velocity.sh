#!/bin/bash
# 29_submit_velocity.sh
# Chains: velocyto (serial per GEX run) -> export per donor (single job) -> scVelo (parallel per donor)
# Usage: bash 29_submit_velocity.sh

NF_RESULTS="/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS="/scratch/users/nbartonicek/projects/amgen/results/velocity"
SCRIPTS="/scratch/users/nbartonicek/projects/amgen/scripts/velocity"
SAMPLE="LK2-GEX"

mkdir -p "${SCRIPTS}/../logs"

N_SAMPLES=$(ls -d "${NF_RESULTS}/01_cellranger"/*/ | wc -l)
SAMPLE_ARRAY="0-$((N_SAMPLES - 1))"

echo "Found ${N_SAMPLES} GEX sample(s). Velocyto array: ${SAMPLE_ARRAY}"

JOB_A=$(sbatch --array="${SAMPLE_ARRAY}" --parsable "${SCRIPTS}/29a.velocyto.sh")
echo "Submitted 29a (velocyto): job ${JOB_A}"

JOB_B=$(sbatch --dependency=afterok:${JOB_A} --parsable "${SCRIPTS}/29b.export_for_scvelo.sh")
echo "Submitted 29b (export):   job ${JOB_B} (depends on ${JOB_A})"

# 29c array range is determined at submission time from the donor dirs written by 29b.
# Since we know there are 4 donors in LK2, hardcode N_DONORS=4 here.
# To make this dynamic, run 29b first and re-submit 29c manually.
N_DONORS=4
DONOR_ARRAY="0-$((N_DONORS - 1))"
echo "Donor array: ${DONOR_ARRAY} (${N_DONORS} donors)"

JOB_C=$(sbatch --array="${DONOR_ARRAY}" --dependency=afterok:${JOB_B} --parsable "${SCRIPTS}/29c.scvelo.sh")
echo "Submitted 29c (scVelo):   job ${JOB_C} (depends on ${JOB_B})"

echo ""
echo "Monitor: squeue -u \$USER"
echo "Logs:    ${SCRIPTS}/../logs/"
