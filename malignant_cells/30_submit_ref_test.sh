#!/bin/bash
# 30_submit_ref_test.sh
#
# Tests whether HBDN557's CNV calls (LK4) are an artefact of a thin diploid
# reference. Three independent jobs, no dependencies between them:
#   30a  copykat, pooled lymphoid baseline from all 4 donors     (r_env)
#   30b  numbat, array: pooled_lymphoid | hbdn619_all references  (numbat container)
#
# Usage: bash 30_submit_ref_test.sh

SCRIPTS=/scratch/users/nbartonicek/projects/amgen/scripts/malignant_cells
mkdir -p ${SCRIPTS}/../logs

JOB_A=$(sbatch --parsable ${SCRIPTS}/30a.copykat_pooled_ref.sh)
echo "30a copykat pooled-ref:        job ${JOB_A}"

JOB_B=$(sbatch --parsable ${SCRIPTS}/30b.numbat_alt_ref.sh)
echo "30b numbat alt-ref (array 0-1): job ${JOB_B}"

echo
echo "Outputs: /scratch/users/nbartonicek/projects/amgen/results/lk4_ref_test/"
echo "Logs:    ${SCRIPTS}/../logs/"
