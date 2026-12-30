#!/bin/bash
#SBATCH --job-name=nb_altref
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=16
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/numbat_altref_%a_%j.log
#SBATCH --array=0-1

# numbat on HBDN557 with an alternative expression reference. Array element
# 0 = pooled_lymphoid, 1 = hbdn619_all. Runs inside the pipeline's numbat
# container exactly as the NUMBAT_RUN process does (same sif, same binds,
# same resources), so package versions match the original run.

ARMS=(pooled_lymphoid hbdn619_all)
ARM="${ARMS[$SLURM_ARRAY_TASK_ID]}"

PROJ=/scratch/users/nbartonicek/projects/amgen
SIF=${PROJ}/containers/numbat-rbase_latest.sif

echo "Reference arm: ${ARM}"

unset R_LIBS R_LIBS_USER R_LIBS_SITE
ulimit -s unlimited || true

apptainer exec \
    --cleanenv \
    --containall \
    --bind ${PROJ}:${PROJ} \
    ${SIF} \
    bash -lc "Rscript ${PROJ}/scripts/malignant_cells/30b.numbat_alt_ref.R ${ARM}"
