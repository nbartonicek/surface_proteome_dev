#!/bin/bash
#SBATCH --job-name=scvelo
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/scvelo_%a_%j.log
# Array range set by 29_submit_velocity.sh based on number of donors

NF_RESULTS="/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS="/scratch/users/nbartonicek/projects/amgen/results/velocity"
SCRIPTS="/scratch/users/nbartonicek/projects/amgen/scripts/velocity"
SAMPLE="LK2-GEX"

# Donors are the subdirectories written by 29b (excluding the loom/figures)
DONORS=($(ls -d "${VEL_RESULTS}/${SAMPLE}"/*/  2>/dev/null | xargs -n1 basename | grep -v figures))
DONOR="${DONORS[$SLURM_ARRAY_TASK_ID]}"

echo "Running scVelo for sample: ${SAMPLE}, donor: ${DONOR}"

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate velocity

python "${SCRIPTS}/29c.scvelo.py" --sample "${SAMPLE}" --donor "${DONOR}"
