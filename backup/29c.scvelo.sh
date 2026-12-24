#!/bin/bash
#SBATCH --job-name=scvelo
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/scvelo_%a_%j.log
#SBATCH --array=0-0  # one element per GEX sample; extend if more samples added

NF_RESULTS="/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
SCRIPTS="/scratch/users/nbartonicek/projects/amgen/scripts"

SAMPLES=($(ls -d "${NF_RESULTS}/01_cellranger"/*/ | xargs -n1 basename))
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

echo "Running scVelo for sample: ${SAMPLE}"

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate velocity

python "${SCRIPTS}/29c.scvelo.py" --sample "${SAMPLE}"
