#!/bin/bash
#SBATCH --job-name=ck_pooledref
#SBATCH --partition=rhel_long
#SBATCH --time=12:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=2
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/copykat_pooledref_%j.log

# copykat on HBDN557 with lymphoid cells from all 4 LK4 donors as the diploid
# baseline. Same conda env as the pipeline's COPYKAT process. Memory sized
# from the LK6 experience (128 GB for 15k cells); this matrix is ~9-10k cells.

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate r_env

Rscript /scratch/users/nbartonicek/projects/amgen/scripts/malignant_cells/30a.copykat_pooled_ref.R
