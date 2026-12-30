#!/bin/bash
#SBATCH --job-name=velo_export
#SBATCH --partition=rhel_long
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/velo_export_%j.log

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate r_env

Rscript /scratch/users/nbartonicek/projects/amgen/scripts/velocity/29b.export_for_scvelo.R
