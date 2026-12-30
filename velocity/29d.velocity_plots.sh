#!/bin/bash
#SBATCH --job-name=velo_plots
#SBATCH --partition=rhel_long
#SBATCH --time=04:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/velo_plots_%j.log

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate r_env

Rscript /scratch/users/nbartonicek/projects/amgen/scripts/velocity/29d.velocity_plots.R
