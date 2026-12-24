#!/bin/bash
#SBATCH --job-name=velocyto
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/velocyto_%a_%j.log
#SBATCH --array=0-0  # one element per GEX sample; extend range if more samples added

NF_RESULTS="/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
VEL_RESULTS="/scratch/users/nbartonicek/projects/amgen/results/velocity"
GTF="/scratch/users/nbartonicek/projects/amgen/annotation/refdata-gex-GRCh38-2024-A/genes/genes.gtf"

SAMPLES=($(ls -d "${NF_RESULTS}/01_cellranger"/*/ | xargs -n1 basename))
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

CR_OUTS="${NF_RESULTS}/01_cellranger/${SAMPLE}/${SAMPLE}/outs"
OUT_DIR="${VEL_RESULTS}/${SAMPLE}"

mkdir -p "${OUT_DIR}"

echo "Processing sample: ${SAMPLE}"

module load samtools

source /home/nbartonicek/miniconda3/etc/profile.d/conda.sh
conda activate velocity

# Extract QC-passing barcodes from final metadata
FINAL_META="${NF_RESULTS}/11_final/${SAMPLE}/tables"
BARCODES_FILE="${OUT_DIR}/qc_pass_barcodes.txt"

awk -F',' 'NR==1 { for(i=1;i<=NF;i++) { if($i=="\"barcode\"" || $i=="barcode" || i==1) bc=i; if($i=="\"mapping_error_QC\"" || $i=="mapping_error_QC") qc=i } next }
           $qc=="\"Pass\"" || $qc=="Pass" { gsub(/"/, "", $bc); print $bc }' \
    "${FINAL_META}"/*_final_metadata.csv > "${BARCODES_FILE}"

N_BARCODES=$(wc -l < "${BARCODES_FILE}")
echo "Using ${N_BARCODES} QC-passing barcodes"

BAM="${CR_OUTS}/possorted_genome_bam.bam"
SORTED_BAM="${OUT_DIR}/cellsorted_possorted_genome_bam.bam"

# Sort BAM by cell barcode — leave headroom above the sort buffer for the OS
samtools sort -l 7 -m 64G -t CB -O BAM -@ "${SLURM_CPUS_PER_TASK}" \
    -o "${SORTED_BAM}" \
    "${BAM}"

# velocyto run (not run10x) supports -b for barcode filtering
velocyto run \
    -b "${BARCODES_FILE}" \
    -o "${OUT_DIR}" \
    -@ "${SLURM_CPUS_PER_TASK}" \
    "${BAM}" \
    "${GTF}"

echo "Done. Loom: ${OUT_DIR}/${SAMPLE}.loom"
