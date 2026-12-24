#!/bin/bash -l
#SBATCH --job-name=lrp2_example
#SBATCH --partition=rhel_long
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/lrp2_example_%j.log
# 71.3. Does LRP2 keep transcripts in novel genes? Minimal example, public data only.
#
# Runs the same four transcripts through the original LRP2 with all its filters
# opened up, and through our modified copy with --keep_novel_genes, then checks
# which proteins end up in the search database. Two of the four transcripts are
# in genes that were left out of the annotation on purpose.
#
# Usage: sbatch 71.3.lrp2_novel_genes_example.sbatch

# Nextflow environment, as in 71.2 (loaded before the strict settings).
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }
set -euo pipefail

# The two LRP2 copies, the example files and the output folder.
AMGEN="/scratch/users/nbartonicek/projects/amgen"
ORIGINAL="${AMGEN}/LRP2"
MODIFIED="${AMGEN}/LRP2_novel_genes"
EXAMPLE="${MODIFIED}/test_data/run_novel_genes"
OUT="${AMGEN}/results/lrp2/novel_genes_example"
for f in "${ORIGINAL}/main.nf" "${MODIFIED}/main.nf" "${EXAMPLE}/isoforms.gtf"; do
  [ -s "${f}" ] || { echo "Missing: ${f}" >&2; exit 1; }
done

# Let the modified copy reuse the containers that are already downloaded.
mkdir -p "${MODIFIED}/work"
[ -e "${MODIFIED}/work/singularity" ] || ln -s "${ORIGINAL}/work/singularity" "${MODIFIED}/work/singularity"

# Run one LRP2 copy on the example. The example is tiny, so cap the resources.
run_example() {
  local name="$1" lrp2="$2"; shift 2
  mkdir -p "${OUT}/${name}"; cd "${OUT}/${name}"
  cp "${EXAMPLE}/samplesheet.csv" samplesheet.csv
  echo "process { resourceLimits = [ cpus: 4, memory: 32.GB, time: 2.h ] }" > small.config
  nextflow -c small.config run "${lrp2}" -profile singularity,slurm -work-dir work -resume \
    --hpc_queue rhel_long --input "${PWD}/samplesheet.csv" \
    --S2_custom_gtf "${EXAMPLE}/isoforms.gtf" --S2_custom_counts "${EXAMPLE}/counts.tsv" \
    --local_reference_gtf "${EXAMPLE}/reference.gtf" --local_reference_fasta "${EXAMPLE}/genome.fa" \
    --species human --dataset_name novelgenes --outdir "${PWD}/results" "$@"
}
run_example original "${ORIGINAL}" --protein_coding_filter false --transcript_class_keep ALL
run_example modified "${MODIFIED}" --keep_novel_genes

# Compare the proteins each version would search for.
count() { find "${OUT}/$1/results" -name '*.predicted_proteome.best_ORF.fa' -exec cat {} + | grep -c "$2" || true; }
for name in original modified; do
  echo "== ${name}: proteins in the search database"
  find "${OUT}/${name}/results" -name '*.predicted_proteome.best_ORF.fa' -exec grep '^>' {} + || true
done
if [ "$(count original '^>novelGene')" -eq 0 ] && [ "$(count original '^>MPST')" -ge 1 ] \
   && [ "$(count modified '^>novelGene')" -eq 2 ]; then
  echo "PASS: the original drops both novel genes, the modified copy keeps both"
else
  echo "FAIL: not the expected result, see the lists above"; exit 1
fi
