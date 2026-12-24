#!/bin/bash -l
#SBATCH --job-name=diann_HBDN206
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --mem=160G
#SBATCH --cpus-per-task=24
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/diann_%j.log
# 71.5. Search the two HBDN206 mass spec files with DIA-NN on its own.
#
# Why: LRP2's FragPipe step first makes a list of peptides from the two files and
# then looks only for those. That list was short (19,215 precursors) and nearly
# all of it was found, so the list may be the limit. Here DIA-NN predicts its list
# from the whole protein database ("library-free"), so nothing is lost beforehand.
# Same files and same proteins as LRP2, so any difference comes from the search.
#
# DATABASE sets which LRP2 protein database is searched:
#   default_filters  the finished run (known genes only); compare with FragPipe
#   novel_genes      the modified LRP2, once it has built its database
#
# Submit from any folder:
#   sbatch --export=ALL,DATABASE=default_filters /scratch/users/nbartonicek/projects/amgen/scripts/71.5.diann_library_free.sbatch

# Same environment as 71.2, which provides singularity. Done before the strict
# settings, because the login profile may use unset variables.
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }

set -euo pipefail

# Required setting: no default, so the database is always an explicit choice.
: "${DATABASE:?Set DATABASE to default_filters or novel_genes}"
case "${DATABASE}" in
  default_filters|novel_genes) ;;
  *) echo "DATABASE must be default_filters or novel_genes, not '${DATABASE}'" >&2; exit 1 ;;
esac
command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

# Inputs: LRP2's protein database, the converted files from the finished run (the
# same raw files whichever database is used), and the DIA-NN inside LRP2's container.
AMGEN="/scratch/users/nbartonicek/projects/amgen"
RESULTS="${AMGEN}/results/lrp2"
LRP2_FASTA="${RESULTS}/${DATABASE}_HBDN206/S5_PROTEOMICS/M1_BUILD_PROTEOME_REFERENCE/HBDN206/HBDN206.lrp.v44.proteomics.reference.fasta"
MZML_DIR="${RESULTS}/default_filters_HBDN206/S5_PROTEOMICS/M2_MSCONVERT_MZML"
MZML_1="${MZML_DIR}/HBDN206_P5830_HBDN206_1.mzML"
MZML_2="${MZML_DIR}/HBDN206_P5830_HBDN206_2.mzML"
IMAGE="${AMGEN}/LRP2/work/singularity/docker.io-fcyucn-fragpipe-24.0.img"
DIANN="/fragpipe_bin/fragpipe-24.0/fragpipe-24.0/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8"
for f in "${LRP2_FASTA}" "${MZML_1}" "${MZML_2}" "${IMAGE}"; do
  [ -s "${f}" ] || { echo "Missing input: ${f}" >&2; exit 1; }
done

# Output folder. Stop rather than overwrite a finished search.
OUT="${RESULTS}/diann_library_free/${DATABASE}_HBDN206"
[ ! -e "${OUT}/report.tsv" ] || { echo "Already done, will not overwrite: ${OUT}/report.tsv" >&2; exit 1; }
mkdir -p "${OUT}"

# Tidy the database for DIA-NN, which adds its own decoys:
#   - remove the "*" (stop) at the end of predicted proteins, and the "X" that
#     GENCODE puts at the start of incomplete proteins
#   - keep each distinct protein once, under a short ID (LRP000001)
# protein_key.tsv lists every original name behind each short ID.
FASTA="${OUT}/database.fasta"
KEY="${OUT}/protein_key.tsv"
awk -v fasta="${FASTA}" -v key="${KEY}" '
  # Store one finished protein; identical sequences share an entry
  function store() {
    if (name == "") return
    sub(/\*$/, "", seq); sub(/^X+/, "", seq)
    if (seq == "") { print "Empty protein: " name > "/dev/stderr"; bad = 1; exit 1 }
    if (seq ~ /[^A-Z]/) { print "Unexpected symbol in protein: " name > "/dev/stderr"; bad = 1; exit 1 }
    split(name, part, "|"); sub(/\.[0-9]+$/, "", part[2])
    if (!(seq in number)) { number[seq] = ++n; sequence[n] = seq; gene[n] = part[2]; names[n] = name }
    else {
      k = number[seq]; names[k] = names[k] ";" name
      if (index("/" gene[k] "/", "/" part[2] "/") == 0) gene[k] = gene[k] "/" part[2]
    }
    entries++
  }
  /^>rev_/ { print "Database already contains decoys" > "/dev/stderr"; bad = 1; exit 1 }
  /^>/     { store(); name = substr($0, 2); seq = ""; next }
           { seq = seq $0 }
  END {
    if (bad) exit 1
    store()
    if (bad) exit 1
    print "protein_id\tgenes\toriginal_names" > key
    for (k = 1; k <= n; k++) {
      id = sprintf("LRP%06d", k)
      print ">sp|" id "|" id "_HUMAN " id " OS=Homo sapiens OX=9606 GN=" gene[k] " PE=1 SV=1" > fasta
      print sequence[k] > fasta
      print id "\t" gene[k] "\t" names[k] > key
    }
    print "Database: " entries " entries, " n " different proteins"
  }' "${LRP2_FASTA}"

# Search settings. Peptide rules follow LRP2's FragPipe search: cut after every K
# or R, one missed cut, loss of the first methionine, fixed cysteine change, 1%
# error rate. Two differences: peptides of 7-30 amino acids, not 7-35 (DIA-NN's
# usual limit), and no variable modifications (DIA-NN's default). The precursor
# (380-980) and fragment range (200-1500) are those the files were recorded over.
ARGS=(
  --f "${MZML_1}" --f "${MZML_2}"
  --lib ""
  --fasta "${FASTA}" --fasta-search --predictor --gen-spec-lib
  --out "${OUT}/report.tsv" --out-lib "${OUT}/library.tsv"
  --cut "K*,R*" --missed-cleavages 1 --met-excision --unimod4
  --min-pep-len 7 --max-pep-len 30
  --min-pr-mz 380 --max-pr-mz 980 --min-pr-charge 1 --max-pr-charge 4
  --min-fr-mz 200 --max-fr-mz 1500
  --qvalue 0.01 --matrix-qvalue 0.01 --matrices
  --smart-profiling --peak-center --no-ifs-removal
  --threads "${SLURM_CPUS_PER_TASK}" --verbose 1
)

# Run DIA-NN in the container, started the same way LRP2 starts it.
cd "${OUT}"
singularity exec --no-home --pid -B "${AMGEN}" --disable-cache --userns --writable-tmpfs \
  "${IMAGE}" "${DIANN}" "${ARGS[@]}"

# DIA-NN can stop early without an error code, so check that both files are there.
[ -s report.tsv ] || { echo "DIA-NN made no report" >&2; exit 1; }

# Compare with FragPipe: different peptides, and genes with a peptide of their own.
awk -F'\t' '
  NR == 1 {
    for (i = 1; i <= NF; i++) col[$i] = i
    if (!("Run" in col && "Stripped.Sequence" in col && "Genes" in col && "Proteotypic" in col)) {
      print "Unexpected columns in report.tsv" > "/dev/stderr"; bad = 1; exit 1 }
    next
  }
  {
    run = $col["Run"]; pep = $col["Stripped.Sequence"]; gene = $col["Genes"]
    if (!((run, pep) in a)) { a[run, pep] = 1; runs[run]++ }
    if (!(pep in b)) { b[pep] = 1; peptides++ }
    if (gene != "" && gene !~ "[;/]" && !(gene in c)) { c[gene] = 1; genes++ }
  }
  END {
    if (bad) exit 1
    for (r in runs) { files++; print "Peptides in " r ": " runs[r] }
    if (files != 2) { print "Expected results for 2 files, found " files + 0 > "/dev/stderr"; exit 1 }
    print "Peptides in total: " peptides " (FragPipe in LRP2, known genes: 16,735)"
    print "Genes with a peptide of their own: " genes + 0 " (FragPipe in LRP2, known genes: 2,182)"
  }' report.tsv
echo "Finished: ${OUT}"
