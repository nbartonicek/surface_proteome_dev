#!/bin/bash -l
#SBATCH --job-name=diann
#SBATCH --partition=rhel_long
#SBATCH --time=24:00:00
#SBATCH --mem=160G
#SBATCH --cpus-per-task=24
#SBATCH --output=/scratch/users/nbartonicek/projects/amgen/scripts/logs/diann_%j.log
# 71.5. Search the WEHI mass spec files with DIA-NN on its own.
#
# Why: LRP2's FragPipe step first makes a list of peptides from the two files and
# then looks only for those. That list was short (19,215 precursors) and nearly
# all of it was found, so the list may be the limit. Here DIA-NN predicts its list
# from the whole protein database ("library-free"), so nothing is lost beforehand.
#
# PATIENTS sets whose files are searched, and whose transcripts are in the database:
#   all      HBDN206, HBDN474 and HBDN557: all 8 files, and every predicted protein
#            whose transcript was seen in at least one of the three patients
#   HBDN206  its 2 files and the exact database LRP2 searched, so any difference
#            from LRP2 comes from the search
#
# DATABASE sets which LRP2 protein database is searched:
#   default_filters  original LRP2 (known genes only)
#   novel_genes      modified LRP2, which keeps novel genes
#
# Submit from any folder. This converts the raw files first (71.5.1), and starts the
# search only once all of them have been converted:
#   sbatch --dependency=afterok:$(sbatch --parsable /scratch/users/nbartonicek/projects/amgen/scripts/71.5.1.convert_raw.sbatch) --export=ALL,DATABASE=novel_genes,PATIENTS=all /scratch/users/nbartonicek/projects/amgen/scripts/71.5.diann_library_free.sbatch

# Same environment as 71.2, which provides singularity. Done before the strict
# settings, because the login profile may use unset variables.
mamba activate nextflow || { echo "Could not activate the nextflow environment" >&2; exit 1; }

set -euo pipefail

# Required settings: no defaults, so both are always an explicit choice.
: "${DATABASE:?Set DATABASE to default_filters or novel_genes}"
case "${DATABASE}" in
  default_filters|novel_genes) ;;
  *) echo "DATABASE must be default_filters or novel_genes, not '${DATABASE}'" >&2; exit 1 ;;
esac
: "${PATIENTS:?Set PATIENTS to all or HBDN206}"
case "${PATIENTS}" in
  all|HBDN206) ;;
  *) echo "PATIENTS must be all or HBDN206, not '${PATIENTS}'" >&2; exit 1 ;;
esac
command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

# Inputs: LRP2's database for HBDN206, and the DIA-NN inside LRP2's container.
AMGEN="/scratch/users/nbartonicek/projects/amgen"
RESULTS="${AMGEN}/results/lrp2"
LRP2_RUN="${RESULTS}/${DATABASE}_HBDN206"
LRP2_FASTA="${LRP2_RUN}/S5_PROTEOMICS/M1_BUILD_PROTEOME_REFERENCE/HBDN206/HBDN206.lrp.v44.proteomics.reference.fasta"
IMAGE="${AMGEN}/LRP2/work/singularity/docker.io-fcyucn-fragpipe-24.0.img"
DIANN="/fragpipe_bin/fragpipe-24.0/fragpipe-24.0/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8"

# LRP2's predicted proteins and transcript levels. Despite the folder name, these
# cover all three patients: LRP2 picks out HBDN206 only when it writes its database.
PREDICTED="${LRP2_RUN}/S3_PREDICTED_PROTEOME/M4_PROTEIN_CLASSIFICATION/amgen.predicted_proteome.best_ORF.fa"
LEVELS="${LRP2_RUN}/S2_TRANSCRIPTOME/M3_FILTER_TRANSCRIPTOME/amgen.transcriptome.all_hashids_with_cpm.txt"

# Mass spec files. HBDN206 was converted by LRP2, the others by 71.5.1. HBDN206_1
# stays first, because DIA-NN tunes its mass accuracy on the first file.
MZML_LRP2="${RESULTS}/default_filters_HBDN206/S5_PROTEOMICS/M2_MSCONVERT_MZML"
MZML=("${MZML_LRP2}/HBDN206_P5830_HBDN206_1.mzML" "${MZML_LRP2}/HBDN206_P5830_HBDN206_2.mzML")
if [ "${PATIENTS}" = "all" ]; then
  for s in HBDN474_1 HBDN474_2 HBDN474_3 HBDN474_4 HBDN557_1 HBDN557_2; do
    MZML+=("${RESULTS}/mzml/${s%_*}_P5830_${s}.mzML")
  done
fi
for f in "${LRP2_FASTA}" "${PREDICTED}" "${LEVELS}" "${IMAGE}" "${MZML[@]}"; do
  [ -s "${f}" ] || { echo "Missing input: ${f}" >&2; exit 1; }
done

# Output folder. Stop rather than overwrite a finished search.
if [ "${PATIENTS}" = "all" ]; then OUT="${RESULTS}/diann_library_free/${DATABASE}_all_patients"
else OUT="${RESULTS}/diann_library_free/${DATABASE}_HBDN206"; fi
[ ! -e "${OUT}/report.tsv" ] || { echo "Already done, will not overwrite: ${OUT}/report.tsv" >&2; exit 1; }
mkdir -p "${OUT}"

# Build the three-patient database the way LRP2 builds its own: all GENCODE
# proteins, plus each predicted protein whose transcript has a level above zero.
# LRP2 checks one patient; here any of the three counts.
if [ "${PATIENTS}" = "all" ]; then
  REFERENCE="${OUT}/all_patients.reference.fasta"
  awk -F'\t' -v out="${REFERENCE}" '
    FNR == 1 { file++ }
    # 1. Transcript levels: note each transcript seen in any patient
    file == 1 && FNR == 1 {
      for (i = 1; i <= NF; i++) if ($i ~ /^HBDN(206|474|557)_cpm$/) level[++m] = i
      if (m != 3) { print "Expected levels for 3 patients, found " m + 0 > "/dev/stderr"; bad = 1; exit 1 }
      next
    }
    file == 1 { for (j = 1; j <= m; j++) if ($(level[j]) + 0 > 0) seen[$1] = 1; next }
    # 2. LRP2 database: take only the GENCODE proteins, which are the same for everyone
    file == 2 && /^>/ { use = ($0 ~ /\|gencode$/); known += use }
    # 3. Predicted proteins: keep those seen, with the same style of name as LRP2
    file == 3 && /^>/ {
      if (split(substr($0, 2), h, "|") != 5) { print "Unexpected name: " $0 > "/dev/stderr"; bad = 1; exit 1 }
      use = (h[1] in seen); predicted += use; dropped += !use
      if (use) print ">" h[1] "|" h[2] "|" h[4] "|" h[5] "|lrp" > out
      next
    }
    use { print > out }
    END {
      if (bad) exit 1
      if (!known || !predicted) { print "Database is missing GENCODE or predicted proteins" > "/dev/stderr"; exit 1 }
      print "GENCODE proteins: " known
      print "Predicted proteins seen in at least one patient: " predicted " (" dropped + 0 " in none)"
    }' "${LEVELS}" "${LRP2_FASTA}" "${PREDICTED}"
else
  REFERENCE="${LRP2_FASTA}"
fi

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
  }' "${REFERENCE}"

# Search settings. Peptide rules follow LRP2's FragPipe search: cut after every K
# or R, one missed cut, loss of the first methionine, fixed cysteine change, 1%
# error rate. Two differences: peptides of 7-30 amino acids, not 7-35 (DIA-NN's
# usual limit), and no variable modifications (DIA-NN's default). The precursor
# (380-980) and fragment range (200-1500) are those the files were recorded over.
ARGS=()
for f in "${MZML[@]}"; do ARGS+=(--f "${f}"); done
ARGS+=(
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

# Run DIA-NN in the container, started the same way LRP2 starts it. "env -" leaves
# out our own login settings: DIA-NN crashes if it is given a language setting
# (such as en_AU.UTF-8) that is not installed in the container.
cd "${OUT}"
env - PATH="${PATH}" singularity exec --no-home --pid -B "${AMGEN}" --disable-cache --userns --writable-tmpfs \
  "${IMAGE}" "${DIANN}" "${ARGS[@]}"

# DIA-NN can stop early without an error code, so check that there is a report.
[ -s report.tsv ] || { echo "DIA-NN made no report" >&2; exit 1; }

# Count different peptides, and genes with a peptide of their own. The 1% error rate
# holds within each file, so wrong peptides add up over many files. The stricter
# count also needs 1% over all files together (Global.Q.Value).
awk -F'\t' -v expected="${#MZML[@]}" '
  NR == 1 {
    for (i = 1; i <= NF; i++) col[$i] = i
    if (!("Run" in col && "Stripped.Sequence" in col && "Genes" in col && "Global.Q.Value" in col)) {
      print "Unexpected columns in report.tsv" > "/dev/stderr"; bad = 1; exit 1 }
    next
  }
  {
    run = $col["Run"]; pep = $col["Stripped.Sequence"]; gene = $col["Genes"]
    patient = run; sub(/_.*/, "", patient)
    if (!((run, pep) in a)) { a[run, pep] = 1; runs[run]++ }
    if (!((patient, pep) in p)) { p[patient, pep] = 1; patients[patient]++ }
    if (!(pep in b)) { b[pep] = 1; peptides++ }
    own = (gene != "" && gene !~ "[;/]")
    if (own && !(gene in c)) { c[gene] = 1; genes++ }
    if ($col["Global.Q.Value"] <= 0.01) {
      if (!(pep in d)) { d[pep] = 1; strict++ }
      if (own && !(gene in e)) { e[gene] = 1; strict_genes++ }
    }
  }
  END {
    if (bad) exit 1
    for (r in runs) { files++; print "Peptides in file " r ": " runs[r] }
    if (files != expected) { print "Expected results for " expected " files, found " files + 0 > "/dev/stderr"; exit 1 }
    for (r in patients) print "Peptides in patient " r ": " patients[r]
    print "Peptides in total: " peptides + 0 " (" strict + 0 " at the stricter level)"
    print "Genes with a peptide of their own: " genes + 0 " (" strict_genes + 0 " at the stricter level)"
    print "For comparison, HBDN206 alone, novel-gene database: 23747 peptides, 4090 genes"
  }' report.tsv
echo "Finished: ${OUT}"
