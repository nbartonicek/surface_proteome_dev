# 65. Globus data pack for Laura's group (GenomeProt, Kore et al. 2026)
#
# Builds a pack of our long-read transcript models and transcript counts for
# three patients that are in both our cohort and Laura's WEHI proteomics. For
# each genotype we picked the patient with the most cells: FLT3 = AWEI474,
# TP53 = HBDN206-MN-pCT, normal = HBDN557.
# Laura asked for either BAMs or a GTF plus counts. We send only the GTF plus
# counts and no BAMs, because BAMs contain read sequence (germline variants).
#
# Inputs (all read-only):
#   results/isoforms/                      Hiep's merged Bambu GTF, features, classification
#   results/isoform_qc/cache/              per-cell isoform counts on joint-object cells (report 46)
# Output:
#   results/globus/261125_laura_genomeprot/   annotation/, counts/, README.txt, md5sums.txt
#
# Run from amgen/scripts:  Rscript 65.globus_laura_genomeprot.R

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

# Paths, relative to amgen/scripts, and the patients to send (our IDs plus
# the IDs Laura uses in her table).
ISO_DIR   <- "../results/isoforms"
CACHE_DIR <- "../results/isoform_qc/cache"
OUT_DIR   <- "../results/globus/261125_laura_genomeprot"
patients <- data.table(
  patient       = c("AWEI474", "HBDN206-MN-pCT", "HBDN557"),
  laura_id      = c("HBDN474 / AWEI474", "HBDN206", "HBDN557"),
  genotype      = c("FLT3", "TP53", "Normal"),
  run           = c("LK5", "LK1", "LK4"),
  longread_donor = c("donor1", "donor2", "donor1")
)
stopifnot(!dir.exists(OUT_DIR))
dir.create(file.path(OUT_DIR, "annotation"), recursive = TRUE)
dir.create(file.path(OUT_DIR, "counts", "per_cell"), recursive = TRUE)

# Transcript annotation: one row per merged transcript, with its gene and its
# class relative to the gene's canonical GENCODE transcript.
iso_class <- fread(file.path(ISO_DIR, "isoform_classification.tsv.gz"))
features  <- fread(file.path(ISO_DIR, "features.tsv.gz"), header = FALSE,
                   col.names = c("merged_id", "gene_id", "n_batches"))
stopifnot(setequal(iso_class$merged_id, features$merged_id), !anyDuplicated(iso_class$merged_id))

# The GTF is copied whole (all 216,540 transcript models) and gzipped. First
# check that its transcript IDs are exactly the count-matrix transcripts.
gtf_in <- file.path(ISO_DIR, "isoforms.gtf")
gtf_tx <- unique(sub('.*transcript_id "([^"]+)".*', "\\1",
                     grep("\ttranscript\t", readLines(gtf_in), value = TRUE, fixed = TRUE)))
stopifnot(setequal(gtf_tx, iso_class$merged_id))
gtf_out <- file.path(OUT_DIR, "annotation", "isoforms.gtf.gz")
stopifnot(system2("sh", c("-c", shQuote(sprintf("gzip -c '%s' > '%s'", gtf_in, gtf_out)))) == 0)
fwrite(iso_class, file.path(OUT_DIR, "annotation", "isoform_classification.tsv.gz"), sep = "\t")

# Per-cell counts: the report-46 matrix (all transcripts x QC-passed cells of
# the joint object) and the donor label for each cell. Keep only the three
# patients' cells.
counts  <- readRDS(file.path(CACHE_DIR, "isoform_counts_all.rds"))
cell_md <- as.data.table(readRDS(file.path(CACHE_DIR, "joint_cell_meta.rds")))
stopifnot(inherits(counts, "dgCMatrix"), all(colnames(counts) %in% cell_md$cell),
          setequal(rownames(counts), iso_class$merged_id))
cell_md <- cell_md[match(colnames(counts), cell)]
keep <- cell_md$donor %in% patients$patient
sub_counts <- counts[iso_class$merged_id, keep]
sub_md <- cell_md[keep]
rm(counts); invisible(gc())
stopifnot(setequal(unique(sub_md$donor), patients$patient))

# Each patient must sit in the run we expect (each patient is in exactly one run).
sub_md[, run := sub("_.*", "", cell)]
run_check <- unique(sub_md[, .(patient = donor, run)])
stopifnot(nrow(run_check) == 3, all(merge(run_check, patients, by = c("patient", "run"))$patient %in% patients$patient))

# Pseudobulk: sum each transcript's counts over every cell of a patient.
# Counts are fractional because of how reads were split across transcripts.
grp <- factor(sub_md$donor, levels = patients$patient)
pb  <- sub_counts %*% sparseMatrix(i = seq_along(grp), j = as.integer(grp), x = 1,
                                   dims = c(length(grp), nlevels(grp)))
colnames(pb) <- levels(grp)
pb_dt <- data.table(transcript_id = rownames(sub_counts),
                    gene_id   = iso_class$gene_id,
                    gene_name = iso_class$gene_name,
                    category  = iso_class$category,
                    as.matrix(pb))
fwrite(pb_dt, file.path(OUT_DIR, "counts", "pseudobulk_transcript_counts.tsv.gz"), sep = "\t")

# Per-cell matrix for the three patients in 10x-style MatrixMarket format,
# with a barcode table that gives each cell's patient.
# The plain matrix is written to a local temp file and streamed through
# gzip -c, because in-place gzip fails on the SMB mount (cannot set permissions).
mtx_tmp <- tempfile(fileext = ".mtx")
writeMM(sub_counts, mtx_tmp)
mtx_out <- file.path(OUT_DIR, "counts", "per_cell", "matrix.mtx.gz")
stopifnot(system2("sh", c("-c", shQuote(sprintf("gzip -c '%s' > '%s'", mtx_tmp, mtx_out)))) == 0)
unlink(mtx_tmp)
fwrite(data.table(transcript_id = rownames(sub_counts), gene_id = iso_class$gene_id),
       file.path(OUT_DIR, "counts", "per_cell", "features.tsv.gz"), sep = "\t", col.names = FALSE)
fwrite(sub_md[, .(barcode = cell, patient = donor)],
       file.path(OUT_DIR, "counts", "per_cell", "barcodes.tsv.gz"), sep = "\t")

# Numbers for the README: cells, total counts and detected transcripts
# (pseudobulk >= 1) per patient.
cells_per_patient <- sub_md[, .N, by = .(patient = donor)]
summ <- merge(patients, cells_per_patient, by = "patient", sort = FALSE)
summ[, total_counts := round(colSums(pb)[patient])]
summ[, detected_transcripts := colSums(pb >= 1)[patient]]
fwrite(summ, file.path(OUT_DIR, "patients.tsv"), sep = "\t")
print(summ)

# README: the reference, how the data were made, what each file is, and the
# patient table.
fmt_row <- function(r) sprintf("  %-15s %-18s %-7s %-4s %-7s %6s cells  %12s counts  %7s transcripts",
                               r$patient, r$laura_id, r$genotype, r$run, r$longread_donor,
                               format(r$N, big.mark = ","), format(r$total_counts, big.mark = ","),
                               format(r$detected_transcripts, big.mark = ","))
readme <- c(
  "Amgen AML long-read single-cell data: transcript models and counts for GenomeProt",
  "Peter MacCallum Cancer Centre (Bioinformatics). Pack built 2026-11-25 by amgen/scripts/65.globus_laura_genomeprot.R",
  "",
  "REFERENCE",
  "  Genome:     GRCh38, 10x Genomics refdata-gex-GRCh38-2024-A (primary assembly, chr-prefixed, incl. chrX/Y/M and unplaced contigs)",
  "  Annotation: GENCODE v44 (Ensembl 110), the genes.gtf shipped with refdata-gex-GRCh38-2024-A",
  "",
  "DATA AND PROCESSING",
  "  Libraries: 10x Genomics 3' v4 single-cell cDNA from multiplexed runs (several patients per run); ONT long-read sequencing.",
  "  Barcode/UMI matching: FLAMES.",
  "  Alignment: minimap2 2.30-r1287, splice mode:",
  "    minimap2 -ax splice -k14 --secondary=no -y --seed 2022 --junc-bed <GENCODE v44 junctions> --junc-bonus 1 genome.fa reads.fastq.gz",
  "  Transcript discovery: Bambu (discovery mode, NDR = 0.5, GENCODE v44 as the guide annotation), run per",
  "    sequencing run; the transcript models from all six runs were then merged into one set.",
  "  Patient of each cell: genotype-based demultiplexing (cellsnp-lite + vireo). Only cells that passed",
  "    our single-cell QC are included.",
  "",
  "FILES",
  "  annotation/isoforms.gtf.gz                 Merged transcript models (216,540 transcripts). transcript_id = ENST",
  "                                             ID for annotated GENCODE transcripts, NovelTx<N> for new ones;",
  "                                             new genes have Bambu gene IDs. Attributes: isoform_category,",
  "                                             canonical_id (the gene's canonical transcript), n_batches.",
  "  annotation/isoform_classification.tsv.gz   One row per transcript: gene, class relative to the canonical",
  "                                             transcript (canonical, splicing, intron_retention, novel_junctions,",
  "                                             novel_gene, UTR, truncated, extended, other), novel flag, exon count.",
  "  counts/pseudobulk_transcript_counts.tsv.gz Transcript x patient counts: sum over all of a patient's cells.",
  "                                             Counts are fractional (reads compatible with several transcripts",
  "                                             are split between them).",
  "  counts/per_cell/                           The same counts per cell: matrix.mtx.gz (transcripts x cells,",
  "                                             MatrixMarket), features.tsv.gz (transcript_id, gene_id; matrix row",
  "                                             order), barcodes.tsv.gz (barcode = <run>_<10x barcode>-1, patient).",
  "  patients.tsv                               The patient table below, machine-readable.",
  "  md5sums.txt                                MD5 checksums of all files above (check with: md5sum -c md5sums.txt).",
  "",
  "PATIENTS",
  "  One patient per genotype group, chosen as the one with the most cells among the patients that are also in the WEHI proteomics.",
  sprintf("  %-15s %-18s %-7s %-4s %-7s", "patient", "WEHI/Laura ID", "group", "run", "lr_donor"),
  vapply(split(summ, seq_len(nrow(summ))), fmt_row, character(1)),
  "",
  "NOTES",
  "  - The transcript models are discovered from all patients in the cohort (six runs), so the GTF",
  "    contains transcripts that are not expressed in these three patients. Use the counts to filter.",
  "  - No read-level data (BAM/FASTQ) is included.",
  "  - Contact: Nenad Bartonicek (Peter Mac Bioinformatics)."
)
writeLines(readme, file.path(OUT_DIR, "README.txt"))

# macOS leaves AppleDouble "._*" files when writing over SMB; remove them so
# they are not sent.
unlink(list.files(OUT_DIR, pattern = "^\\._", recursive = TRUE, all.files = TRUE, full.names = TRUE))

# MD5 checksums of every file in the pack (paths relative to the pack folder),
# then re-read and verify them.
files <- sort(list.files(OUT_DIR, recursive = TRUE))
files <- setdiff(files, "md5sums.txt")
md5 <- tools::md5sum(file.path(OUT_DIR, files))
writeLines(sprintf("%s  %s", md5, files), file.path(OUT_DIR, "md5sums.txt"))
stopifnot(identical(unname(tools::md5sum(file.path(OUT_DIR, files))), unname(md5)))
message("Done: ", normalizePath(OUT_DIR))
