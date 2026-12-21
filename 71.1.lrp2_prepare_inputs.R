# 71.1. Inputs for LRP2 (Schertzer et al. 2026) from our Bambu long-read data
#
# LRP2 searches the WEHI mass spec files against proteins predicted from our
# long-read transcripts. It normally starts from PacBio reads. For ONT data it
# can start from a transcript GTF plus a count table, which this script builds
# for the three patients shared with WEHI (HBDN474, HBDN206, HBDN557).
#
# Input (read-only): the pack sent to WEHI on 2026-11-26 (script 65), so LRP2
# and GenomeProt start from the same transcripts and counts.
# Output, in results/lrp2/input/:
#   isoforms.lrp2.gtf.gz       transcript models
#   counts.lrp2.tsv            transcript_id + one whole-number column per patient
#   samplesheet_HBDN206.csv    first run: RNA for all patients, MS for HBDN206
#   samplesheet_all.csv        full run: RNA and MS for all patients
#   removed_transcripts.tsv    transcripts left out, and why
#   counts_summary.tsv         effect of rounding, per patient
#
# Run from amgen/scripts:  Rscript 71.1.lrp2_prepare_inputs.R
# A different output folder can be given as the first argument (for testing).

suppressPackageStartupMessages(library(data.table))

# Paths. The sample sheets need full cluster paths, because LRP2 runs there.
PACK_DIR    <- "../results/globus/261125_laura_genomeprot"
CLUSTER_RAW <- "/scratch/users/nbartonicek/projects/amgen/proteome/WEHI/raw"
args    <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- if (length(args) >= 1) args[1] else "../results/lrp2/input"

# Never write into an existing folder: LRP2 leaves a "<samplesheet>.sanitized"
# copy next to the sheet and would use that old copy instead of a new sheet.
if (dir.exists(OUT_DIR)) stop("Output folder already exists, move it away first: ", OUT_DIR)

# Patients: our ID, the WEHI ID (used as the LRP2 sample name, matching the raw
# file names) and the number of MS replicates.
patients <- data.table(
  our_id      = c("AWEI474", "HBDN206-MN-pCT", "HBDN557"),
  sample_name = c("HBDN474", "HBDN206", "HBDN557"),
  n_ms        = c(4L, 2L, 2L)
)

# Read the transcript models and pull out each row's transcript ID.
gtf <- fread(cmd = sprintf("gzip -dc '%s'", file.path(PACK_DIR, "annotation", "isoforms.gtf.gz")),
             sep = "\t", header = FALSE, quote = "",
             col.names = c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attr"))
gtf[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]

# Read the pseudobulk counts and check they describe the same transcripts.
counts <- fread(cmd = sprintf("gzip -dc '%s'", file.path(PACK_DIR, "counts", "pseudobulk_transcript_counts.tsv.gz")),
                sep = "\t")
stopifnot(all(patients$our_id %in% names(counts)), !anyDuplicated(counts$transcript_id),
          setequal(counts$transcript_id, gtf$transcript_id))
counts <- counts[, c("transcript_id", patients$our_id), with = FALSE]
setnames(counts, patients$our_id, patients$sample_name)

# Transcripts without a strand cannot be translated into protein, so drop them.
unstranded <- unique(gtf[!strand %in% c("+", "-"), transcript_id])

# LRP2 stops if two transcripts have identical exons. Describe each transcript
# by its position and exons, and find the repeats. Annotated (ENST) IDs sort
# first, so they are the ones kept.
exons <- gtf[feature == "exon" & !transcript_id %in% unstranded]
setorder(exons, transcript_id, start)
structure <- exons[, .(key = paste(chr[1], strand[1], paste(start, end, sep = "-", collapse = ","))),
                   by = transcript_id]
stopifnot(setequal(structure$transcript_id, setdiff(counts$transcript_id, unstranded)))
structure[, novel := !startsWith(transcript_id, "ENST")]
setorder(structure, key, novel, transcript_id)
structure[, kept_id := transcript_id[1], by = key]
repeats <- structure[transcript_id != kept_id]

# Add the counts of each repeat to the transcript that is kept, so no reads are
# lost, then remove unstranded transcripts and repeats from the counts and GTF.
counts[repeats, on = "transcript_id", kept_id := i.kept_id]
counts[is.na(kept_id), kept_id := transcript_id]
counts <- counts[!transcript_id %in% unstranded,
                 lapply(.SD, sum), by = .(transcript_id = kept_id), .SDcols = patients$sample_name]
gtf <- gtf[transcript_id %in% counts$transcript_id]
stopifnot(setequal(gtf$transcript_id, counts$transcript_id), !anyDuplicated(counts$transcript_id))

# LRP2 asks for raw counts, and ours are fractional because reads matching
# several transcripts are split between them. Round to whole numbers. LRP2 only
# searches transcripts with a count above 0 in the patient, so record how many
# drop to 0 here.
rounded <- copy(counts)
rounded[, (patients$sample_name) := lapply(.SD, function(x) as.integer(round(x))), .SDcols = patients$sample_name]
count_summary <- rbindlist(lapply(patients$sample_name, function(s) data.table(
  sample_name           = s,
  counts_before         = round(sum(counts[[s]]), 1),
  counts_after          = sum(rounded[[s]]),
  transcripts_above_0   = sum(counts[[s]] > 0),
  transcripts_searched  = sum(rounded[[s]] > 0),
  lost_by_rounding      = sum(counts[[s]] > 0 & rounded[[s]] == 0)
)))

# Sample sheet rows. RNA rows need a path, but LRP2 does not read it when a GTF
# and counts are supplied; the placeholder name makes that obvious. All rows
# share one condition, which switches off LRP2's differential analysis (there
# is only one patient per genotype).
rna_rows <- patients[, .(sample_name, sample_path = sprintf("/not_used/%s.bam", sample_name),
                         condition = "all", sample_type = "RNA", mass_spec_type = "none")]
ms_rows <- patients[, .(replicate = seq_len(n_ms)), by = sample_name][
  , .(sample_name, sample_path = sprintf("%s/P5830_%s_%d.raw", CLUSTER_RAW, sample_name, replicate),
      condition = "all", sample_type = "protein", mass_spec_type = "DIA")]
stopifnot(nrow(ms_rows) == 8)

# Write everything.
dir.create(OUT_DIR, recursive = TRUE)
con <- gzfile(file.path(OUT_DIR, "isoforms.lrp2.gtf.gz"), "w")
writeLines(gtf[, paste(chr, source, feature, start, end, score, strand, frame, attr, sep = "\t")], con)
close(con)
fwrite(rounded, file.path(OUT_DIR, "counts.lrp2.tsv"), sep = "\t")
fwrite(rbind(rna_rows, ms_rows[sample_name == "HBDN206"]), file.path(OUT_DIR, "samplesheet_HBDN206.csv"))
fwrite(rbind(rna_rows, ms_rows), file.path(OUT_DIR, "samplesheet_all.csv"))
fwrite(rbind(data.table(transcript_id = unstranded, reason = "no strand", kept_id = NA_character_),
             repeats[, .(transcript_id, reason = "same exons as kept_id", kept_id)]),
       file.path(OUT_DIR, "removed_transcripts.tsv"), sep = "\t")
fwrite(count_summary, file.path(OUT_DIR, "counts_summary.tsv"), sep = "\t")

# Report what was done.
message("Removed ", length(unstranded), " transcripts without a strand and ", nrow(repeats), " with repeated exons")
message("Kept ", nrow(rounded), " transcripts")
print(count_summary)
message("Written to ", normalizePath(OUT_DIR))
