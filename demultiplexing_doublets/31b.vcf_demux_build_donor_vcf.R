#!/usr/bin/env Rscript
#
# 31b.vcf_demux_build_donor_vcf.R
#
# Step 2 of the 31* chain: turn the per-donor normalised VCFs from 31a into
# the multi-sample donor genotype VCF that `vireo -d` expects.
#
# WHY THIS IS NOT JUST `bcftools merge`
#   These are somatic call sets from clinical panels, one sequencing run per
#   patient, and they disagree with each other in ways bcftools merge cannot
#   resolve sensibly:
#
#   1. A site absent from a donor's VCF is ambiguous. It can mean "this
#      patient is hom-ref here" or "this position was never sequenced in
#      this patient's panel". bcftools merge -0 asserts the first, which
#      invents genotypes; plain merge asserts the second, which throws away
#      most of the discriminating power. Which one is right changes the
#      answer, so this script writes BOTH and lets 31d compare them - that
#      is one of the things we are trying to measure.
#
#   2. Somatic callers often emit no usable FORMAT/GT (or a placeholder like
#      0/1 on every row). Where GT is missing or uninformative we derive it
#      from the variant allele fraction instead, which is what actually
#      carries the germline signal.
#
#   3. Only sites that differ between donors can separate them. The script
#      reports how many sites are actually informative, which is the number
#      that decides whether this can work at all.
#
# Output (${DONOR_VCF_DIR}/)
#   donors_filtered_missing.vcf.gz    filtered VCFs,   absent site -> ./.
#   donors_filtered_reffill.vcf.gz    filtered VCFs,   absent site -> 0/0
#   donors_union_missing.vcf.gz       + unfiltered,    absent site -> ./.
#   donors_union_reffill.vcf.gz       + unfiltered,    absent site -> 0/0
#   donor_sites_union.tsv             site list, for the optional 31c2 re-run
#
# Runs in seconds. On an interactive node (never the login node):
#   sinteractive --mem 16G --time 1:00:00
#   conda activate /home/nbartonicek/miniconda3/envs/r_env
#   Rscript /scratch/users/nbartonicek/projects/amgen/scripts/demultiplexing_doublets/31b.vcf_demux_build_donor_vcf.R

suppressPackageStartupMessages({
  library(data.table)
})

# ---------------------------------------------------------------------
# Config - read from the shared bash config so there is one source of truth
# ---------------------------------------------------------------------
script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
CONFIG <- file.path(script_dir, "31_config_vcf_demux.sh")
stopifnot(file.exists(CONFIG))

# Pull the handful of variables we need by sourcing the bash config and
# echoing them back, rather than re-declaring paths here.
cfg_vars <- c("VCF_PREP_DIR", "DONOR_VCF_DIR", "TABLES_DIR", "FASTA",
              "PANEL_VCF", "CELLSNP_ENV", "CONDA_SH")
cfg <- system2("bash", c("-c", shQuote(paste0(
  "source ", shQuote(CONFIG), "; ",
  paste(sprintf('echo "%s=${%s}"', cfg_vars, cfg_vars), collapse = "; ")
))), stdout = TRUE)
cfg <- setNames(sub("^[^=]+=", "", cfg), sub("=.*$", "", cfg))

VCF_PREP_DIR  <- cfg[["VCF_PREP_DIR"]]
DONOR_VCF_DIR <- cfg[["DONOR_VCF_DIR"]]
TABLES_DIR    <- cfg[["TABLES_DIR"]]
FASTA         <- cfg[["FASTA"]]

dir.create(DONOR_VCF_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR,    recursive = TRUE, showWarnings = FALSE)

# bcftools must be on PATH - 31a's load_bcftools() does the same dance.
if (nchar(Sys.which("bcftools")) == 0L) {
  stop("bcftools not on PATH. Activate ", cfg[["CELLSNP_ENV"]],
       " or 'module load bcftools' before running this script.")
}

# VAF thresholds for deriving a genotype when the caller gives us none.
# Deliberately conservative: sites falling in the gaps are dropped rather
# than guessed, because a wrong genotype is worse than a missing one.
VAF_HOMREF_MAX <- 0.10
VAF_HET_MIN    <- 0.25
VAF_HET_MAX    <- 0.75
VAF_HOMALT_MIN <- 0.90

# ---------------------------------------------------------------------
# Read one normalised VCF into a site table with a usable genotype
# ---------------------------------------------------------------------
read_donor_vcf <- function(path, study_id) {
  fmt <- "%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%AD\t%DP\t%AF]\n"
  txt <- system2("bcftools", c("query", "-f", shQuote(fmt), shQuote(path)),
                 stdout = TRUE, stderr = FALSE)
  if (!length(txt)) {
    warning("no records read from ", path)
    return(NULL)
  }
  dt <- fread(text = paste(txt, collapse = "\n"), sep = "\t", header = FALSE,
              colClasses = "character", fill = TRUE)
  # bcftools emits one block of [GT AD DP AF] per sample column. Somatic
  # VCFs are often tumour+normal; take the FIRST sample block and record
  # how many there were, so 31d can flag it if the wrong column was used.
  n_extra <- ncol(dt) - 4L
  n_samples <- max(1L, n_extra %/% 4L)
  setnames(dt, 1:4, c("chrom", "pos", "ref", "alt"))
  gt_col <- 5L; ad_col <- 6L; dp_col <- 7L; af_col <- 8L
  dt[, gt_raw := if (ncol(dt) >= gt_col) dt[[gt_col]] else NA_character_]
  dt[, ad_raw := if (ncol(dt) >= ad_col) dt[[ad_col]] else NA_character_]
  dt[, dp_raw := if (ncol(dt) >= dp_col) dt[[dp_col]] else NA_character_]
  dt[, af_raw := if (ncol(dt) >= af_col) dt[[af_col]] else NA_character_]

  dt[, pos := as.integer(pos)]

  # --- variant allele fraction, from AF if present else from AD ----------
  vaf_from_ad <- function(ad) {
    vapply(strsplit(ad, ","), function(x) {
      x <- suppressWarnings(as.numeric(x))
      if (length(x) < 2L || any(is.na(x[1:2])) || sum(x[1:2]) == 0) return(NA_real_)
      x[2] / sum(x[1:2])
    }, numeric(1))
  }
  af_num <- suppressWarnings(as.numeric(sub(",.*$", "", dt$af_raw)))
  vaf_ad <- vaf_from_ad(dt$ad_raw)
  dt[, vaf := fifelse(!is.na(af_num), af_num, vaf_ad)]

  # --- genotype ---------------------------------------------------------
  gt_norm <- gsub("\\|", "/", dt$gt_raw)
  gt_norm[gt_norm %in% c(".", "./.", "", ".|.")] <- NA_character_
  # A caller that stamps the same GT on every row tells us nothing.
  gt_usable <- !all(is.na(gt_norm)) && length(unique(na.omit(gt_norm))) > 1L

  gt_from_vaf <- fcase(
    is.na(dt$vaf),                 NA_character_,
    dt$vaf <= VAF_HOMREF_MAX,      "0/0",
    dt$vaf >= VAF_HOMALT_MIN,      "1/1",
    dt$vaf >= VAF_HET_MIN & dt$vaf <= VAF_HET_MAX, "0/1",
    default = NA_character_        # intermediate VAF: subclonal, not germline
  )

  dt[, gt := if (gt_usable) fifelse(is.na(gt_norm), gt_from_vaf, gt_norm) else gt_from_vaf]
  dt[, gt_source := if (gt_usable) "FORMAT/GT" else "derived_from_VAF"]
  dt[, donor := study_id]
  dt[, n_sample_cols := n_samples]

  dt[!is.na(gt) & gt %in% c("0/0", "0/1", "1/1"),
     .(donor, chrom, pos, ref, alt, gt, vaf, gt_source, n_sample_cols)]
}

# ---------------------------------------------------------------------
# Load every prepared VCF
# ---------------------------------------------------------------------
prepped <- list.files(VCF_PREP_DIR, pattern = "\\.norm\\.vcf\\.gz$", full.names = TRUE)
if (!length(prepped)) {
  stop("No normalised VCFs in ", VCF_PREP_DIR, " - run 31a first.")
}

meta <- data.table(
  path     = prepped,
  base     = sub("\\.norm\\.vcf\\.gz$", "", basename(prepped))
)
meta[, study_id := sub("\\..*$", "", base)]
meta[, vcf_set  := sub("^[^.]+\\.", "", base)]   # filtered | unfiltered

message("Reading ", nrow(meta), " prepared VCF(s):")
sites <- rbindlist(lapply(seq_len(nrow(meta)), function(i) {
  d <- read_donor_vcf(meta$path[i], meta$study_id[i])
  if (is.null(d)) return(NULL)
  d[, vcf_set := meta$vcf_set[i]]
  message(sprintf("  %-10s %-10s %7d usable genotypes (%s)",
                  meta$study_id[i], meta$vcf_set[i], nrow(d), d$gt_source[1]))
  d
}), fill = TRUE)

if (!nrow(sites)) stop("No usable genotypes in any prepared VCF.")

fwrite(sites[, .N, by = .(donor, vcf_set, gt_source, gt)][order(donor, vcf_set, gt)],
       file.path(TABLES_DIR, "31b_genotype_counts_by_donor.tsv"), sep = "\t")

# ---------------------------------------------------------------------
# Build a multi-sample VCF for a given set of input VCFs
# ---------------------------------------------------------------------
# `fill` is the genotype given to a donor with no record at a site:
#   "missing" -> ./.   (honest: we do not know if it was sequenced)
#   "reffill" -> 0/0   (assumes the panel covered it and found no variant)
build_donor_vcf <- function(dat, out_prefix, fill) {
  donors <- sort(unique(dat$donor))
  wide <- dcast(dat, chrom + pos + ref + alt ~ donor, value.var = "gt",
                fun.aggregate = function(x) x[1])
  for (d in donors) {
    set(wide, which(is.na(wide[[d]])), d, if (fill == "reffill") "0/0" else "./.")
  }

  # Only sites where donors actually differ can separate them. Everything
  # else is dead weight for vireo and inflates apparent concordance in 31d.
  gtm <- as.matrix(wide[, ..donors])
  informative <- apply(gtm, 1L, function(r) {
    r <- r[r != "./."]
    length(unique(r)) > 1L
  })

  n_total <- nrow(wide)
  wide <- wide[informative]
  setorder(wide, chrom, pos)

  # --- write VCF --------------------------------------------------------
  fai <- fread(paste0(FASTA, ".fai"), header = FALSE, select = 1:2,
               col.names = c("name", "length"))
  # Match the no-chr naming 31a emits, same convention as PANEL_VCF.
  fai[, name := sub("^chr", "", name)]

  hdr <- c(
    "##fileformat=VCFv4.2",
    sprintf("##fileDate=%s", format(Sys.Date(), "%Y%m%d")),
    "##source=31b.vcf_demux_build_donor_vcf.R",
    sprintf("##INFO=<ID=NDONOR,Number=1,Type=Integer,Description=\"Donors with a called genotype\">"),
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    sprintf("##contig=<ID=%s,length=%d>", fai$name, fai$length),
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", donors), collapse = "\t")
  )

  n_called <- rowSums(gtm[informative, , drop = FALSE] != "./.")
  body <- data.table(
    CHROM  = wide$chrom,
    POS    = wide$pos,
    ID     = ".",
    REF    = wide$ref,
    ALT    = wide$alt,
    QUAL   = ".",
    FILTER = ".",
    INFO   = paste0("NDONOR=", n_called),
    FORMAT = "GT"
  )
  for (d in donors) body[[d]] <- wide[[d]]

  vcf_txt <- file.path(DONOR_VCF_DIR, paste0(out_prefix, "_", fill, ".vcf"))
  writeLines(hdr, vcf_txt)
  fwrite(body, vcf_txt, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)

  out_gz <- paste0(vcf_txt, ".gz")
  system2("bgzip", c("-f", shQuote(vcf_txt)))
  system2("bcftools", c("index", "-f", "-t", shQuote(out_gz)))

  message(sprintf("  %-34s %6d informative / %6d sites, %d donors",
                  basename(out_gz), nrow(wide), n_total, length(donors)))

  data.table(vcf = basename(out_gz), fill = fill, n_donors = length(donors),
             n_sites_total = n_total, n_sites_informative = nrow(wide))
}

# ---------------------------------------------------------------------
# Two site sets x two fill strategies
# ---------------------------------------------------------------------
# "filtered" = only the somatic-filter-passing call sets, i.e. what you would
#   have for every patient today.
# "union"    = filtered plus the unfiltered call set where one exists (only
#   HBDN498/16436319). Unfiltered call sets retain the germline SNPs that
#   somatic filtering strips out, which is exactly the signal vireo needs -
#   so the difference between these two is the headline result of the chain.
message("\nBuilding donor VCFs:")
summ <- rbindlist(list(
  build_donor_vcf(sites[vcf_set == "filtered"], "donors_filtered", "missing"),
  build_donor_vcf(sites[vcf_set == "filtered"], "donors_filtered", "reffill"),
  build_donor_vcf(sites,                        "donors_union",    "missing"),
  build_donor_vcf(sites,                        "donors_union",    "reffill")
))
fwrite(summ, file.path(TABLES_DIR, "31b_donor_vcf_summary.tsv"), sep = "\t")

# Site list for the optional 31c2 cellsnp-lite re-run: the union of every
# patient variant position, so we can get scRNA allele counts at sites the
# 1000G panel does not include.
all_sites <- unique(sites[, .(chrom, pos, ref, alt)])
setorder(all_sites, chrom, pos)
fwrite(all_sites, file.path(DONOR_VCF_DIR, "donor_sites_union.tsv"), sep = "\t")

message("\nDone.")
message("  donor VCFs -> ", DONOR_VCF_DIR)
message("  summary    -> ", file.path(TABLES_DIR, "31b_donor_vcf_summary.tsv"))
message("")
message("Check n_sites_informative. Vireo needs sites that are both")
message("informative between donors AND expressed/covered in scRNA. If the")
message("filtered set has only tens of informative sites, expect it to fail")
message("to name donors - 31d quantifies exactly how far short it falls.")
message("")
message("Next: bash ", file.path(script_dir, "31c.vcf_demux_vireo.sh"))
