#!/usr/bin/env python3
"""Build the AML proteome-prediction dataset inventory workbook."""

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.comments import Comment

FONT = "Arial"
HDR_FILL = PatternFill("solid", fgColor="1F3864")
HDR_FONT = Font(name=FONT, bold=True, color="FFFFFF", size=10)
BODY = Font(name=FONT, size=10)
BOLD = Font(name=FONT, size=10, bold=True)
TITLE = Font(name=FONT, size=14, bold=True, color="1F3864")
YELLOW = PatternFill("solid", fgColor="FFFF00")
GREEN_FILL = PatternFill("solid", fgColor="E2EFDA")
RED_FILL = PatternFill("solid", fgColor="FCE4E4")
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

wb = Workbook()

# --------------------------------------------------------------------------
# README
# --------------------------------------------------------------------------
ws = wb.active
ws.title = "README"
rows = [
    ("AML proteome-prediction project - dataset inventory", None),
    ("", None),
    ("Purpose", "Candidate public datasets for training a model that predicts per-cell-type AML "
               "proteomes from scRNA-seq / bulk RNA-seq."),
    ("Compiled", "2026-07-29 / 2026-07-30"),
    ("Project path", "/scratch/users/nbartonicek/projects/amgen/scripts/nn_scripts/"),
    ("", None),
    ("IMPORTANT - what 'On disk' means", None),
    ("", "No datasets have been downloaded for this project yet. The rows marked 'On disk' are files "
         "that were ALREADY present in amgen/proteome/ before this survey began. Everything else is "
         "marked 'Missing' and still needs to be retrieved."),
    ("", None),
    ("Sheets", None),
    ("Inventory", "All candidate datasets, one row each, with Status = On disk / Missing."),
    ("Files_on_disk", "Actual files currently in amgen/proteome/, with sizes and dimensions."),
    ("Summary", "Counts by status and tier (formula-driven from the Inventory sheet)."),
    ("", None),
    ("Tier definitions", None),
    ("Tier A", "Bulk matched proteome + transcriptome. Large N, no cell-type resolution on its own."),
    ("Tier B", "Sorted / cell-type-resolved proteomes. Small N, most directly supervised."),
    ("Tier C", "Single-cell matched RNA + surface protein (CITE-seq / Abseq). The per-cell-type labels."),
    ("Tier D", "Transcriptome-only references. No protein, but needed for cell-type annotation."),
    ("", None),
    ("Verification", "Accessions were pulled directly from the PRIDE, PDC, GEO and EuropePMC REST APIs "
                     "on 2026-07-29, except rows whose Access column reads 'UNVERIFIED' - those are "
                     "behind publisher paywalls that blocked automated retrieval and must be confirmed "
                     "by hand before use."),
    ("", None),
    ("Assumption", "Sample counts (N) are as reported by the source repository or publication. Where a "
                   "study deposited several fractions under separate accessions, N is the patient/case "
                   "count, not the aliquot count."),
]
ws["A1"] = rows[0][0]
ws["A1"].font = TITLE
r = 3
for label, text in rows[2:]:
    if label and text is None:
        ws.cell(r, 1, label).font = BOLD
    else:
        ws.cell(r, 1, label).font = BODY
        c = ws.cell(r, 2, text)
        c.font = BODY
        c.alignment = Alignment(wrap_text=True, vertical="top")
    r += 1
ws.column_dimensions["A"].width = 32
ws.column_dimensions["B"].width = 105
for row in ws.iter_rows(min_row=1, max_row=r):
    ws.row_dimensions[row[0].row].height = None
ws["B8"].fill = YELLOW

# --------------------------------------------------------------------------
# Inventory
# --------------------------------------------------------------------------
ws = wb.create_sheet("Inventory")
headers = ["Tier", "Dataset / Study", "Year", "Protein modality", "Matched RNA data",
           "N (cases)", "Repository", "Accession", "Access", "Status", "Priority",
           "Download URL", "Notes"]

D = [
    # ---------------- ON DISK ----------------
    ["B", "Leucegene AML surfaceome atlas (Bordeleau et al., Cell Rep)", 2024,
     "Surfaceome MS (MaxQuant, processed matrix)", "Yes - Leucegene bulk RNA-seq (also on disk)",
     100, "PRIDE / local", "PXD043772; PXD044480", "Open", "On disk", "-",
     "https://www.ebi.ac.uk/pride/archive/projects/PXD043772",
     "Processed matrix on disk: 4,539 proteins x 111 columns. 87 samples overlap the transcriptome design."],
    ["A", "Leucegene bulk transcriptome read counts", 2024,
     "n/a (RNA side)", "Is the RNA side", 430, "GEO / local", "GSE241989", "Open", "On disk", "-",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241989",
     "On disk: 57,757 genes x 714 columns; design lists 430 samples."],
    ["C", "Knorr et al. AML antigen evaluation - supplementary tables", 2023,
     "Supplementary protein tables (S2_File, snRNP200)", "Companion CITE-seq not yet downloaded",
     None, "Publication supplement", "doi:10.1038/s43018-023-00656-2", "Open", "On disk", "-",
     "https://www.nature.com/articles/s43018-023-00656-2",
     "Supplementary files only. The actual CITE-seq matrices (GSE220474) are still missing."],
    ["D", "Single scRNA-seq sample 09H010 (Leucegene)", 2023,
     "n/a (RNA only)", "Is the RNA side", 1, "GEO", "GSM7747227", "Open", "On disk", "-",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7747227",
     "One sample only (barcodes/features/matrix). Not a cohort."],
    ["B", "MaxQuant evidence.txt (surfaceome run)", None,
     "Peptide-level MS evidence", "-", None, "local", "n/a", "Open", "On disk", "-", "",
     "554 MB peptide evidence table. Provenance to confirm - assumed to accompany the Leucegene surfaceome run."],
    ["B", "ProteinQuant rerun (2119KK_S1_C)", None,
     "Protein quantification table", "-", None, "local", "n/a", "Open", "On disk", "-", "",
     "In-house file; provenance to confirm."],

    # ---------------- TIER A - MISSING ----------------
    ["A", "CPTAC AML - proteome (Chu/Hsiao et al., Nat Cancer)", 2026,
     "TMT18 global proteome", "Yes - Beat AML 2.0 bulk RNA-seq", 164, "PDC", "PDC000554", "Open",
     "Missing", "1", "https://pdc.cancer.gov/pdc/study/PDC000554",
     "164 cases / 211 aliquots. Backbone training set. No embargo."],
    ["A", "CPTAC AML - phosphoproteome", 2026, "TMT18 phosphoproteome",
     "Yes - Beat AML 2.0", 164, "PDC", "PDC000556", "Open", "Missing", "1",
     "https://pdc.cancer.gov/pdc/study/PDC000556", "Same cases as PDC000554."],
    ["A", "CPTAC AML - acetylome", 2026, "TMT18 acetylome", "Yes - Beat AML 2.0", 164, "PDC",
     "PDC000558", "Open", "Missing", "2", "https://pdc.cancer.gov/pdc/study/PDC000558",
     "Unusual modality; optional for a first model."],
    ["A", "CPTAC AML - glycoproteome", 2026, "TMT18 glycoproteome", "Yes - Beat AML 2.0", 164,
     "PDC", "PDC000560", "Open", "Missing", "2", "https://pdc.cancer.gov/pdc/study/PDC000560",
     "Relevant if surface glycoproteins are a target class."],
    ["A", "CPTAC AML - metabolome", 2026, "Label-free metabolome", "Yes - Beat AML 2.0", 98,
     "PDC", "PDC000561", "Open", "Missing", "3", "https://pdc.cancer.gov/pdc/study/PDC000561",
     "Not needed for RNA->protein; download only if scope widens."],
    ["A", "CPTAC AML - lipidome", 2026, "Label-free lipidome", "Yes - Beat AML 2.0", 98, "PDC",
     "PDC000562", "Open", "Missing", "3", "https://pdc.cancer.gov/pdc/study/PDC000562",
     "As above."],
    ["A", "Beat AML baseline clinical - proteome (Gosline/PNNL)", 2022, "TMT11 global proteome",
     "Yes - Beat AML 2.0 RNA-seq + ex vivo drug response", 211, "PDC", "PDC000477", "Open",
     "Missing", "1", "https://pdc.cancer.gov/pdc/study/PDC000477",
     "Largest single matched cohort by case count."],
    ["A", "Beat AML baseline clinical - phosphoproteome", 2022, "TMT11 phosphoproteome",
     "Yes - Beat AML 2.0", 211, "PDC", "PDC000478", "Open", "Missing", "2",
     "https://pdc.cancer.gov/pdc/study/PDC000478", "Same cases as PDC000477."],
    ["A", "Jayavelu et al. - proteogenomic subtypes of AML (Cancer Cell)", 2022,
     "LFQ proteome, bone marrow blasts", "Yes - DNA/RNA-seq on same patients", 177, "PRIDE",
     "PXD023090", "Open (RNA may be controlled)", "Missing", "2",
     "https://www.ebi.ac.uk/pride/archive/projects/PXD023090",
     "252 profiled, 177 analysed. Independent validation cohort."],
    ["A", "Kramer / Ley et al. - proteomic & phosphoproteomic landscapes (Blood)", 2022,
     "TMT + LFQ proteome, phosphoproteome", "Yes - TCGA-LAML RNA-seq, same patients", 44,
     "MassIVE", "MSV000089028; MSV000089029; MSV000089035", "Open", "Missing", "2",
     "https://proteomics.leylab.org/",
     "44 AML + 6 healthy BM controls. Processed tables easier to take from the portal than raw MassIVE."],
    ["A", "Stratmann et al. - relapse proteogenomics, adults + children (Leukemia)", 2022,
     "HiRIEF LC-MS/MS proteome", "Partial (subset)", 69, "PRIDE", "PXD031107", "Open", "Missing",
     "3", "https://www.ebi.ac.uk/pride/archive/projects/PXD031107",
     "47 adult + 22 paediatric relapse; 42 paired diagnosis samples."],
    ["A", "SWOG - proteogenomics of highly enriched viable blasts", 2025,
     "Orbitrap Fusion proteome", "Yes (proteogenomic design)", None, "PRIDE", "PXD029216", "Open",
     "Missing", "3", "https://www.ebi.ac.uk/pride/archive/projects/PXD029216",
     "Viable-blast enrichment means less non-leukaemic contamination."],
    ["A", "CPTAC - Kids First paediatric AML - proteome", 2026, "TMT18 proteome",
     "Kids First genomics", 99, "PDC", "PDC000604", "Open", "Missing", "3",
     "https://pdc.cancer.gov/pdc/study/PDC000604", "Paediatric; useful as an out-of-distribution test."],
    ["A", "CPTAC - Kids First paediatric AML - phosphoproteome", 2026, "TMT18 phosphoproteome",
     "Kids First genomics", 99, "PDC", "PDC000602", "Open", "Missing", "3",
     "https://pdc.cancer.gov/pdc/study/PDC000602", "As above."],
    ["A", "Proteogenomic subtyping + ex vivo drug response (npj Precis Oncol)", 2026,
     "Q Exactive HF proteome", "Genomics + drug response", None, "PRIDE", "PXD061758", "Open",
     "Missing", "3", "https://www.ebi.ac.uk/pride/archive/projects/PXD061758",
     "Recent; sample count to confirm."],
    ["A", "Global proteomic profiling of paediatric AML (AML02 trial)", 2023, "Q Exactive HF proteome",
     "Not stated", 16, "PRIDE", "PXD043982", "Open", "Missing", "4",
     "https://www.ebi.ac.uk/pride/archive/projects/PXD043982", "Pilot study, small N."],
    ["A", "4D label-free proteomics, 32 leukaemia patients (Cell Rep Med)", 2026,
     "timsTOF Pro 2 LFQ proteome", "Not stated", 32, "PRIDE", "PXD069989", "Open", "Missing", "4",
     "https://www.ebi.ac.uk/pride/archive/projects/PXD069989", "Mixed leukaemia, not AML-only."],

    # ---------------- TIER B - MISSING ----------------
    ["B", "Raffel et al. - quantitative proteomics of AML stem cells (Blood)", 2020,
     "Proteome of FACS-sorted LSC / blast / normal HSC", "Yes", None, "PRIDE (assumed)",
     "TO BE CONFIRMED", "UNVERIFIED", "Missing", "1", "",
     "HIGH VALUE - sorted-population proteome is the closest thing to per-cell-type ground truth. "
     "Accession behind a paywall; confirm by hand."],
    ["B", "de Boer et al. - genetically distinct AML subclones (Cancer Cell)", 2018,
     "Proteome of prospectively isolated subclones", "Not stated", None, "PRIDE (assumed)",
     "TO BE CONFIRMED", "UNVERIFIED", "Missing", "3", "",
     "EuropePMC lists a PRIDE cross-reference but the accession is not exposed. Confirm by hand."],
    ["B", "Leucegene surfaceome - RAW MS files", 2024, "Raw MS (LFQ + TMT 6-plex)",
     "Yes - Leucegene RNA-seq", 100, "PRIDE", "PXD043772; PXD044480", "Open", "Missing", "4",
     "https://www.ebi.ac.uk/pride/archive/projects/PXD044480",
     "Only needed if reprocessing from raw; the processed matrix is already on disk."],

    # ---------------- TIER C - MISSING ----------------
    ["C", "Triana et al. - single-cell proteo-genomic reference maps (Nat Immunol)", 2021,
     "Abseq surface protein, 97-197 markers", "Yes - same cells (CITE-seq style)", None,
     "figshare / EGA", "figshare project 94469; EGAS00001005593", "Processed open; FASTQs controlled",
     "Missing", "1",
     "https://figshare.com/projects/Single-cell_proteo-genomic_reference_maps_of_the_human_hematopoietic_system/94469",
     "70,017 cells across healthy young, healthy aged and AML. Take the processed Seurat objects."],
    ["C", "Immunophenotype-coupled transcriptomic atlas of human haematopoietic progenitors (Nat Immunol)",
     2024, "CITE-seq, 132-antibody panel", "Yes - same cells", 68, "GEO", "GSE245108", "Open",
     "Missing", "1", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245108",
     ">80 stem/progenitor/immune/stromal states in primary human bone marrow. Panel optimised from 266 antibodies."],
    ["C", "Knorr et al. - AML CITE-seq (Nat Cancer)", 2023, "CITE-seq, 131-antibody panel",
     "Yes - same cells", 11, "GEO", "GSE220474", "Open", "Missing", "1",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220474",
     "8 newly diagnosed AML + 3 age-matched healthy donors. Supplementary tables already on disk."],
    ["C", "Multimodal atlas of AML surface heterogeneity (iScience)", 2026,
     "CITE-seq, 81 antigens + matched flow cytometry", "Yes - same cells", 26, "GEO",
     "TO BE CONFIRMED", "UNVERIFIED (paper is CC-BY)", "Missing", "2", "",
     "378,284 cells; paired diagnosis AND relapse per patient. Accession not retrievable automatically."],
    ["C", "Single-cell transcriptomic and proteomic analysis of AML patients", None, "CITE-seq",
     "Yes - same cells", 24, "GEO", "GSE271741", "Open", "Missing", "2",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271741", "Found via GEO sweep; needs appraisal."],
    ["C", "Deconvoluting clonal and cellular architecture in IDH-mutant AML", None, "CITE-seq",
     "Yes - same cells", 130, "GEO", "GSE230559", "Open", "Missing", "2",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230559",
     "Large sample count; IDH-mutant-specific so may skew the training distribution."],
    ["C", "High-throughput quantification of cell-surface proteins", None, "CITE-seq",
     "Yes - same cells", 21, "GEO", "GSE268052", "Open", "Missing", "3",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268052", "Found via GEO sweep; needs appraisal."],
    ["C", "Wegmann et al. - drug resistance in AML (Nat Commun)", 2024,
     "Proteomics (MassIVE) + scRNA + scDNA", "Yes", None, "EGA / MassIVE",
     "EGAD50000000822-824; MSV000092970", "CONTROLLED - Tumor Profiler Center approval", "Missing",
     "4", "https://tumorprofilercenter.ch/contacts",
     "Requires a data access application. Start early if wanted."],
    ["C", "Karakaslar et al. - NPM1-mutant AML at single-cell resolution (Leukemia)", 2025,
     "Single-cell (modality to confirm)", "Unknown", None, "Unknown", "TO BE CONFIRMED",
     "UNVERIFIED", "Missing", "4", "", "Paywalled; confirm whether it includes protein measurements at all."],

    # ---------------- TIER D - MISSING ----------------
    ["D", "van Galen et al. - AML + healthy BM scRNA-seq reference", 2019, "n/a (RNA only)",
     "Is the RNA side", None, "GEO", "GSE116256", "Open", "Missing", "1",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116256",
     "Standard AML scRNA reference; used by Knorr et al. for cell-type labels."],
    ["D", "Beat AML 2.0 - bulk RNA-seq and drug response", 2022, "n/a (RNA only)",
     "Is the RNA side", None, "GitHub / Vizome", "BeatAML2", "Open", "Missing", "1",
     "https://biodev.github.io/BeatAML2/",
     "REQUIRED - this is the transcriptome half of PDC000554 and PDC000477."],
    ["D", "TCGA-LAML - bulk RNA-seq", None, "n/a (RNA only)", "Is the RNA side", None, "GDC",
     "TCGA-LAML", "Open", "Missing", "2", "https://portal.gdc.cancer.gov/projects/TCGA-LAML",
     "REQUIRED - the transcriptome half of the Kramer/Ley proteomics."],
    ["D", "Lasry et al. - AML immune microenvironment scRNA-seq (Nat Cancer)", 2022,
     "n/a (RNA only)", "Is the RNA side", None, "GEO", "TO BE CONFIRMED", "UNVERIFIED", "Missing",
     "4", "", "PMC full text was not retrievable; accession needs manual confirmation."],
    ["D", "Lilljebjorn et al. - AML cellular state space (Nat Commun)", 2025, "n/a (RNA only)",
     "Is the RNA side", None, "EGA", "EGAD50000001574-1577", "CONTROLLED", "Missing", "4",
     "https://www.nature.com/articles/s41467-025-66546-6", "Requires a data access application."],
]

ws.append(headers)
for c in ws[1]:
    c.font = HDR_FONT
    c.fill = HDR_FILL
    c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
ws.freeze_panes = "A2"

for row in D:
    ws.append(row)

widths = [6, 52, 7, 32, 34, 10, 18, 30, 26, 10, 9, 52, 62]
for i, w in enumerate(widths, start=1):
    ws.column_dimensions[get_column_letter(i)].width = w

last = ws.max_row
for r_ in range(2, last + 1):
    for c_ in range(1, len(headers) + 1):
        cell = ws.cell(r_, c_)
        cell.font = BODY
        cell.border = BORDER
        cell.alignment = Alignment(vertical="top",
                                   wrap_text=c_ in (2, 4, 5, 8, 9, 12, 13),
                                   horizontal="center" if c_ in (1, 3, 6, 10, 11) else "left")
    status = ws.cell(r_, 10).value
    fill = GREEN_FILL if status == "On disk" else RED_FILL
    ws.cell(r_, 10).fill = fill
    ws.cell(r_, 10).font = BOLD
    if ws.cell(r_, 9).value and "UNVERIFIED" in str(ws.cell(r_, 9).value):
        ws.cell(r_, 8).fill = YELLOW

ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{last}"
ws.cell(1, 10).comment = Comment(
    "'On disk' = already present in amgen/proteome/ before this survey. "
    "Nothing has been downloaded for this project yet.", "inventory")
ws.cell(1, 11).comment = Comment(
    "1 = download first (backbone), 2 = second wave, 3 = useful, 4 = optional / needs approval.",
    "inventory")

# --------------------------------------------------------------------------
# Files_on_disk
# --------------------------------------------------------------------------
ws2 = wb.create_sheet("Files_on_disk")
ws2["A1"] = "Files currently in /scratch/users/nbartonicek/projects/amgen/proteome/"
ws2["A1"].font = TITLE
ws2["A2"] = "Listing verified 2026-07-29. Sizes as reported by ls -lh."
ws2["A2"].font = Font(name=FONT, size=9, italic=True)

fh = ["File", "Size", "Dimensions", "Corresponds to", "Notes"]
frows = [
    ["leucegene_surfaceome_maxquant_raw_output.tsv", "2.6M", "4,539 rows x 112 cols",
     "Leucegene surfaceome (PXD043772 / PXD044480)", "Processed MaxQuant protein matrix"],
    ["leucegene_surfaceome_design.tsv", "2.4K", "100 samples",
     "Leucegene surfaceome", "Columns: bclq_id, batch, subgroup, FAB"],
    ["leucegene_transcriptome_readcounts.tsv", "112M", "57,757 rows x 715 cols",
     "Leucegene bulk RNA-seq (GSE241989)", "Raw read counts"],
    ["leucegene_transcriptome_design.tsv", "12K", "430 samples",
     "Leucegene bulk RNA-seq", "Columns: sample, FAB, subgroup, comparison flag"],
    ["snRNP200_intact.tsv", "5.3M", "-", "Knorr et al. 2023 (Nat Cancer)", "Supplementary table"],
    ["S2_File.xlsx / S2_File.csv", "1.4M / 159K", "-", "Knorr et al. 2023", "Supplementary file"],
    ["GSM7747227_09H010-matrix.mtx.gz (+ barcodes, features)", "44M", "1 sample",
     "GEO GSM7747227", "Single scRNA-seq sample (Leucegene 09H010)"],
    ["evidence.txt", "554M", "-", "Provenance to confirm", "MaxQuant peptide-level evidence table"],
    ["2119KK_S1_C_ProteinQuant_Rerun.txt", "699K", "-", "Provenance to confirm",
     "In-house protein quantification rerun"],
]
ws2.append([])
ws2.append(fh)
hdr_row = ws2.max_row
for c in ws2[hdr_row]:
    c.font = HDR_FONT
    c.fill = HDR_FILL
    c.alignment = Alignment(horizontal="center", wrap_text=True)
for row in frows:
    ws2.append(row)
for i, w in enumerate([54, 12, 26, 44, 46], start=1):
    ws2.column_dimensions[get_column_letter(i)].width = w
for r_ in range(hdr_row + 1, ws2.max_row + 1):
    for c_ in range(1, 6):
        ws2.cell(r_, c_).font = BODY
        ws2.cell(r_, c_).border = BORDER
        ws2.cell(r_, c_).alignment = Alignment(vertical="top", wrap_text=c_ in (1, 4, 5))

n = ws2.max_row + 2
ws2.cell(n, 1, "Matched pairs available right now:").font = BOLD
ws2.cell(n, 2, 87).font = Font(name=FONT, size=10, bold=True, color="C00000")
ws2.cell(n, 3, "samples with BOTH surfaceome proteomics and bulk transcriptome").font = BODY
ws2.cell(n, 2).comment = Comment(
    "Computed as the intersection of the bclq_id column of leucegene_surfaceome_design.tsv "
    "(100 samples) and the sample column of leucegene_transcriptome_design.tsv (430 samples), "
    "verified on the cluster 2026-07-29.", "inventory")
ws2.cell(n, 2).fill = YELLOW

# --------------------------------------------------------------------------
# Summary
# --------------------------------------------------------------------------
ws3 = wb.create_sheet("Summary")
ws3["A1"] = "Summary"
ws3["A1"].font = TITLE
ws3["A2"] = "All figures are formulas over the Inventory sheet."
ws3["A2"].font = Font(name=FONT, size=9, italic=True)

rng_status = f"Inventory!$J$2:$J${last}"
rng_tier = f"Inventory!$A$2:$A${last}"
rng_pri = f"Inventory!$K$2:$K${last}"
rng_acc = f"Inventory!$I$2:$I${last}"

ws3["A4"] = "By status"; ws3["A4"].font = BOLD
ws3["A5"] = "On disk"; ws3["B5"] = f'=COUNTIF({rng_status},"On disk")'
ws3["A6"] = "Missing"; ws3["B6"] = f'=COUNTIF({rng_status},"Missing")'
ws3["A7"] = "Total"; ws3["B7"] = "=SUM(B5:B6)"
ws3["A7"].font = BOLD; ws3["B7"].font = BOLD

ws3["A9"] = "By tier"; ws3["A9"].font = BOLD
ws3["A10"] = "Tier"; ws3["B10"] = "On disk"; ws3["C10"] = "Missing"; ws3["D10"] = "Total"
for c in ws3[10]:
    if c.value:
        c.font = HDR_FONT; c.fill = HDR_FILL; c.alignment = Alignment(horizontal="center")
tiers = [("A", "Bulk matched proteome + RNA"), ("B", "Sorted / cell-type proteome"),
         ("C", "Single-cell RNA + protein"), ("D", "Transcriptome-only reference")]
r_ = 11
for t, desc in tiers:
    ws3.cell(r_, 1, t)
    ws3.cell(r_, 2, f'=COUNTIFS({rng_tier},$A{r_},{rng_status},"On disk")')
    ws3.cell(r_, 3, f'=COUNTIFS({rng_tier},$A{r_},{rng_status},"Missing")')
    ws3.cell(r_, 4, f"=SUM(B{r_}:C{r_})")
    ws3.cell(r_, 5, desc)
    r_ += 1
ws3.cell(r_, 1, "Total").font = BOLD
ws3.cell(r_, 2, "=SUM(B11:B14)").font = BOLD
ws3.cell(r_, 3, "=SUM(C11:C14)").font = BOLD
ws3.cell(r_, 4, "=SUM(D11:D14)").font = BOLD

ws3["A17"] = "Missing datasets by download priority"; ws3["A17"].font = BOLD
pri = [("1", "Download first - backbone of the training set"),
       ("2", "Second wave - independent cohorts and extra modalities"),
       ("3", "Useful but not on the critical path"),
       ("4", "Optional, small, or needs a data access application")]
ws3["A18"] = "Priority"; ws3["B18"] = "Count"; ws3["C18"] = "Meaning"
for c in ws3[18]:
    if c.value:
        c.font = HDR_FONT; c.fill = HDR_FILL; c.alignment = Alignment(horizontal="center")
r_ = 19
for p, desc in pri:
    ws3.cell(r_, 1, p)
    ws3.cell(r_, 2, f'=COUNTIFS({rng_pri},$A{r_},{rng_status},"Missing")')
    ws3.cell(r_, 3, desc)
    r_ += 1

ws3.cell(r_ + 1, 1, "Accessions still UNVERIFIED").font = BOLD
ws3.cell(r_ + 1, 2, f'=COUNTIF({rng_acc},"*UNVERIFIED*")').font = BOLD
ws3.cell(r_ + 1, 2).fill = YELLOW
ws3.cell(r_ + 1, 3, "Paywalled - must be confirmed by hand before downloading").font = BODY
ws3.cell(r_ + 2, 1, "Datasets needing a data access application").font = BODY
ws3.cell(r_ + 2, 2, f'=COUNTIF({rng_acc},"*CONTROLLED*")').font = BODY
ws3.cell(r_ + 2, 3, "EGA / Tumor Profiler Center - start early if wanted").font = BODY

for i, w in enumerate([34, 12, 52, 10, 34], start=1):
    ws3.column_dimensions[get_column_letter(i)].width = w
for row in ws3.iter_rows(min_row=4, max_row=ws3.max_row, max_col=5):
    for c in row:
        if c.font is None or c.font.size is None:
            c.font = BODY
        if c.value is not None and c.font.bold is not True and c.fill.fgColor.rgb != "00FFFF00":
            if c.font.color is None or c.font.color.rgb != "FFFFFFFF":
                c.font = Font(name=FONT, size=10, bold=c.font.bold)

out = "/private/tmp/claude-428164798/-Users-bartoniceknenad/5d4fc8f2-9770-44fe-ac46-2bbe3734dbab/scratchpad/AML_proteome_dataset_inventory.xlsx"
wb.save(out)
print("saved", out)
