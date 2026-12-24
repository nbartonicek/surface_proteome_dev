#!/usr/bin/env python3
"""Analytical plan for the AML per-cell-type proteome prediction project."""

from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

FONT = "Arial"
NAVY = RGBColor(0x1F, 0x38, 0x64)
BLUE2 = RGBColor(0x2E, 0x4E, 0x7E)
GREY = RGBColor(0x59, 0x59, 0x59)

doc = Document()

# page setup: A4 with 1.9 cm margins
for s in doc.sections:
    s.page_width = Cm(21.0)
    s.page_height = Cm(29.7)
    for attr in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
        setattr(s, attr, Cm(1.9))

normal = doc.styles["Normal"]
normal.font.name = FONT
normal.font.size = Pt(10.5)
normal._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
normal.paragraph_format.space_after = Pt(6)
normal.paragraph_format.line_spacing = 1.15


def shade(cell, hexcolor):
    el = OxmlElement("w:shd")
    el.set(qn("w:val"), "clear")
    el.set(qn("w:color"), "auto")
    el.set(qn("w:fill"), hexcolor)
    cell._tc.get_or_add_tcPr().append(el)


def rule(p):
    pPr = p._p.get_or_add_pPr()
    pbdr = OxmlElement("w:pBdr")
    bottom = OxmlElement("w:bottom")
    bottom.set(qn("w:val"), "single")
    bottom.set(qn("w:sz"), "6")
    bottom.set(qn("w:color"), "BFBFBF")
    pbdr.append(bottom)
    pPr.append(pbdr)


def para(text="", size=10.5, bold=False, italic=False, color=None, after=6, align=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after)
    if align:
        p.alignment = align
    r = p.add_run(text)
    r.font.name = FONT
    r.font.size = Pt(size)
    r.bold = bold
    r.italic = italic
    if color:
        r.font.color.rgb = color
    return p


def runs(pairs, size=10.5, after=6):
    """pairs: list of (text, bold)"""
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after)
    for text, bold in pairs:
        r = p.add_run(text)
        r.font.name = FONT
        r.font.size = Pt(size)
        r.bold = bold
    return p


def heading(text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(16 if level == 1 else 12)
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    r.font.name = FONT
    r.bold = True
    r.font.size = Pt(15 if level == 1 else 11.5)
    r.font.color.rgb = NAVY if level == 1 else BLUE2
    # make it a real outline-level heading so navigation/TOC works
    p.style = doc.styles["Heading 1" if level == 1 else "Heading 2"]
    for rr in p.runs:
        rr.font.name = FONT
        rr.bold = True
        rr.font.size = Pt(15 if level == 1 else 11.5)
        rr.font.color.rgb = NAVY if level == 1 else BLUE2
    return p


def bullet(text, size=10.5):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.15
    r = p.add_run(text)
    r.font.name = FONT
    r.font.size = Pt(size)
    return p


def table(headers, rows, widths_cm, font_size=9):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    hdr = t.rows[0]
    for i, h in enumerate(headers):
        c = hdr.cells[i]
        c.text = ""
        p = c.paragraphs[0]
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run(h)
        r.font.name = FONT
        r.font.size = Pt(font_size)
        r.bold = True
        r.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
        shade(c, "1F3864")
    for ri, row in enumerate(rows):
        cells = t.add_row().cells
        for i, val in enumerate(row):
            cells[i].text = ""
            p = cells[i].paragraphs[0]
            p.paragraph_format.space_after = Pt(2)
            r = p.add_run(str(val))
            r.font.name = FONT
            r.font.size = Pt(font_size)
            if ri % 2:
                shade(cells[i], "F2F5FA")
    for row in t.rows:
        for i, w in enumerate(widths_cm):
            row.cells[i].width = Cm(w)
    return t


# ===========================================================================
# TITLE BLOCK
# ===========================================================================
para("Predicting cell-type-resolved proteomes in AML from transcriptomic data",
     size=17, bold=True, color=NAVY, after=2)
para("Analytical plan", size=12.5, color=GREY, after=12)

table(["Field", "Value"], [
    ["Project", "amgen — AML surface proteome"],
    ["Sub-project", "nn_scripts (neural-network proteome prediction)"],
    ["Working directory", "/scratch/users/nbartonicek/projects/amgen/scripts/nn_scripts/"],
    ["Author", "Nenad Bartonicek"],
    ["Date", "5 August 2026"],
    ["Status", "Draft v4 — genotype dimension added; cohort n≈10 now, ~40 expected"],
    ["Companion file", "AML_proteome_dataset_inventory.xlsx"],
], [4.3, 12.9])

rule(para("", after=10))

# ===========================================================================
heading("1. Aim", 1)
para("To build and validate a model that predicts the proteome of individual cell types in acute "
     "myeloid leukaemia from transcriptomic input, so that protein-level abundance — in particular "
     "cell-surface protein abundance — can be estimated for samples where only RNA has been measured.")
para("The immediate application is immunotherapeutic target selection: identifying surface proteins "
     "that are abundant on AML blasts or leukaemic stem cells but not on the normal haematopoietic "
     "cells that must be spared.")

# ===========================================================================
heading("2. Rationale and problem statement", 1)
para("mRNA abundance is a weak predictor of protein abundance. Across tissues, transcript level "
     "typically explains only a minority of the variance in protein level, because translation rate, "
     "protein half-life, complex stoichiometry and post-translational trafficking all intervene. For "
     "cell-surface proteins the gap is worse still, since surface presentation depends on trafficking "
     "and shedding rather than on transcription alone. A CAR-T or antibody–drug conjugate target "
     "nominated purely on transcript evidence is therefore an unreliable nomination.")
para("At the same time, the data landscape is asymmetric. Single-cell transcriptomics is abundant and "
     "cheap; single-cell proteomics is scarce and, where it exists as CITE-seq, is restricted to a "
     "panel of roughly 80–200 antibodies. Deep unbiased proteomes exist only in bulk, where the "
     "cell-type signal has already been averaged away.")
runs([("The central problem is therefore one of transfer: ", True),
      ("we have deep proteomes without cell-type resolution, and cell-type resolution without deep "
       "proteomes. The model must borrow strength across the two.", False)])

heading("2a. Scope: what is realistically achievable", 2)
runs([("The honest target is cell-STATE proteomes, not true single-cell proteomes. ", True),
      ("That distinction should be made explicitly wherever this work is presented, because the phrase "
       "‘per-cell-type proteome’ invites the stronger reading. What the data can support is the average "
       "proteome of a handful of broad AML and normal states, with patient-specific deviation on top.", False)])
para("Cohort size as of 5 August 2026: approximately 10 specimens in hand, with about 30 more "
     "expected — roughly 40 in total. That trajectory should drive the staging of the work, because "
     "what is estimable at n≈10 and at n≈40 differ substantially.")
table(["Objective", "At n≈10 (now)", "At n≈40 (with incoming)"], [
    ["Average protein profiles of broad AML / normal cell states",
     "3–4 states only; anything finer is not identifiable",
     "4–6 states, which is the useful resolution for this biology"],
    ["Patient-specific profiles of CITE-seq panel proteins",
     "Marginal — directly supervised, but very few patients",
     "Reasonable, and the natural primary deliverable"],
    ["Patient-specific profiles of thousands of MS proteins",
     "Not credible; do not attempt",
     "Possible only with strong shrinkage and experimental validation"],
    ["Driver-genotype effects within matched states",
     "Not estimable in-house — most genotype classes will hold one or two patients",
     "A few broad genotype axes become testable, not individual mutations"],
], [4.8, 6.1, 6.1])
para("", after=8)
para("These are judgements about the shape of the problem, not measured quantities, and should be "
     "revisited once the Layer 2 linear model has shown what is actually identifiable. The practical "
     "consequence is a staged plan: build and validate the coarse-state average proteome on the current "
     "specimens, and hold the patient-specific and genotype-resolved objectives until the additional "
     "samples arrive. Pseudobulk simulation does not manufacture additional independent patients, and "
     "no amount of it will change what the cohort size permits.",
     italic=True)

runs([("Premise to confirm before this plan is executed. ", True),
      ("This design assumes the in-house specimens carry all three modalities on the same material: "
       "CITE-seq RNA, CITE-seq surface protein, and bulk mass-spectrometry proteomics. As of 5 August "
       "2026 the CITE-seq side is clearly present in the project, but no in-house bulk proteomics was "
       "found in the amgen project directory — the only mass-spectrometry data on disk is the public "
       "Leucegene surfaceome. Confirm where that proteomics lives and, critically, how many of the ~10 "
       "current specimens carry all three modalities rather than two. The tri-modal count, not the "
       "specimen count, sets the number of resolvable states.", False)])

# ===========================================================================
heading("2b. Reframing: what actually drives proteomic heterogeneity in AML", 2)
runs([("Cell composition is not the whole story, and a fixed-state model assumes it is. ", True),
      ("The simple mixture view treats each cell state as having one proteome shared across patients, "
       "with patients differing only in their state proportions. That is unlikely to hold in AML. A "
       "TP53-mutant GMP-like cell should not be expected to have the same proteome as an NPM1-mutant or "
       "KMT2A-rearranged GMP-like cell. Driver genotype plausibly rewires the proteome within a "
       "differentiation state, not merely the mix of states.", False)])
para("It is therefore more useful to frame the project around a question than around a prediction task:")
para("What drives proteomic heterogeneity in AML — cellular composition, differentiation state, driver "
     "genotype, or regulation within genetically matched states?", bold=True)
table(["Source of variation", "Biological meaning"], [
    ["Cell composition", "Differing proportions of primitive, GMP-like, monocytic and normal cells"],
    ["Malignant differentiation hierarchy", "The state distribution of the leukaemic clone itself"],
    ["Driver genotype", "TP53, NPM1, KMT2A, signalling and spliceosome mutations"],
    ["Genotype × state", "The same apparent state behaving differently under different drivers"],
    ["Patient-specific regulation",
     "Residual RNA–protein discordance, signalling, microenvironment and technical variation"],
], [5.6, 11.6])
para("", after=8)
runs([("A statistical caution that follows immediately. ", True),
      ("These sources are not orthogonal. Particular drivers produce characteristic differentiation "
       "hierarchies, so genotype and composition are correlated by construction — TP53 status and "
       "primitive-versus-monocytic skew travel together. A variance partition will therefore not cleanly "
       "separate them, and any figure attributing a percentage to each source must be presented with "
       "that confounding stated rather than as a clean decomposition. This is a property of the biology, "
       "not a shortcoming of whichever method is chosen.", False)])
runs([("Where the genotype term has to come from. ", True),
      ("At n≈10 most genotype classes will contain one or two patients, so driver effects are not "
       "estimable from the in-house set, and will remain marginal even at n≈40 for anything finer than "
       "a few broad axes. This is the strongest argument yet for the public cohorts: CPTAC AML, Beat "
       "AML and Jayavelu all pair deep proteomes with genotype at scale, and are where recurrent "
       "genotype–protein associations can actually be established. The division of labour is then "
       "clean — the large cohorts establish which associations recur, and the tri-modal in-house "
       "specimens establish where in the cellular hierarchy they sit.", False)])

# ===========================================================================
heading("3. Data strategy", 1)
para("Candidate datasets are catalogued in the companion workbook, tiered by what each can teach the "
     "model. Forty datasets are catalogued: six are already on disk, thirty-four are still to be "
     "retrieved.")

table(["Tier", "What it is", "What it teaches", "Limitation"], [
    ["A", "Bulk matched proteome + transcriptome (CPTAC AML, Beat AML, Jayavelu, Kramer/Ley)",
     "The RNA-to-protein mapping at depth, across thousands of proteins",
     "No cell-type resolution; the signal is a blast-dominated average"],
    ["B", "Sorted-population proteomes (Raffel LSC/HSC, Leucegene surfaceome)",
     "Protein abundance for a defined cell population — the most direct supervision",
     "Very small sample numbers"],
    ["C", "Single-cell CITE-seq / Abseq (Triana, GSE245108, GSE220474)",
     "Cell-type-specific RNA-to-protein pairs at single-cell resolution",
     "Restricted to the antibody panel; surface proteins only"],
    ["D", "Transcriptome-only references (van Galen, Beat AML 2.0, TCGA-LAML)",
     "Cell-type labels, and the RNA half of the Tier A pairs",
     "No protein measurement at all"],
], [1.3, 5.3, 5.4, 5.2])

para("", after=8)
runs([("Two points deserve emphasis.", True)])
para("First, the CPTAC AML study in the Proteomic Data Commons (PDC000554–562) is the single most "
     "valuable open resource identified: 164 patients with TMT18 proteome, phosphoproteome, acetylome "
     "and glycoproteome, drawn from the Beat AML cohort so that matched bulk RNA-seq is available "
     "through Beat AML 2.0. Together with the Beat AML baseline proteomics (PDC000477/478, 211 cases) "
     "this forms the backbone of Tier A.")
para("Second, and more immediately useful: the Leucegene surfaceome and transcriptome files already on "
     "disk overlap in 87 samples. That is a complete, matched, surfaceome-specific training pair that "
     "requires no downloading and no access application, and it should be used to build the first "
     "working pipeline while the larger cohorts are being retrieved.")

doc.add_page_break()

# ===========================================================================
heading("4. Analytical plan", 1)

heading("Phase 0 — Acquisition, harmonisation and QC", 2)
for b in [
    "Retrieve the priority-1 datasets and record checksums, retrieval date and source URL for each.",
    "Harmonise protein identifiers to UniProt accessions and gene identifiers to Ensembl, keeping an "
    "explicit mapping table rather than silently coercing symbols.",
    "Standardise quantification: TMT reporter intensities, LFQ intensities and CITE-seq ADT counts are "
    "on different scales and need study-specific normalisation before pooling. Plan for log-transform "
    "plus per-study median centring, with batch modelled explicitly rather than removed.",
    "Quantify and record missingness. Mass-spectrometry proteomes are missing-not-at-random — "
    "low-abundance proteins are missing because they are low — so imputation choice will materially "
    "affect the model. Do not impute silently.",
    "Define the evaluation split at this stage, by patient and by study, before any modelling. "
    "Splitting by sample rather than patient, or pooling studies before splitting, would leak "
    "information and inflate every downstream metric.",
]:
    bullet(b)

heading("Phase 1 — Baseline: bulk RNA to bulk protein", 2)
para("Establish how much of the problem is solved by simple methods, so that later complexity has to "
     "justify itself.")
for b in [
    "Per-protein linear regression of protein abundance on its own transcript — the canonical baseline.",
    "Regularised multivariate models (elastic net, gradient boosting) allowing a protein's abundance to "
    "depend on other transcripts, capturing complex-member co-regulation.",
    "A feed-forward network over the full transcriptome, predicting all proteins jointly.",
    "Report per-protein correlation distributions, not a single global correlation. A global figure is "
    "dominated by proteins whose abundance tracks transcript trivially and hides the ones that matter.",
    "Before any deconvolution, variance-partition the bulk proteome against composition, "
    "genotype/subtype, state-level pseudobulk RNA and technical covariates. This is cheap, needs no "
    "model of cell-state proteomes, and tells us how much signal each source could possibly carry — "
    "subject to the confounding noted in section 2b.",
]:
    bullet(b)

heading("Phase 2 — Cell-type resolution from CITE-seq", 2)
para("Train directly on single-cell RNA and matched surface-protein measurements, so that cell type "
     "enters the model as context rather than as a post-hoc label.")
for b in [
    "Annotate all single-cell data onto a common reference. The BoneMarrowMap / Zeng projection already "
    "used in this project is the natural choice, giving consistent cell-state labels across studies.",
    "Model form: predict ADT abundance for panel proteins from the cell's expression profile, with cell "
    "type or projected reference coordinates as an explicit input, so the model can learn that the same "
    "transcript level implies different protein levels in different states.",
    "Benchmark honestly against existing methods for this task (for example totalVI and related "
    "multimodal models, and simple per-cell-type linear baselines) rather than only against a global "
    "baseline.",
    "Hold out whole antibody panels and whole donors, to test whether the model generalises to unseen "
    "proteins and unseen patients, which is the use case that matters.",
]:
    bullet(b)

heading("Phase 3 — Cell-state proteomes from bulk: a constrained, layered model", 2)
para("This is the methodological core of the project and the part most likely to fail; it should be "
     "attempted only once Phases 1 and 2 have honest baselines. The design below replaces the earlier, "
     "looser proposal of an unconstrained network, for two reasons set out first.")

runs([("Correction — the mixing weights are protein mass, not cell counts. ", True),
      ("Draft v1 described the bulk proteome as the cell-type-proportion-weighted sum of per-cell-type "
       "proteomes. That is wrong as stated. A bulk mass-spectrometry measurement mixes populations "
       "according to each one's contribution to total protein mass, not its share of cells. A large "
       "monocyte contributes far more protein than a small lymphocyte, so cell-count fractions from "
       "scRNA-seq cannot be inserted unmodified as proteomic mixing coefficients. The weights must be "
       "protein-mass weights, derived from cell fraction combined with an estimate of per-cell protein "
       "content. This correction matters: using count fractions would bias every predicted profile "
       "systematically, in a direction that tracks cell size.", False)])

runs([("Identifiability comes before architecture. ", True),
      ("The number of cell states that can be resolved is bounded by the number of independent bulk "
       "samples. With a tri-modal anchor set in the low tens, the proportion matrix has rank at most "
       "the sample count and in practice much less, because closely related states have correlated "
       "abundances. Attempting all ~20 BoneMarrowMap populations at once would be mathematically "
       "hopeless regardless of model class. The first model should therefore use four to six coarse "
       "states — primitive/HSC-LSC-like malignant, GMP-like malignant, promonocyte/monocyte-like "
       "malignant, mature non-malignant myeloid and dendritic, lymphoid, erythroid/megakaryocytic — "
       "obtained by coarsening the BoneMarrowMap projection rather than replacing it. Malignant versus "
       "normal assignment and clone identity (Numbat) should be carried as annotations from the start, "
       "but not expanded into independent clone-by-state deconvolution components until the coarse "
       "model is shown to be identifiable.", False)])

para("With those two points settled, the model is built in layers, each of which can be checked before "
     "the next is added:")
for b in [
    "Layer 1 — state proportions. Derive per-patient cell-state fractions from scRNA-seq with malignant "
    "status and clone identity attached, then convert to protein-mass weights using estimated per-cell "
    "protein content. The conversion step should be stated explicitly and its sensitivity tested, since "
    "it is an assumption rather than a measurement.",
    "Layer 2 — shared state baselines. Fit bulk protein abundance as the mass-weighted sum of average "
    "per-state protein abundances, with non-negativity, ridge shrinkage and surface-marker priors. This "
    "is a transparent linear model, and its purpose is diagnostic: it establishes whether the problem "
    "is identifiable at all before any deep learning is introduced.",
    "Layer 3 — patient-specific deviations, including genotype. Rather than estimating every "
    "patient-by-state-by-protein value freely, decompose it into four interpretable parts: the shared "
    "state baseline; a genotype effect within that state, indexed by the patient's driver class; a "
    "learned RNA-to-protein coefficient applied to that patient's state-level pseudobulk RNA for the "
    "protein's gene; and a strongly regularised residual absorbing what remains. Shrinkage on the "
    "genotype term is essential, since a full protein × state × genotype parameter set would explode "
    "far beyond what any realistic cohort supports — use a small number of biologically defensible axes "
    "(primitive versus monocytic hierarchy; TP53 / complex karyotype; NPM1-associated; KMT2A-associated; "
    "signalling-activated) rather than fitting mutations individually. Note that a fixed-state method "
    "such as DESP is precisely this model with the genotype, RNA and residual terms set to zero, which "
    "is what makes it the right null model rather than a rival.",
    "Layer 4 — protein-level supervision from CITE-seq. For proteins measured by both CITE-seq and mass "
    "spectrometry, state-resolved protein abundance is directly observed. Use it to supervise the latent "
    "state-protein layer, estimate modality-specific scaling between ADT and MS, and calibrate the "
    "surface predictions. This is the project's strongest distinctive asset: existing proteomic "
    "deconvolution work generally relies on RNA signatures as proxies for protein, whereas we can anchor "
    "on measured state-resolved protein.",
]:
    bullet(b)

runs([("Division of labour between the in-house and public cohorts. ", True),
      ("The layered model makes this explicit, and it is the reason the public cohorts remain worth "
       "acquiring even though the tri-modal anchor set is small. The shared state baselines and the "
       "RNA-to-protein coefficients are population-level quantities: they are estimated far better from "
       "hundreds of bulk proteomes (CPTAC AML, Beat AML, Jayavelu, Leucegene) than from a handful of "
       "in-house specimens. The in-house tri-modal samples are what make the decomposition identifiable "
       "and calibrated, because only they carry state-resolved protein truth. Neither substitutes for "
       "the other — the public data supplies statistical power, the in-house data supplies the anchor.", False)])

heading("Phase 3a — Prior art and methods choice", 2)
runs([("Proteomic deconvolution is not new, and BLUE is not the closest prior work. ", True),
      ("Four published methods sit nearer to this problem and should be treated as the baselines to "
       "beat, not as background reading. Any claim of novelty has to be made against these, and a "
       "reviewer will ask.", False)])

table(["Method", "What it does", "Relevance here"], [
    ["DESP\n(Cell Rep Methods 2024)",
     "Demixes cell-state proteomic profiles from bulk molecular measurements, given independently "
     "estimated state proportions",
     "The closest conceptual starting point — it is the same problem statement as our Layers 1–2"],
    ["MICSQTL\n(Commun Biol 2024)",
     "Joint deconvolution across matched bulk transcriptome and proteome, without a full single-cell "
     "proteomic reference",
     "Closest to our matched RNA/protein design; reported reasonable reconstruction of CITE-seq-derived "
     "surface profiles, though its emphasis is abundance rather than profile purification"],
    ["DISSECT\n(Genome Biol 2024)",
     "Deep semi-supervised model estimating both fractions and sample-specific cell-type expression, "
     "with regularisation against synthetic-to-real domain shift",
     "The closest neural analogue; its proteomics extension is promising but far less validated than "
     "its RNA applications"],
    ["scpDeconv\n(Nat Mach Intell 2023)",
     "Domain-adversarial autoencoder trained on single-cell and bulk proteomics",
     "Less directly usable — it presumes single-cell proteomic reference data, which we do not have"],
    ["MOADE\n(Genome Biol 2025)",
     "Multimodal autoencoder dissociating bulk multi-omics into personalised, sample-specific profiles",
     "Allows patient-specific profiles instead of one shared profile per state — but risks burying "
     "genotype effects in an uninterpretable latent space. Carries a published author correction; read "
     "it before relying on the method"],
    ["ProteoMixture\n(iScience 2024)",
     "Estimates cell-type composition from bulk tissue proteomics",
     "Useful as a composition benchmark; does not produce state-specific profiles"],
], [3.2, 6.4, 7.4])

para("", after=8)
runs([("Where our novelty actually lies. ", True),
      ("Not in deconvolving proteomes, which is done. It lies in tri-modal anchoring — using measured "
       "state-resolved protein rather than RNA proxies — applied to AML differentiation states, with "
       "malignant-clone information and, if it can be arranged, experimental validation. The plan "
       "should be framed that way rather than as ‘BLUE for proteins’.", False)])

para("The general deconvolution literature also offers linear support vector regression (CIBERSORTx), "
     "weighted non-negative least squares (DWLS, MuSiC, Bisque), matrix decomposition and Bayesian "
     "inference (SCDC, BayesPrism), and neural approaches (Scaden, TAPE, BLUE). Two separate choices "
     "are needed, and they resolve differently.")

runs([("Cell-type proportions — use BayesPrism. ", True),
      ("The weakest link in this phase is that error in the estimated proportions propagates directly "
       "into the cell-type-resolved predictions. A point estimate gives no way to know how much to "
       "distrust the result; a posterior does, and the same uncertainty is what phase 5 needs for "
       "target nomination, so it must be carried end to end rather than bolted on later. BayesPrism "
       "was also designed for tumour samples, where malignant cells deviate from any reference — the "
       "AML blast problem exactly. It is slow, but this is a one-off run over a few hundred bulk "
       "samples. Note that for proportions alone the field has largely converged: BLUE's proportions "
       "correlate highly with CIBERSORTx's. There is a reasonable competing argument for CIBERSORTx "
       "on consistency grounds, since Zeng et al. used it for AML hierarchy composition and this "
       "project already builds on that lineage through BoneMarrowMap.", False)])

runs([("Run DESP as the null model, and treat its failures as the result. ", True),
      ("DESP encodes the hypothesis that each cell state has one common proteome and patients differ "
       "mainly in state proportions. That hypothesis is worth testing directly rather than assuming "
       "away. If it reconstructs the bulk proteomes well, composition explains much of the variation "
       "and the project simplifies. If it fails, the pattern of failure is itself informative — and "
       "more interesting than a successful fit.", False)])
para("The diagnostic protocol is therefore:")
for b in [
    "Fit DESP using the broad states from Layer 1.",
    "Reconstruct each patient's bulk proteome and compute patient × protein residuals.",
    "Test whether reconstruction error associates with driver mutation, genetic subtype, malignant-state "
    "distribution, AML-versus-normal status, or RNA–protein discordance.",
    "Separate proteins that are composition-explainable from those that remain genotype-associated after "
    "composition is accounted for.",
    "Check whether the residuals form coherent pathways rather than random noise — coherent residuals "
    "are evidence of real unmodelled biology, scattered ones suggest technical variation.",
]:
    bullet(b)
runs([("What a systematic DESP failure would license. ", True),
      ("If reconstruction error tracks TP53, NPM1 or KMT2A status, that is direct evidence that fixed "
       "cell-state signatures are insufficient because genotype rewires the proteome within "
       "differentiation states — which is the justification for the richer Layer 3 model, established "
       "empirically rather than asserted. MOADE can then be tested on whether personalised profiles "
       "reduce those errors, but any improvement must survive patient-held-out evaluation and agree "
       "with the CITE-seq anchors before it is believed.", False)])

runs([("Model class — earn the network, do not assume it. ", True),
      ("The sequence should be: constrained linear baseline (Layer 2) first, then DESP and MICSQTL as "
       "published comparators, and only then a BLUE- or DISSECT-like neural model — introduced solely "
       "if it produces a clear improvement under patient-held-out evaluation. With a tri-modal anchor "
       "set in the low tens of specimens, biological constraints and validation design will matter far "
       "more than network capacity, and an unconstrained network is more likely to memorise the "
       "training patients than to learn transferable biology. BLUE (Zhu et al., PLoS Comput Biol 2026) "
       "remains a useful architectural template if that point is reached — a two-branch design with an "
       "MLP for proportions and a U-Net for per-state reconstruction, jointly trained under a mixture "
       "constraint — and its AML case study conveniently uses van Galen (GSE116256), TCGA-AML and "
       "TARGET-AML, all already in our inventory.", False)])

runs([("The critical caveat. ", True),
      ("BLUE's supervision comes from pseudobulk simulated out of annotated scRNA-seq, where "
       "ground-truth per-cell-type profiles are known by construction. That trick does not transfer to "
       "us: simulating pseudobulk proteomes would require single-cell deep proteomes, which is the very "
       "thing that does not exist and the reason this project is difficult. The training scheme must "
       "therefore split — train the proportion branch on simulated pseudobulk RNA as BLUE does, which "
       "transfers cleanly, and train the protein branch against real bulk proteomes under the mixture "
       "constraint, anchored by CITE-seq panel proteins wherever per-cell-type truth exists. Those "
       "anchors are essential: a mixture constraint alone is badly under-determined, because many "
       "different per-cell-type solutions reproduce the same bulk measurement.", False)])

runs([("Supporting evidence for the project's premise. ", True),
      ("In BLUE's AML analysis, patient subtypes defined by predicted cell-type proportions showed "
       "survival differences in TCGA-AML that failed to replicate in TARGET-AML, whereas subtypes "
       "defined by cell-type-specific profiles did replicate (p = 0.00051). Cell-type-resolved profiles "
       "carry information that proportions do not — which is the assumption this whole project rests "
       "on. Two cautions on that paper: the authors concede their cross-method benchmarking is not "
       "strictly fair, since each method uses different transformations, and the subtype derivation "
       "involved heavy selection (37 candidate definitions merged down to six, then three), so the "
       "replication is more convincing than the derivation.", False)])

heading("Phase 4 — Validation", 2)
runs([("Validation must be at the patient level, and this is not a formality. ", True),
      ("BLUE's own AML analysis pooled cells across patients before splitting into training and test "
       "sets. That measures recovery of held-out cells from a combined population — not generalisation "
       "to an unseen patient, which is the only thing that matters for our use case. Repeating that "
       "design would produce impressive and meaningless numbers.", False)])
para("The primary protocol is leave-one-patient-out over the tri-modal anchor set: hold out one "
     "specimen entirely, build training mixtures only from the remaining patients, predict the held-out "
     "bulk proteome, and compare the predicted state-specific surface proteins against that patient's "
     "own measured CITE-seq ADT values. Repeat for every specimen.")
for b in [
    "Reconstruction error on the held-out bulk proteome.",
    "Recovery of known state markers measured by CITE-seq in the held-out patient.",
    "Negative controls: shuffled mixing fractions and shuffled patient labels. These should destroy "
    "performance; if they do not, the model is exploiting something other than the intended signal.",
    "Benchmarks: a plain non-negative least squares baseline, plus DESP, MICSQTL and DISSECT.",
    "Stability under removing one cell state, and under perturbing the cell-size / protein-content "
    "assumption used to build the mass weights.",
    "Uncertainty intervals from patient-level bootstrap.",
    "An entirely held-out public cohort not used at any stage — the paediatric CPTAC/Kids First study is "
    "a good candidate because it is also a distribution shift.",
]:
    bullet(b)
runs([("The decisive experiment. ", True),
      ("Low-input mass spectrometry on FACS-purified populations — even three to five states across two "
       "or three AML specimens — would provide direct gold-standard measurement of state-specific "
       "proteomes. That small dataset would be disproportionately valuable: it is the difference "
       "between a convincing computational proteomics paper and an attractive but unverified imputation "
       "exercise. It is worth planning for early, because it has a long lead time and would need to be "
       "costed and scheduled rather than added at the end.", False)])
runs([("In-house validation: ", True),
      ("this project already generates CITE-seq/ADT and biotin surface-labelling data on its own AML "
       "donors. Those samples are the most relevant validation set available, because they match the "
       "intended deployment setting exactly. Predictions should be tested against them before any "
       "target nomination is made.", False)])

heading("Phase 5 — Application, with outputs tiered by confidence", 2)
para("Predictions should not be released as a single undifferentiated list. Three tiers, reported "
     "separately and labelled honestly:")
table(["Tier", "What it contains", "Evidential status"], [
    ["1 — directly supported",
     "State-specific abundance of proteins measured by both CITE-seq and MS (CD33, IL3RA, CD34, CD38, "
     "ITGA4, CD47, CD96, ADGRG1, CD7, F2R and other overlapping antigens)",
     "Can be evaluated directly against observed ADT profiles"],
    ["2 — indirectly inferred",
     "MS proteins whose RNA is state-specific, whose bulk abundance covaries with that state, whose "
     "inferred values reconstruct held-out MS samples, and whose localisation is compatible with the "
     "assigned state",
     "Strong indirect support; all four criteria should be met, not one"],
    ["3 — exploratory",
     "Proteins with poor RNA–protein concordance, extensive missingness, or subject to secretion, "
     "uptake, extracellular deposition, cleavage or heavy post-translational control",
     "Report as state-associated inferred proteins, never as state-derived"],
], [3.4, 7.3, 6.3])
para("", after=8)
for b in [
    "Rank candidate targets by predicted differential surface abundance between malignant states and "
    "their normal counterparts, with uncertainty attached — a confident small difference may be more "
    "actionable than an uncertain large one.",
    "Cross-check nominations against existing surfaceome evidence (Leucegene atlas, Knorr antigen "
    "evaluation) and against normal-tissue expression, before any experimental follow-up.",
    "Distinguish malignant monocytic protein programmes from those of normal monocytes — a distinction "
    "bulk proteomics cannot make and one with direct therapeutic-window implications.",
    "Map published bulk protein signatures (Leucegene, Jayavelu) back onto the inferred states, and link "
    "inferred surface proteins to Numbat-defined malignant clones.",
]:
    bullet(b)
runs([("The most interesting result this design can produce. ", True),
      ("Whether published proteomic AML subtypes primarily reflect differentiation-state composition or "
       "genuine within-state regulation. If some apparent subtypes dissolve once composition is "
       "accounted for, while other protein programmes persist within matched malignant states, that "
       "would be a more substantial contribution than another target list — and it is directly testable "
       "with the Tier A cohorts we are already acquiring.", False)])

doc.add_page_break()

# ===========================================================================
heading("5. Evaluation", 1)
table(["Question", "Metric", "Why this one"], [
    ["Does the model beat transcript alone?",
     "Per-protein Spearman correlation, reported as a distribution; paired comparison against the "
     "transcript-only baseline on the same proteins",
     "A single pooled correlation is inflated by easy proteins"],
    ["Is it right about the proteins we care about?",
     "Metrics restricted to the surfaceome and to known immunotherapy targets",
     "Whole-proteome performance can be good while surface prediction is poor"],
    ["Does it generalise to new patients?",
     "Performance on held-out patients and a held-out cohort",
     "Patient-level splits are the only honest test"],
    ["Does it generalise to unseen proteins?",
     "Held-out antibody panel members",
     "The deployment case is predicting proteins nobody measured"],
    ["Is it well calibrated?",
     "Predicted uncertainty against realised error",
     "Target nomination needs confidence, not just a point estimate"],
], [4.2, 7.2, 5.8])

# ===========================================================================
heading("6. Risks and honest limitations", 1)
for lead, body in [
    ("Ceiling on predictability. ",
     "A substantial fraction of protein-level variation is simply not encoded in the transcriptome. The "
     "realistic goal is to beat transcript alone and to be well calibrated about where the model is "
     "unreliable — not to predict proteomes accurately in general. The project should define, early, "
     "what improvement over the transcript-only baseline would count as success."),
    ("Panel bias. ",
     "CITE-seq panels target well-characterised, usually abundant, usually already-interesting surface "
     "proteins. A model trained on them may generalise poorly to the novel targets that are the actual "
     "point of the exercise."),
    ("Batch and platform confounding. ",
     "TMT, LFQ and ADT quantification differ systematically, and cohorts differ in preparation. "
     "Aggressive batch correction risks removing biological signal that correlates with cohort; "
     "modelling batch explicitly is safer."),
    ("Deconvolution error propagation. ",
     "The Phase 3 constraint depends on cell-type proportions estimated from bulk RNA. Errors in those "
     "proportions propagate directly into the cell-type-resolved predictions. This is the main reason "
     "for choosing a Bayesian deconvolution method in Phase 3a: the posterior lets the propagated "
     "uncertainty be quantified rather than ignored. It mitigates the risk; it does not remove it."),
    ("Under-determination of the mixture constraint. ",
     "Many different sets of per-cell-type proteomes reproduce the same bulk measurement. The CITE-seq "
     "anchors are what make the decomposition identifiable, so the constraint should never be relied on "
     "alone for a cell type with no protein-level supervision anywhere in the training data."),
    ("Protein-mass weighting is an assumption, not a measurement. ",
     "Converting cell fractions into protein-mass mixing weights requires an estimate of per-cell "
     "protein content for each state. That estimate is uncertain, and errors in it bias predicted "
     "profiles systematically in a direction correlated with cell size. Sensitivity to this conversion "
     "must be tested explicitly, not assumed away."),
    ("Small anchor set. ",
     "The number of specimens carrying all three modalities bounds the number of resolvable states, and "
     "no modelling choice can lift that bound. Expanding the state list is the most tempting and most "
     "dangerous way to make results look richer than the data supports."),
    ("Blast heterogeneity. ",
     "“AML blast” is not one cell type. Differentiation state varies within and between "
     "patients, which is precisely why the reference projection in Phase 2 matters."),
]:
    runs([(lead, True), (body, False)])

# ===========================================================================
heading("7. Decisions still open", 1)
para("These change the shape of the work. One has now been settled and is recorded here rather than removed, so the decision history stays visible.")
for b in [
    "Whole proteome or surfaceome only? If the destination is immunotherapy target selection, "
    "restricting to the surfaceome is more relevant, far smaller, and makes Tier B and C data "
    "proportionally more valuable.",
    "RESOLVED (5 August 2026): the public bulk cohorts are in scope and will be used. Tier A is "
    "therefore central, not supplementary, and supplies the shared state baselines and RNA-to-protein "
    "coefficients that a small in-house anchor set cannot estimate on its own.",
    "Do we apply for the controlled-access datasets? The Wegmann and Lilljebjörn cohorts need data "
    "access agreements; if wanted, applications should start now because approval is slow.",
    "What is the success threshold relative to the transcript-only baseline?",
]:
    bullet(b)

# ===========================================================================
heading("8. Immediate next steps", 1)
for b in [
    "Confirm the tri-modal anchor set: how many specimens have CITE-seq RNA, CITE-seq protein AND bulk "
    "proteomics on the same material, and where that proteomics is stored. Everything downstream is "
    "sized by this number, so it is the first question to answer.",
    "Begin retrieving the priority-1 public datasets (CPTAC AML PDC000554/556, Beat AML PDC000477/478, "
    "and the matching Beat AML 2.0 RNA-seq). These are confirmed in scope, they are large downloads, and "
    "they are needed for the shared state baselines — start them early and in parallel with everything "
    "below rather than after it.",
    "Fit the Layer 2 constrained linear model on the current specimens with three to four coarse states "
    "— not more, at n≈10. Its purpose is to establish identifiability before any further modelling.",
    "Run DESP as the null model and analyse its residuals against driver genotype, per the Phase 3a "
    "diagnostic protocol. This is the experiment that decides whether the richer model is warranted.",
    "Run DESP and MICSQTL on the same data as published comparators, so that novelty is claimed against "
    "the real prior art rather than against BLUE.",
    "Build the first end-to-end harmonisation pipeline on the 87 matched Leucegene samples already on "
    "disk — no downloads needed, and it will surface most of the identifier and scaling problems early.",
    "Set up leave-one-patient-out evaluation, with shuffled-fraction and shuffled-patient negative "
    "controls, before any model is fitted.",
    "Scope and cost low-input MS on FACS-purified populations for two to three specimens. Long lead "
    "time, and it is the difference between a validated result and an imputation exercise.",
    "Confirm the five UNVERIFIED accessions by hand (Raffel, de Boer, the iScience atlas, Lasry, "
    "Karakaslar) — all are paywalled and could not be retrieved automatically.",
    "Settle the whole-proteome-versus-surfaceome question, which determines how much of each public "
    "cohort needs processing rather than whether it is downloaded.",
]:
    bullet(b)

heading("9. Key methods references", 1)
for ref in [
    "Zhu S, Wang Z, Bunting KD, Qiu P. Deconvolving cell-type-specific gene expression profiles from "
    "bulk RNA-seq samples. PLoS Comput Biol 2026;22(3):e1014101. doi:10.1371/journal.pcbi.1014101. "
    "Code: github.com/SichenZhu/BLUE — architecture template for Phase 3.",
    "Chu T, Wang Z, Pe'er D, Danko CG. Cell type and gene expression deconvolution with BayesPrism. "
    "Nat Cancer 2022;3(4):505–17 — proposed method for cell-type proportions in Phase 3a.",
    "Newman AM et al. Determining cell type abundance and expression from bulk tissues with digital "
    "cytometry (CIBERSORTx). Nat Biotechnol 2019;37(7):773–82 — alternative, consistent with Zeng et al.",
    "van Galen P et al. Single-cell RNA-seq reveals AML hierarchies relevant to disease progression and "
    "immunity. Cell 2019;176(6):1265–81. GEO GSE116256 — scRNA reference for pseudobulk simulation.",
    "Hutton A et al. DESP demixes cell-state profiles from dynamic bulk molecular measurements. "
    "Cell Rep Methods 2024. PMID 38490205 — closest prior art; baseline for Phase 3.",
    "MICSQTL: multimodal joint deconvolution and integrative signature selection in proteomics. "
    "Commun Biol 2024. PMID 38658803 — matched RNA/protein deconvolution; baseline for Phase 3.",
    "DISSECT: deep semi-supervised consistency regularization for accurate cell type fraction and gene "
    "expression estimation. Genome Biol 2024. PMID 38689377 — neural comparator.",
    "scpDeconv: deep domain adversarial neural network for deconvolution of cell type mixtures in "
    "tissue proteome profiling. Nat Mach Intell 2023;5:1236–49 — assumes single-cell proteomic "
    "reference data we do not have.",
    "MOADE: a multimodal autoencoder for dissociating bulk multi-omics data. Genome Biol 2025. "
    "PMID 41029754 (author correction PMID 41068858) — personalised-profile baseline for Phase 3a.",
    "ProteoMixture: a cell type deconvolution tool for bulk tissue proteomic data. iScience 2024. "
    "PMID 38439970 — composition benchmark.",
    "Zeng AGX et al. A cellular hierarchy framework for understanding heterogeneity and predicting drug "
    "response in acute myeloid leukemia. Nat Med 2022;28(6):1212–23 — basis of the BoneMarrowMap "
    "projection used for cell-state labels in Phase 2.",
]:
    bullet(ref, size=9.5)

para("", after=8)
rule(para("", after=6))
para("Accessions in this plan and the companion workbook were retrieved from the PRIDE, Proteomic Data "
     "Commons, GEO and EuropePMC APIs on 29 July 2026. Rows marked UNVERIFIED could not be confirmed "
     "automatically and should be checked before use.",
     size=8.5, italic=True, color=GREY)

out = ("/private/tmp/claude-428164798/-Users-bartoniceknenad/5d4fc8f2-9770-44fe-ac46-2bbe3734dbab/"
       "scratchpad/AML_proteome_prediction_analytical_plan.docx")
doc.save(out)
print("saved", out)
