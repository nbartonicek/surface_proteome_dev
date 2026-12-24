#!/usr/bin/env python3
"""Apply the v4 edits: real cohort numbers, genotype dimension, DESP-as-null diagnostics."""

f = "build_docx.py"
s = open(f).read()
applied = []


def sub(old, new, tag):
    global s
    assert old in s, f"NOT FOUND: {tag}"
    s = s.replace(old, new, 1)
    applied.append(tag)


# ===========================================================================
# 1. Section 2a — real cohort numbers and staging
# ===========================================================================
sub('''table(["Objective", "Realistic prospect", "What limits it"], [
    ["Average protein profiles of ~4–6 broad AML / normal cell states",
     "Good", "Identifiability is the binding constraint, and 4–6 states is within reach"],
    ["Patient-specific profiles of the CITE-seq panel proteins",
     "Moderate", "Directly supervised, but per-patient deviation is harder than a shared average"],
    ["Patient-specific profiles of thousands of MS proteins",
     "Poor without stronger constraints or experimental validation",
     "Far more unknowns than independent samples; this is where the design must not overreach"],
], [6.0, 4.4, 6.6])''',
'''para("Cohort size as of 5 August 2026: approximately 10 specimens in hand, with about 30 more "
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
], [4.8, 6.1, 6.1])''', "2a cohort table")

sub('''para("These are judgements about the shape of the problem, not measured quantities, and should be "
     "revisited once the Layer 2 linear model has shown what is actually identifiable. The practical "
     "consequence is that the first deliverable should be the four-to-six-state average proteome, with "
     "patient-specific prediction treated as the stretch objective rather than the headline.",
     italic=True)''',
'''para("These are judgements about the shape of the problem, not measured quantities, and should be "
     "revisited once the Layer 2 linear model has shown what is actually identifiable. The practical "
     "consequence is a staged plan: build and validate the coarse-state average proteome on the current "
     "specimens, and hold the patient-specific and genotype-resolved objectives until the additional "
     "samples arrive. Pseudobulk simulation does not manufacture additional independent patients, and "
     "no amount of it will change what the cohort size permits.",
     italic=True)''', "2a staging note")

sub('''      ("This design assumes an in-house set of AML specimens carrying all three modalities on the same "
       "material: CITE-seq RNA, CITE-seq surface protein, and bulk mass-spectrometry proteomics. That "
       "tri-modal anchor is what makes the whole approach work, and its size sets the number of "
       "resolvable states. As of 5 August 2026 the CITE-seq side is clearly present in the project, but "
       "no in-house bulk proteomics was found in the amgen project directory — the only mass-"
       "spectrometry data on disk is the public Leucegene surfaceome. Before committing to this plan, "
       "confirm how many specimens genuinely have all three modalities and where that proteomics lives. "
       "If the answer is materially fewer than assumed, the number of resolvable states falls with it.", False)])''',
'''      ("This design assumes the in-house specimens carry all three modalities on the same material: "
       "CITE-seq RNA, CITE-seq surface protein, and bulk mass-spectrometry proteomics. As of 5 August "
       "2026 the CITE-seq side is clearly present in the project, but no in-house bulk proteomics was "
       "found in the amgen project directory — the only mass-spectrometry data on disk is the public "
       "Leucegene surfaceome. Confirm where that proteomics lives and, critically, how many of the ~10 "
       "current specimens carry all three modalities rather than two. The tri-modal count, not the "
       "specimen count, sets the number of resolvable states.", False)])''', "2a premise")

# ===========================================================================
# 2. New section 2b — the genotype dimension
# ===========================================================================
sub('heartbeat-placeholder' if False else 'heading("3. Data strategy", 1)',
'''heading("2b. Reframing: what actually drives proteomic heterogeneity in AML", 2)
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
heading("3. Data strategy", 1)''', "2b genotype section")

# ===========================================================================
# 3. Layer 3 — genotype term
# ===========================================================================
sub('''    "Layer 3 — patient-specific deviations. Rather than estimating every patient-by-state-by-protein "
    "value freely, decompose it into three interpretable parts: the shared state baseline; a learned "
    "RNA-to-protein coefficient applied to that patient's state-level pseudobulk RNA for the protein's "
    "gene; and a strongly regularised low-rank residual absorbing post-transcriptional regulation. This "
    "separates cell identity, patient-specific transcription, and post-transcriptional behaviour into "
    "terms that can be inspected and reported separately.",''',
'''    "Layer 3 — patient-specific deviations, including genotype. Rather than estimating every "
    "patient-by-state-by-protein value freely, decompose it into four interpretable parts: the shared "
    "state baseline; a genotype effect within that state, indexed by the patient's driver class; a "
    "learned RNA-to-protein coefficient applied to that patient's state-level pseudobulk RNA for the "
    "protein's gene; and a strongly regularised residual absorbing what remains. Shrinkage on the "
    "genotype term is essential, since a full protein × state × genotype parameter set would explode "
    "far beyond what any realistic cohort supports — use a small number of biologically defensible axes "
    "(primitive versus monocytic hierarchy; TP53 / complex karyotype; NPM1-associated; KMT2A-associated; "
    "signalling-activated) rather than fitting mutations individually. Note that a fixed-state method "
    "such as DESP is precisely this model with the genotype, RNA and residual terms set to zero, which "
    "is what makes it the right null model rather than a rival.",''', "layer 3 genotype")

# ===========================================================================
# 4. Prior art — MOADE
# ===========================================================================
sub('''    ["ProteoMixture\\n(iScience 2024)",''',
'''    ["MOADE\\n(Genome Biol 2025)",
     "Multimodal autoencoder dissociating bulk multi-omics into personalised, sample-specific profiles",
     "Allows patient-specific profiles instead of one shared profile per state — but risks burying "
     "genotype effects in an uninterpretable latent space. Carries a published author correction; read "
     "it before relying on the method"],
    ["ProteoMixture\\n(iScience 2024)",''', "MOADE row")

# ===========================================================================
# 5. Phase 3a — DESP as null model, and the diagnostic protocol
# ===========================================================================
sub('''runs([("Model class — earn the network, do not assume it. ", True),''',
'''runs([("Run DESP as the null model, and treat its failures as the result. ", True),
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

runs([("Model class — earn the network, do not assume it. ", True),''', "DESP null diagnostics")

# ===========================================================================
# 6. Phase 1 — variance partition before deconvolution
# ===========================================================================
sub('''    "Report per-protein correlation distributions, not a single global correlation. A global figure is "
    "dominated by proteins whose abundance tracks transcript trivially and hides the ones that matter.",''',
'''    "Report per-protein correlation distributions, not a single global correlation. A global figure is "
    "dominated by proteins whose abundance tracks transcript trivially and hides the ones that matter.",
    "Before any deconvolution, variance-partition the bulk proteome against composition, "
    "genotype/subtype, state-level pseudobulk RNA and technical covariates. This is cheap, needs no "
    "model of cell-state proteomes, and tells us how much signal each source could possibly carry — "
    "subject to the confounding noted in section 2b.",''', "variance partition")

# ===========================================================================
# 7. Next steps and status
# ===========================================================================
sub('''    "Fit the Layer 2 constrained linear model on whatever anchor specimens exist, with four to six "
    "coarse states. Its purpose is to establish identifiability before any further modelling.",''',
'''    "Fit the Layer 2 constrained linear model on the current specimens with three to four coarse states "
    "— not more, at n≈10. Its purpose is to establish identifiability before any further modelling.",
    "Run DESP as the null model and analyse its residuals against driver genotype, per the Phase 3a "
    "diagnostic protocol. This is the experiment that decides whether the richer model is warranted.",''',
    "next steps")

sub('["Status", "Draft v3.1 — public bulk cohorts confirmed in scope; data acquisition starting"],',
    '["Status", "Draft v4 — genotype dimension added; cohort n≈10 now, ~40 expected"],', "status")

open(f, "w").write(s)
print("applied:", len(applied))
for a in applied:
    print("  -", a)
