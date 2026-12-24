#!/usr/bin/env python3
"""Two slides on the AML per-cell-type proteome prediction project."""

from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

# ---- palette: teal / seafoam on deep slate -------------------------------
TEAL = RGBColor(0x02, 0x80, 0x90)
SEAFOAM = RGBColor(0x00, 0xA8, 0x96)
MINT = RGBColor(0x02, 0xC3, 0x9A)
DARK = RGBColor(0x10, 0x25, 0x2B)
DARK2 = RGBColor(0x19, 0x35, 0x3D)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
INK = RGBColor(0x1A, 0x1A, 0x1A)
MUTED = RGBColor(0x6B, 0x7A, 0x7F)
LIGHT_BG = RGBColor(0xFF, 0xFF, 0xFF)
CARD = RGBColor(0xF1, 0xF6, 0xF7)
AMBER = RGBColor(0xE8, 0x8A, 0x1A)

HEAD_FONT = "Cambria"
BODY_FONT = "Calibri"

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)
BLANK = prs.slide_layouts[6]
SW, SH = 13.333, 7.5


def bg(slide, color):
    r = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0,
                               Inches(SW), Inches(SH))
    r.fill.solid()
    r.fill.fore_color.rgb = color
    r.line.fill.background()
    r.shadow.inherit = False
    return r


def box(slide, x, y, w, h, text, size=14, bold=False, color=INK, font=BODY_FONT,
        align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, space_after=4, line=1.2):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    lines = text if isinstance(text, list) else [text]
    for i, ln in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.space_after = Pt(space_after)
        p.line_spacing = line
        if isinstance(ln, list):          # list of (text, bold) runs
            for t, b in ln:
                r = p.add_run(); r.text = t
                r.font.size = Pt(size); r.font.bold = b
                r.font.color.rgb = color; r.font.name = font
        else:
            r = p.add_run(); r.text = ln
            r.font.size = Pt(size); r.font.bold = bold
            r.font.color.rgb = color; r.font.name = font
    return tb


def card(slide, x, y, w, h, fill, radius=0.06):
    s = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y),
                               Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    s.line.fill.background()
    s.shadow.inherit = False
    try:
        s.adjustments[0] = radius
    except Exception:
        pass
    return s


def circle(slide, x, y, d, fill, label, txt_color=WHITE, size=15):
    c = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x), Inches(y),
                               Inches(d), Inches(d))
    c.fill.solid()
    c.fill.fore_color.rgb = fill
    c.line.fill.background()
    c.shadow.inherit = False
    tf = c.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run(); r.text = label
    r.font.size = Pt(size); r.font.bold = True
    r.font.color.rgb = txt_color; r.font.name = BODY_FONT
    return c


# =========================================================================
# SLIDE 1 — dark: where we stand
# =========================================================================
s1 = prs.slides.add_slide(BLANK)
bg(s1, DARK)

box(s1, 0.75, 0.62, 9.5, 0.4, "AML SURFACE PROTEOME  ·  NEW WORKSTREAM",
    size=12, bold=True, color=MINT, font=BODY_FONT)
box(s1, 0.75, 1.05, 11.9, 1.05,
    "Predicting cell-type proteomes in AML from RNA",
    size=34, bold=True, color=WHITE, font=HEAD_FONT, line=1.0)

box(s1, 0.75, 2.18, 11.5, 0.92,
    [[("The problem: ", True),
      ("deep proteomes exist only in bulk, where cell type is averaged away. "
       "Single-cell data resolves cell type but measures only ~80–200 surface proteins. "
       "Neither alone gives us per-cell-type proteomes.", False)]],
    size=15, color=RGBColor(0xC9, 0xD8, 0xDC), font=BODY_FONT, line=1.25)

# --- three stat cards ---
stats = [
    ("40", "public datasets catalogued",
     "6 already on disk · 34 to retrieve, tiered by what each can teach the model"),
    ("87", "matched samples, ready now",
     "Leucegene samples on disk with BOTH surfaceome proteomics and transcriptome — no download needed"),
    ("375", "patients in the open backbone",
     "CPTAC AML (164) + Beat AML (211), fully public, with matched RNA-seq via Beat AML 2.0"),
]
cx, cw, gap = 0.75, 3.79, 0.24
for i, (num, lab, sub) in enumerate(stats):
    x = cx + i * (cw + gap)
    card(s1, x, 3.15, cw, 2.05, DARK2)
    box(s1, x + 0.3, 3.36, cw - 0.6, 0.72, num, size=44, bold=True,
        color=MINT if i == 1 else SEAFOAM, font=HEAD_FONT, line=1.0)
    box(s1, x + 0.3, 4.12, cw - 0.6, 0.34, lab, size=13, bold=True,
        color=WHITE, font=BODY_FONT, line=1.1)
    box(s1, x + 0.3, 4.48, cw - 0.6, 0.68, sub, size=11,
        color=RGBColor(0x9F, 0xB4, 0xBA), font=BODY_FONT, line=1.2)

box(s1, 0.75, 5.52, 11.3, 0.5,
    [[("Fastest route to a first result: ", True),
      ("build the pipeline on the 87 matched samples we already hold, while the "
       "large public cohorts are retrieved in parallel.", False)]],
    size=13.5, color=MINT, font=BODY_FONT, line=1.2)

box(s1, 0.75, 6.72, 11.3, 0.3,
    "Accessions verified against PRIDE, Proteomic Data Commons, GEO and EuropePMC · 29 July 2026",
    size=9.5, color=RGBColor(0x74, 0x8A, 0x90), font=BODY_FONT)

s1.notes_slide.notes_text_frame.text = (
    "Framing: mRNA is a weak predictor of protein, and worse for surface proteins, so targets "
    "nominated on transcript evidence alone are unreliable. We surveyed what public data exists "
    "with BOTH protein and RNA measured on the same samples. Headline: the full CPTAC AML study "
    "is open in the Proteomic Data Commons and gives us 164 patients with four protein modalities, "
    "matched to Beat AML RNA-seq. And we already hold 87 matched Leucegene samples, so we can start "
    "immediately without waiting on downloads or access agreements."
)

# =========================================================================
# SLIDE 2 — light: plan and decisions
# =========================================================================
s2 = prs.slides.add_slide(BLANK)
bg(s2, LIGHT_BG)

box(s2, 0.75, 0.55, 8.0, 0.38, "ANALYTICAL PLAN", size=12, bold=True,
    color=TEAL, font=BODY_FONT)
box(s2, 0.75, 0.93, 7.5, 0.80, "Five phases, and three decisions I need",
    size=28, bold=True, color=INK, font=HEAD_FONT, line=1.05)

phases = [
    ("1", "Harmonise & QC",
     "Unify identifiers and quantification; define patient-level splits before any modelling."),
    ("2", "Bulk baseline",
     "How much does transcript alone explain? Everything later must beat this."),
    ("3", "Cell-type models",
     "Train on CITE-seq, with cell state as an explicit input, projected onto BoneMarrowMap."),
    ("4", "Transfer",
     "Constrain bulk proteomes to equal the cell-type-weighted sum of predictions."),
    ("5", "Validate & apply",
     "Test on our own CITE-seq/biotin data, then rank differential surface targets."),
]
y = 1.86
for num, title, desc in phases:
    circle(s2, 0.78, y + 0.02, 0.42, TEAL if num != "4" else SEAFOAM, num, size=14)
    box(s2, 1.42, y, 6.6, 0.3, title, size=15, bold=True, color=INK, font=BODY_FONT)
    box(s2, 1.42, y + 0.31, 6.6, 0.42, desc, size=11.5, color=MUTED,
        font=BODY_FONT, line=1.15)
    y += 0.94

# --- decisions panel ---
px, pw = 8.55, 4.03
card(s2, px, 1.80, pw, 3.62, CARD)
box(s2, px + 0.32, 2.05, pw - 0.64, 0.35, "DECISIONS NEEDED", size=12, bold=True,
    color=TEAL, font=BODY_FONT)
decisions = [
    ("Whole proteome, or surfaceome only?",
     "Surfaceome is smaller and more relevant if the goal is target selection."),
    ("Is bulk data core, or just pre-training?",
     "Determines whether we commit to the deconvolution approach in phase 4."),
    ("Do we apply for controlled data?",
     "Two cohorts need access agreements — approval is slow, so start now if wanted."),
]
dy = 2.42
for i, (q, a) in enumerate(decisions, start=1):
    box(s2, px + 0.32, dy, pw - 0.64, 0.44, q, size=12.5, bold=True, color=INK,
        font=BODY_FONT, line=1.15)
    box(s2, px + 0.32, dy + 0.46, pw - 0.64, 0.46, a, size=10.5, color=MUTED,
        font=BODY_FONT, line=1.15)
    dy += 0.96

# --- risk / honesty callout ---
card(s2, px, 5.54, pw, 1.30, RGBColor(0xFD, 0xF3, 0xE3))
box(s2, px + 0.32, 5.76, pw - 0.64, 0.28, "REALISTIC TARGET", size=10.5, bold=True,
    color=AMBER, font=BODY_FONT)
box(s2, px + 0.32, 6.08, pw - 0.64, 0.64,
    "Much of protein variance is not encoded in RNA. Success = beating the "
    "transcript-only baseline with honest calibration.",
    size=11, color=INK, font=BODY_FONT, line=1.15)

box(s2, 0.75, 6.72, 7.4, 0.3,
    "Detail in: AML_proteome_dataset_inventory.xlsx · analytical plan (Word)",
    size=9.5, color=MUTED, font=BODY_FONT)

s2.notes_slide.notes_text_frame.text = (
    "Phases 1 and 2 are deliberately unglamorous — we need an honest baseline before any "
    "neural network earns its place. Phase 4 is the methodological core and the part most likely "
    "to fail: it requires each bulk proteome to equal the cell-type-proportion-weighted sum of our "
    "per-cell-type predictions, which lets 375 bulk patients constrain cell-type-resolved output. "
    "The risk is that errors in the proportion estimates propagate straight through. "
    "On decisions: I'd recommend surfaceome-only, since target selection is the endpoint. "
    "Five accessions are still paywalled and need manual confirmation."
)

out = ("/private/tmp/claude-428164798/-Users-bartoniceknenad/5d4fc8f2-9770-44fe-ac46-2bbe3734dbab/"
       "scratchpad/AML_proteome_prediction_slides.pptx")
prs.save(out)
print("saved", out)
