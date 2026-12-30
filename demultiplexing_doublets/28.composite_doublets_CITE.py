#!/usr/bin/env python3
"""
28.composite_doublets_CITE.py

Doublet calling on LK2 with COMPOSITE, using the CITE-seq ADT modality
alongside RNA, benchmarked against the demultiplexing calls that already
exist in results_nf (HTO cell hashing, vireo genotype demux, scDblFinder).

COMPOSITE = COMPound POiSson multIplet dETection (Hu et al., Nat Commun 2024,
doi:10.1038/s41467-024-49448-x). Python package `sccomposite`, source at
https://github.com/CHPGenetics/COMPOSITE. It is the only published multiplet
caller that models the ADT modality directly rather than asking the user to
hand-gate mutually exclusive surface markers, which is why it was picked here.


WHAT COMPOSITE EXPECTS AS INPUT
-------------------------------
Read from the v1.0.0 source, not just the README. Both modalities take a path
to a MatrixMarket `.mtx` of COUNTS, features x cells:

    ADT_modality.composite_adt(input_path)  -> mmread(input_path)
    RNA_modality.composite_rna(input_path)  -> mmread(input_path)

DSB-normalised ADT CANNOT be substituted. Three independent reasons, all in
the code:

  1. `adt_fit_goodness()` does `torch.round(data).int()` then `np.bincount()`.
     np.bincount raises ValueError on negative input. DSB output is negative
     for any marker a cell does not express - in LK2's own DSB table
     (07_cite_qc/.../14_DSB_marker_summary.csv) CD19 has median -0.076 and
     only 47% of values above zero.

  2. `MLE_adt()` clamps the fitted mean and sd non-negative
     (`alpha.data.clamp_(min=0)`, `beta.data.clamp_(min=0)`), so a
     DSB-centred feature could not be fit even if it did not crash.

  3. The doublet signal COMPOSITE keys on IS magnitude additivity: for k cells
     in a droplet the mean scales as alpha*(1+k/(1+exp(-decay))) and the sd as
     (k+1)*beta. DSB deliberately removes per-cell magnitude and ambient
     signal, which destroys exactly that.

  (Also `select_stable()` keeps features with >50% non-zero values, which is
  meaningless on continuous DSB output where essentially nothing is exactly 0.)

"Raw" in COMPOSITE's documentation means UN-NORMALISED, not un-denoised. It has
no objection to CellBender-denoised counts: those are still non-negative
integers, so `np.bincount()` is happy and the count scale the compound-Poisson
model depends on is intact. That distinction is why the RNA modality here is
fed CellBender output - see below.


RNA SOURCE - AMBIENT RETAINED vs REMOVED (--rna-source)
-------------------------------------------------------
Both are supported and they are kept in SEPARATE output trees, because mixing
them silently would make the results uninterpretable:

  cellbender (default)  02_cellbender/<sample>/cellbender_out/
                        <sample>_cellbender_filtered.h5 - ambient REMOVED.
  cellranger_raw        01_cellranger/.../raw_feature_bc_matrix - ambient
                        RETAINED. This is what scDblFinder itself saw.

Output goes to <outroot>/<run>/<sample>/rna_<source>/adt_<mode>/.

Why it matters: COMPOSITE has no ambient term anywhere in its model, and
ambient RNA inflates per-droplet counts in precisely the direction the
compound-Poisson reads as "more cells in this droplet". On cellranger_raw the
RNA modality called 31-40% of cells doublets, of which vireo genotype demux
confirmed ~0% - at or below the rate from picking cells at random.

FAIRNESS CAVEAT: nothing else in the nextflow pipeline consumes CellBender's
denoised counts. main.nf line 99 sends CELLBENDER.out.filtered_h5 to
CELLBENDER_QC and nowhere else; scDblFinder, cellSNP/vireo, CITE_QC, copykat
and numbat all read the CellRanger raw matrix, with CellBender contributing
only its barcode list. So --rna-source cellbender gives COMPOSITE cleaner input
than its comparator gets. That is the right setting for asking "can COMPOSITE
work on this data at all?", but it is NOT a like-for-like comparison against
scDblFinder - use cellranger_raw for that.

COMPOSITE has NO ambient/background component anywhere in its model, so
background ADT does inflate counts in the same direction as "more cells in the
droplet". That concern is real for this data - LK2's raw ADT is 99.9% non-zero
for the top markers and the IgG_Fc control alone averages 73 UMI/cell
(07_cite_qc/.../01_raw_ADT_marker_summary.csv). Mitigations here:

  * Isotype controls are dropped by default (--keep-isotypes to override).
    They read out pure ambient, are high-mean and near-100% detected, so
    `select_stable` would happily pick them as "stable features" and feed
    background straight into the doublet likelihood.
  * --adt-mode ambient_subtracted applies a per-marker background subtraction.
    Read the caveat below before trusting it.


WHY A PROPER CELLBENDER-DENOISED ADT MATRIX DOES NOT EXIST YET
--------------------------------------------------------------
From nextflow/main.nf (steps 2 and 4) and modules/cite_seq_count.nf:

  * CellRanger ran GEX-only for LK2-GEX - "Gene Expression" is the sole
    feature type in raw_feature_bc_matrix - so 02_cellbender is RNA-only.
    There is no CellBender-corrected ADT anywhere in results_nf.
  * CITE-seq-Count was given the CellBender cell list as a WHITELIST
    (`-wl ${emptydrops_barcodes}`, fed CELLBENDER.out.rna_umi_barcodes). So
    all 38,703 barcodes in the ADT matrix are CellBender-called cells. The
    matrix contains no true empty droplets at all.
  * The "background droplets" DSB uses in cite_qc.R are therefore NOT empty
    droplets. They are CellBender cells that emptyDrops rejected (main.nf:
    "EmptyDrops barcodes passed to CITE_QC for DSB background"), gated to low
    RNA and mid protein content.

Consequence for --adt-mode ambient_subtracted: its ambient reference is a set
of low-quality *cells*, not ambient soup, so it will OVER-estimate background
and over-subtract real marker signal. Treat it as a sensitivity check on
`raw`, never as ground truth. Doing this properly needs CITE-seq-Count re-run
over all barcodes (no whitelist) to get a real empty-droplet population, then
CellBender on the ADT matrix.


ADT MODES
---------
  raw                 Raw ADT UMI counts. The paper's validated input, and the
                      baseline every other mode should be compared against.
  ambient_subtracted  Subtract each marker's median count across the
                      background droplets defined as in cite_qc.R, floor at 0,
                      round back to integers so the data stay count-like.
                      Biased as described above.


CELL SET - the same input scDblFinder got
-----------------------------------------
The point of this script is a head-to-head against scDblFinder, so it runs on
scDblFinder's own input, not on anything downstream of it. From
nextflow/bin/scdblfinder.R and main.nf step 5, scDblFinder was given:

    CellRanger raw_feature_bc_matrix, subset to the CELLBENDER barcode list
    (main.nf: `cell_barcodes = CELLBENDER.out.cellbender_barcodes`; the
    module's arg is misleadingly named `emptydrops_barcodes`), then
    CreateSeuratObject(min.cells=3, min.features=100) and nFeature_RNA > 100
    -> the 38,478 cells in 05_scdblfinder/.../
       cell_metadata_after_RNA_scDblFinder_nonfiltered.csv

  scdblfinder (default)  Exactly those 38,478 barcodes, read off scDblFinder's
                         nonfiltered metadata so the cell set is identical by
                         construction rather than re-derived. RNA counts are
                         CellBender-denoised (see above), so the cells match
                         scDblFinder's input but the counts are cleaner.
  demux                  The 33,224 barcodes in 06_demux_comparison. Only for
                         the case where you want HTO/vireo truth on every cell
                         - this table is POST-scDblFinder-filtering, so
                         scDblFinder.class is "singlet" for all 33,224 rows and
                         no real comparison against it is possible.

Gene filtering necessarily differs from scDblFinder's: COMPOSITE's
select_stable() only models features detected in >50% of cells and picks its
own top 300, which is far stricter than Seurat's min.cells=3. Same cells and
same counts, different feature subset - that is inherent to the method.

CAVEAT ON TRUTH COVERAGE: HTO and vireo calls exist only for the 33,224 cells
that survived scDblFinder filtering, because PROCESS_CELLSNP_HTO runs on
SCDBLFINDER.out.filtered_rds. So on the default cell set, the ~5,254 cells
scDblFinder called doublets have NO hashing truth. Concordance between
COMPOSITE and scDblFinder is reported over all 38,478; precision/recall
against HTO and vireo are reported over the subset where truth exists, and the
tables state which n applies. Closing that gap means re-running HTODemux on
the full cell set from 04_cite_seq_count/.../hto_counts_LK2_emptydrops.

HTO "Negative" (5,348 cells) and vireo "unassigned" (6,456) are excluded when
scoring against that method rather than being counted as singlets. Note also
that with 4 hashtags HTODemux can only see ~3/4 of true doublets (same-hash
doublets are invisible), so the HTO doublet rate is a floor, not the truth.


REQUIREMENTS / RUNNING
----------------------
Needs `sccomposite` (pip install sccomposite==1.0.0) plus torch, scipy,
sklearn, pandas, matplotlib and h5py (for the CellBender h5). Run via 28.composite_doublets_CITE.sh on a
compute node - never the login node. `prob_k0_*` uses np.float128, which
exists on the cluster's Linux x86_64 but not on an ARM Mac, so this will not
run locally.

Usage:
  python 28.composite_doublets_CITE.py \
      --run-id 260528_VH01624_464_222K7VKNX \
      --sample LK2-GEX \
      --adt-mode raw
"""

import argparse
import gzip
import json
import os
import sys
import tempfile
from collections import OrderedDict

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread, mmwrite

import matplotlib
matplotlib.use("Agg")  # must precede sccomposite, which imports pyplot
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------

DEFAULT_RUN_ID = "260528_VH01624_464_222K7VKNX"
DEFAULT_SAMPLE = "LK2-GEX"
DEFAULT_SHORT = "LK2"
DEFAULT_RESULTS_NF = "../../results_nf"
DEFAULT_OUTROOT = "../../results/composite_doublets"

# positive.quantile used by the pipeline's HTODemux run, part of the filename
DEMUX_TAG = "positive_quantile_0.99"

# Markers dropped before modelling: these read out ambient, not biology.
ISOTYPE_PATTERNS = ("isotype", "igg", "control")
# CITE-seq-Count appends this as a feature row; it is not a marker.
UNMAPPED_FEATURE = "unmapped"


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------

def _open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def _read_lines(path):
    with _open_maybe_gz(path) as fh:
        return [ln.rstrip("\n") for ln in fh if ln.strip() != ""]


def _find(dirpath, stem):
    """Locate <stem>.tsv[.gz] / <stem>.mtx[.gz] inside dirpath."""
    for ext in (".tsv.gz", ".tsv", ".mtx.gz", ".mtx"):
        cand = os.path.join(dirpath, stem + ext)
        if os.path.exists(cand):
            return cand
    raise FileNotFoundError(f"no {stem}.* in {dirpath}")


def read_features(dirpath, name_col=0, keep_type=None):
    """Read features.tsv, returning (names, row indices kept)."""
    lines = [ln.split("\t") for ln in _read_lines(_find(dirpath, "features"))]
    keep, names = [], []
    for i, parts in enumerate(lines):
        if keep_type is not None and len(parts) > 2 and parts[2] != keep_type:
            continue
        keep.append(i)
        names.append(parts[name_col] if len(parts) > name_col else parts[0])
    return names, np.array(keep, dtype=np.int64), len(lines)


def read_mtx_dir(dirpath, name_col=0):
    """Read a small mtx directory whole (used for ADT only).

    Returns (csr features x cells, feature names, barcodes). Both CellRanger
    and CITE-seq-Count write features x barcodes, which is also the
    orientation COMPOSITE's select_stable() expects.
    """
    mat = mmread(_find(dirpath, "matrix")).tocsr()
    names, _, n_feat = read_features(dirpath, name_col=name_col)
    barcodes = [ln.split("\t")[0] for ln in _read_lines(_find(dirpath, "barcodes"))]
    if mat.shape != (n_feat, len(barcodes)):
        raise ValueError(
            f"{dirpath}: matrix is {mat.shape} but got {n_feat} features "
            f"and {len(barcodes)} barcodes"
        )
    return mat, names, barcodes


MTX_CHUNK = 5_000_000  # triplets per pandas chunk when streaming the raw mtx


def _mtx_header(path):
    """Return (n_rows, n_cols, nnz, n_header_lines) for a MatrixMarket file."""
    n_header = 0
    with _open_maybe_gz(path) as fh:
        for line in fh:
            n_header += 1
            if line.startswith("%"):
                continue
            dims = line.split()
            return int(dims[0]), int(dims[1]), int(dims[2]), n_header
    raise ValueError(f"{path}: no dimension line found")


def stream_mtx_columns(path, wanted_cols):
    """Stream a large MatrixMarket file: subset columns AND total every column.

    Used for --rna-source cellranger_raw. The CellRanger raw matrix is 456 MB
    gzipped (~250M triplets); mmread would materialise the lot, so read it in
    C-speed pandas chunks instead. Per-barcode totals are accumulated for all
    columns because --adt-mode ambient_subtracted needs them to define DSB's
    background droplets.

    wanted_cols maps 0-based source column -> output column position.
    """
    n_rows, n_cols, nnz, n_header = _mtx_header(path)
    lookup = np.full(n_cols, -1, dtype=np.int64)
    for src, dst in wanted_cols.items():
        lookup[src] = dst

    totals = np.zeros(n_cols, dtype=np.int64)
    rows, cols, vals, seen = [], [], [], 0
    reader = pd.read_csv(path, sep=r"\s+", skiprows=n_header, header=None,
                         names=("r", "c", "v"), dtype=np.int64, chunksize=MTX_CHUNK)
    for chunk in reader:
        r = chunk["r"].to_numpy() - 1
        c = chunk["c"].to_numpy() - 1
        v = chunk["v"].to_numpy()
        seen += len(v)
        totals += np.bincount(c, weights=v, minlength=n_cols).astype(np.int64)
        dst = lookup[c]
        keep = dst >= 0
        if keep.any():
            rows.append(r[keep]); cols.append(dst[keep]); vals.append(v[keep])
        print(f"    ...{seen:,} / {nnz:,} entries", end="\r", flush=True)
    print(f"    read {seen:,} entries" + " " * 20)

    if rows:
        mat = sp.csr_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(n_rows, len(wanted_cols)))
    else:
        mat = sp.csr_matrix((n_rows, len(wanted_cols)), dtype=np.int64)
    return mat, totals


def read_cellbender_h5(path):
    """Read a CellBender remove-background output h5 (CellRanger format).

    Returns (csc genes x cells, gene names, barcodes, per-cell totals).

    CellBender writes DENOISED counts: still non-negative integers, just with
    ambient molecules removed. That is exactly what COMPOSITE wants - its
    objection is to *normalised* data (CLR/DSB/log), which breaks
    `np.bincount()` in the goodness-of-fit step and destroys the count scale
    the compound-Poisson model depends on. Denoised counts break neither, and
    removing ambient is the point: ambient inflates per-droplet counts in the
    same direction the model reads as "more cells in this droplet".
    """
    import h5py  # only needed for this path; keep the import local

    with h5py.File(path, "r") as fh:
        g = fh["matrix"]
        data = g["data"][:]
        indices = g["indices"][:]
        indptr = g["indptr"][:]
        shape = tuple(g["shape"][:])            # (genes, cells)
        barcodes = [b.decode() if isinstance(b, bytes) else str(b)
                    for b in g["barcodes"][:]]
        names = [n.decode() if isinstance(n, bytes) else str(n)
                 for n in g["features"]["name"][:]]
        ftypes = g["features"]["feature_type"][:]
        ftypes = [t.decode() if isinstance(t, bytes) else str(t) for t in ftypes]

    if len(indptr) != shape[1] + 1:
        raise ValueError(
            f"{path}: indptr length {len(indptr)} does not match "
            f"{shape[1]} cells + 1 - not the expected CSC layout")
    if data.min(initial=0) < 0:
        raise ValueError(f"{path}: negative counts - COMPOSITE cannot model these")

    mat = sp.csc_matrix((data, indices, indptr), shape=shape)

    keep = [i for i, t in enumerate(ftypes) if t == "Gene Expression"]
    if len(keep) != shape[0]:
        mat = mat[keep, :]
        names = [names[i] for i in keep]

    totals = np.asarray(mat.sum(axis=0)).ravel().astype(np.int64)
    return mat.tocsr(), names, barcodes, totals


def harmonise_barcodes(barcodes, reference):
    """Make CITE-seq-Count barcodes match CellRanger's -1 suffix convention.

    cite_qc.R does the same via read_citeseq_count_matrix(add_suffix=TRUE).
    Only applied if it actually improves overlap with the reference set.
    """
    ref = set(reference)
    as_is = sum(1 for b in barcodes if b in ref)
    suffixed = [b if b.endswith("-1") else b + "-1" for b in barcodes]
    with_suffix = sum(1 for b in suffixed if b in ref)

    if with_suffix > as_is:
        print(f"  barcode suffix '-1' added ({as_is} -> {with_suffix} matching reference)")
        return suffixed
    return list(barcodes)


# ---------------------------------------------------------------------------
# Feature filtering
# ---------------------------------------------------------------------------

def _marker_stem(feature):
    """'CD80-ACGAATCAATCTGTG' -> 'CD80'; keeps hyphenated names intact."""
    return feature.rsplit("-", 1)[0] if "-" in feature else feature


def filter_adt_features(mat, features, keep_isotypes=False, extra_exclude=(), quiet=False):
    """Drop `unmapped`, isotype controls, and anything named in extra_exclude."""
    exclude = {e.lower() for e in extra_exclude}
    drop = OrderedDict()
    for i, f in enumerate(features):
        low = f.lower()
        if low == UNMAPPED_FEATURE:
            drop[i] = "unmapped"
        elif not keep_isotypes and any(p in low for p in ISOTYPE_PATTERNS):
            drop[i] = "isotype/control"
        elif low in exclude or _marker_stem(f).lower() in exclude:
            drop[i] = "user excluded"

    if drop and not quiet:
        print(f"  dropping {len(drop)} ADT feature(s):")
        for i, why in drop.items():
            print(f"    {features[i]}  [{why}]")

    keep = [i for i in range(len(features)) if i not in drop]
    return mat[keep, :], [features[i] for i in keep]


def prefilter_rna_genes(mat, features, min_detection=0.5):
    """Keep genes detected in > min_detection of cells.

    This is NOT an approximation: select_stable() applies exactly this filter
    (`nonzero_proportion > 0.5`) as its first step before ranking the top 300
    by mean/sd of log1p. Doing it here keeps the result identical while
    stopping select_stable()'s `full.todense()` from materialising a ~10 GB
    dense array for a 36k gene x 33k cell matrix.
    """
    n_cells = mat.shape[1]
    detected = np.asarray((mat > 0).sum(axis=1)).ravel() / n_cells
    keep = np.where(detected > min_detection)[0]
    print(f"  RNA genes detected in >{min_detection:.0%} of cells: "
          f"{len(keep)} of {mat.shape[0]}")
    if len(keep) < 300:
        print(f"  WARNING: only {len(keep)} genes pass - COMPOSITE wants 300 stable "
              f"RNA features and will warn about unreliable inference")
    return mat[keep, :], [features[i] for i in keep]


# ---------------------------------------------------------------------------
# Ambient subtraction
# ---------------------------------------------------------------------------

def estimate_ambient(adt_mat, adt_barcodes, cell_barcodes, rna_totals,
                     prot_lo=1.5, prot_hi=4.0, rna_hi=2.5):
    """Per-marker background level from cite_qc.R's background droplets.

    Background definition mirrors nextflow/bin/cite_qc.R: present in the ADT
    matrix, absent from the emptyDrops cell list, log10(ADT total + 1) within
    [prot_lo, prot_hi] and log10(RNA total + 1) below rna_hi.

    These are NOT empty droplets - see the module docstring. Returns
    (per-marker median vector, n background droplets used).
    """
    cells = set(cell_barcodes)
    prot_size = np.log10(np.asarray(adt_mat.sum(axis=0)).ravel() + 1)

    is_bg = np.zeros(len(adt_barcodes), dtype=bool)
    for i, bc in enumerate(adt_barcodes):
        if bc in cells:
            continue
        if not (prot_lo <= prot_size[i] <= prot_hi):
            continue
        rna_total = rna_totals.get(bc)
        if rna_total is None or np.log10(rna_total + 1) >= rna_hi:
            continue
        is_bg[i] = True

    n_bg = int(is_bg.sum())
    print(f"  background droplets for ambient estimate: {n_bg}")
    if n_bg == 0:
        raise RuntimeError(
            "no background droplets found - cannot estimate ambient. Use "
            "--adt-mode raw, or re-count ADT over all barcodes first."
        )
    if n_bg < 1000:
        print("  WARNING: <1000 background droplets - ambient estimate is shaky. "
              "cite_qc.R warns at the same threshold; check "
              "07_cite_qc/.../12_raw_droplet_QC_background_vs_cells.pdf")

    bg = adt_mat[:, np.where(is_bg)[0]].toarray()
    return np.median(bg, axis=1), n_bg


def apply_ambient_subtraction(mat, ambient):
    """Subtract per-marker ambient, floor at 0, keep integers."""
    dense = mat.toarray().astype(np.float64)
    dense -= ambient[:, None]
    np.clip(dense, 0, None, out=dense)
    np.rint(dense, out=dense)
    removed = 1.0 - dense.sum() / max(mat.sum(), 1)
    print(f"  ambient subtraction removed {removed:.1%} of total ADT counts")
    return sp.csr_matrix(dense.astype(np.int64))


# ---------------------------------------------------------------------------
# COMPOSITE
# ---------------------------------------------------------------------------

def write_mtx_int(mat, path):
    """Write features x cells as integer MatrixMarket for mmread()."""
    coo = sp.coo_matrix(mat)
    coo = sp.coo_matrix(
        (np.rint(coo.data).astype(np.int64), (coo.row, coo.col)), shape=coo.shape
    )
    mmwrite(path, coo, field="integer")
    return path if path.endswith(".mtx") else path + ".mtx"


def run_composite(rna_mtx, adt_mtx, args):
    """Run the ADT, RNA and joint COMPOSITE models. Returns a dict of arrays."""
    from sccomposite import ADT_modality, RNA_modality, Multiomics

    out = {}

    print("\n[COMPOSITE] ADT modality")
    adt_class, adt_consistency = ADT_modality.composite_adt(
        adt_mtx, N=args.max_cells_per_droplet, lr=args.lr_adt,
        p=args.singlet_prior, tolerance=args.tolerance, corr=False,
    )
    out["composite_adt_class"] = np.asarray(adt_class)
    out["composite_adt_consistency"] = np.asarray(adt_consistency, dtype=float)

    print("\n[COMPOSITE] RNA modality")
    rna_class, rna_consistency = RNA_modality.composite_rna(
        rna_mtx, N=args.max_cells_per_droplet, lr=args.lr_rna,
        p=args.singlet_prior, tolerance=args.tolerance,
    )
    out["composite_rna_class"] = np.asarray(rna_class)
    out["composite_rna_consistency"] = np.asarray(rna_consistency, dtype=float)

    print("\n[COMPOSITE] joint RNA + ADT")
    # composite_multiomics combines the two per-cell probabilities elementwise
    # with softmax weights, so RNA and ADT must carry the SAME cells in the
    # SAME order. Guaranteed upstream by build_matrices().
    joint_class, joint_prob = Multiomics.composite_multiomics(
        RNA=rna_mtx, ADT=adt_mtx, N=args.max_cells_per_droplet,
        lr1=args.lr_rna, lr2=args.lr_adt, p=args.singlet_prior,
        tolerance=args.tolerance, corr=False,
    )
    out["composite_class"] = np.asarray(joint_class)
    out["composite_prob"] = np.asarray(joint_prob, dtype=float)

    return out


# ---------------------------------------------------------------------------
# Benchmarking
# ---------------------------------------------------------------------------

def binarise(series, doublet_labels, singlet_labels):
    """Map a label column to True (doublet) / False (singlet) / NA (excluded)."""
    lower = series.astype(str).str.lower()
    out = pd.Series(np.nan, index=series.index, dtype="object")
    out[lower.isin([s.lower() for s in singlet_labels])] = False
    out[lower.isin([s.lower() for s in doublet_labels])] = True
    return out


def compare_pair(truth, pred, truth_name, pred_name):
    """2x2 agreement between two binary doublet calls, NA rows dropped."""
    ok = truth.notna() & pred.notna()
    if not ok.any():
        return None
    t = truth[ok].astype(bool).to_numpy()
    p = pred[ok].astype(bool).to_numpy()
    n = len(t)

    tp = int((t & p).sum())
    fp = int((~t & p).sum())
    fn = int((t & ~p).sum())
    tn = int((~t & ~p).sum())

    precision = tp / (tp + fp) if (tp + fp) else np.nan
    recall = tp / (tp + fn) if (tp + fn) else np.nan
    if precision == precision and recall == recall and (precision + recall) > 0:
        f1 = 2 * precision * recall / (precision + recall)
    else:
        f1 = np.nan

    return OrderedDict([
        ("truth", truth_name),
        ("prediction", pred_name),
        ("n_evaluated", n),
        ("truth_doublets", int(t.sum())),
        ("pred_doublets", int(p.sum())),
        ("TP", tp), ("FP", fp), ("FN", fn), ("TN", tn),
        ("precision", precision),
        ("recall", recall),
        ("f1", f1),
        ("jaccard", tp / (tp + fp + fn) if (tp + fp + fn) else np.nan),
        ("accuracy", (tp + tn) / n),
    ])


def build_benchmark(df, tables_dir):
    """Score every COMPOSITE variant, plus scDblFinder, against HTO and vireo."""
    calls = OrderedDict()

    for name, col, doublets, singlets in (
        ("HTO", "hto_class", ["doublet"], ["singlet"]),
        ("vireo", "vireo_class", ["doublet"], ["singlet"]),
        ("scDblFinder", "scDblFinder.class", ["doublet"], ["singlet"]),
    ):
        if col in df.columns:
            calls[name] = binarise(df[col], doublets, singlets)

    for name, col in (("COMPOSITE_joint", "composite_class"),
                      ("COMPOSITE_ADT", "composite_adt_class"),
                      ("COMPOSITE_RNA", "composite_rna_class")):
        if col in df.columns:
            calls[name] = df[col].map({1: True, 0: False})

    # per-method call rates
    rates = []
    for name, s in calls.items():
        valid = s.notna()
        rates.append(OrderedDict([
            ("method", name),
            ("n_cells_called", int(valid.sum())),
            ("n_doublets", int(s[valid].astype(bool).sum()) if valid.any() else 0),
            ("doublet_rate", float(s[valid].astype(bool).mean()) if valid.any() else np.nan),
            ("n_excluded_ambiguous", int((~valid).sum())),
        ]))
    rates_df = pd.DataFrame(rates)
    rates_df.to_csv(os.path.join(tables_dir, "01_doublet_rate_by_method.csv"), index=False)

    if "scDblFinder" in calls:
        n_sdf = int(calls["scDblFinder"].dropna().astype(bool).sum())
        if n_sdf == 0:
            print("\n  NOTE: scDblFinder flags 0 doublets in this cell set - expected "
                  "on --cell-set demux, which is already post-scDblFinder-filtering. "
                  "Use the default --cell-set scdblfinder for a real comparison.")

    # every prediction against each reference
    rows = []
    for truth_name in ("HTO", "vireo"):
        if truth_name not in calls:
            continue
        for pred_name, pred in calls.items():
            if pred_name == truth_name:
                continue
            res = compare_pair(calls[truth_name], pred, truth_name, pred_name)
            if res:
                rows.append(res)

    bench_df = pd.DataFrame(rows)
    bench_df.to_csv(os.path.join(tables_dir, "02_benchmark_vs_reference.csv"), index=False)

    # cross-tabs of the joint call against each reference
    if "composite_class" in df.columns:
        joint = df["composite_class"].map({1: "doublet", 0: "singlet"})
        for ref in ("hto_class", "vireo_class", "scDblFinder.class"):
            if ref in df.columns:
                ct = pd.crosstab(df[ref], joint, dropna=False)
                ct.to_csv(os.path.join(
                    tables_dir, f"03_crosstab_composite_vs_{ref.replace('.', '_')}.csv"))

    return rates_df, bench_df, calls


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def plot_rates(rates_df, path):
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(rates_df["method"], rates_df["doublet_rate"] * 100, color="#4c72b0")
    for i, (n, r) in enumerate(zip(rates_df["n_doublets"], rates_df["doublet_rate"])):
        if r == r:
            ax.text(i, r * 100, f"{n}", ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("doublets (%)")
    ax.set_title("Doublet rate by method")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_benchmark(bench_df, path):
    if bench_df.empty:
        return
    sub = bench_df[bench_df["truth"] == "HTO"]
    if sub.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 4))
    x = np.arange(len(sub))
    w = 0.27
    for off, col, colour in ((-w, "precision", "#4c72b0"),
                             (0.0, "recall", "#dd8452"),
                             (w, "f1", "#55a868")):
        ax.bar(x + off, sub[col], width=w, label=col, color=colour)
    ax.set_xticks(x)
    ax.set_xticklabels(sub["prediction"], rotation=30, ha="right")
    ax.set_ylim(0, 1)
    ax.set_ylabel("score")
    ax.set_title("Agreement with HTO hashing calls (Negative cells excluded)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_consistency(df, path):
    cols = [c for c in ("composite_adt_consistency", "composite_rna_consistency")
            if c in df.columns]
    if not cols:
        return
    n_panels = len(cols) + (1 if "composite_prob" in df.columns else 0)
    fig, axes = plt.subplots(1, n_panels, figsize=(4.5 * n_panels, 3.6))
    axes = np.atleast_1d(axes)
    for ax, c in zip(axes, cols):
        ax.hist(df[c].dropna(), bins=50, color="#4c72b0")
        ax.axvline(0.5, color="crimson", ls="--", lw=1)
        ax.set_title(c.replace("composite_", "").replace("_", " "))
        ax.set_xlabel("consistency")
        ax.set_ylabel("cells")
    if "composite_prob" in df.columns:
        axes[-1].hist(df["composite_prob"].dropna(), bins=50, color="#55a868")
        axes[-1].axvline(0.5, color="crimson", ls="--", lw=1)
        axes[-1].set_title("joint doublet probability")
        axes[-1].set_xlabel("P(doublet)")
        axes[-1].set_ylabel("cells")
    fig.suptitle("COMPOSITE per-cell confidence (red = 0.5 cutoff)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_overlap(calls, path):
    """How the joint COMPOSITE call co-occurs with HTO and scDblFinder."""
    keys = [k for k in ("COMPOSITE_joint", "HTO", "scDblFinder") if k in calls]
    if len(keys) < 2:
        return
    frame = pd.DataFrame({k: calls[k] for k in keys}).dropna().astype(bool)
    if frame.empty:
        return
    combo = frame.apply(
        lambda r: " + ".join([k for k in keys if r[k]]) or "none", axis=1
    ).value_counts()

    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(combo.index.astype(str), combo.values, color="#937860")
    ax.set_yscale("log")
    ax.set_ylabel("cells (log)")
    ax.set_title("Which methods flag the same droplets as doublets")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

def load_cell_set(args, paths):
    """Return (wanted barcodes, metadata frame, description).

    Default is scDblFinder's own scored cell set, so COMPOSITE sees the same
    droplets from the same CellRanger raw counts and the comparison is
    head-to-head rather than downstream of scDblFinder's filtering.
    """
    demux = pd.read_csv(paths["demux"], low_memory=False)
    demux["barcode"] = demux["barcode"].astype(str)

    if args.cell_set == "demux":
        return demux["barcode"].tolist(), demux, "06_demux_comparison (post-scDblFinder)"

    sdf = pd.read_csv(paths["scdblfinder"], low_memory=False)
    sdf = sdf.rename(columns={sdf.columns[0]: "barcode"})
    sdf["barcode"] = sdf["barcode"].astype(str)
    # Keep scDblFinder's own columns - they retain its doublet calls. The demux
    # table is post-filtering, so its scDblFinder.class is uniformly "singlet"
    # and must not overwrite them; only take columns unique to demux.
    demux_only = ["barcode"] + [c for c in demux.columns if c not in sdf.columns]
    meta = sdf.merge(demux[demux_only], on="barcode", how="left")

    n_truth = int(meta["hto_class"].notna().sum()) if "hto_class" in meta else 0
    print(f"  HTO/vireo truth available for {n_truth} of {len(sdf)} cells "
          f"({len(sdf) - n_truth} scDblFinder doublets have none - see docstring)")
    return sdf["barcode"].tolist(), meta, "05_scdblfinder (nonfiltered, scDblFinder's own input)"


def build_matrices(args, paths, tmpdir):
    """Load, filter and align RNA + ADT; write the two .mtx COMPOSITE reads."""
    print("\n[1/5] reading ADT counts")
    adt_full, adt_features, adt_barcodes = read_mtx_dir(paths["adt"])
    print(f"  ADT: {adt_full.shape[0]} features x {adt_full.shape[1]} barcodes")

    if args.rna_source == "cellbender":
        print("\n[2/5] reading CellBender-denoised RNA counts (ambient REMOVED)")
        rna_full, rna_features_all, rna_barcodes, rna_totals_vec = \
            read_cellbender_h5(paths["rna"])
        rna_rows = None
        print(f"  RNA: {rna_full.shape[0]} genes x {rna_full.shape[1]} barcodes")
    else:
        print("\n[2/5] reading CellRanger raw RNA feature/barcode names "
              "(ambient RETAINED)")
        rna_full = None  # streamed later, after the cell set is known
        rna_features_all, rna_rows, _ = read_features(
            paths["rna"], name_col=1, keep_type="Gene Expression")
        rna_barcodes = [ln.split("\t")[0]
                        for ln in _read_lines(_find(paths["rna"], "barcodes"))]
        rna_totals_vec = None
        print(f"  RNA: {len(rna_features_all)} genes x {len(rna_barcodes)} barcodes")

    adt_barcodes = harmonise_barcodes(adt_barcodes, rna_barcodes)

    print("\n[3/5] filtering ADT features")
    adt_full, adt_features = filter_adt_features(
        adt_full, adt_features, keep_isotypes=args.keep_isotypes,
        extra_exclude=tuple(args.exclude_features),
    )
    print(f"  ADT features kept: {len(adt_features)}")
    if len(adt_features) < 15:
        print("  WARNING: COMPOSITE's default is 15 stable ADT features; fewer "
              "markers means it will warn about unreliable inference")

    # ---- choose the cell set ----------------------------------------------
    wanted, meta, source = load_cell_set(args, paths)
    adt_index = {b: i for i, b in enumerate(adt_barcodes)}
    rna_index = {b: i for i, b in enumerate(rna_barcodes)}
    cells = [b for b in wanted if b in adt_index and b in rna_index]
    print(f"\n  cell set: {source} -> {len(wanted)} barcodes")
    print(f"  with both RNA and ADT: {len(cells)}")
    if not cells:
        raise RuntimeError("no barcodes shared between the cell set, RNA and ADT")
    if len(wanted) - len(cells):
        print(f"  {len(wanted) - len(cells)} barcode(s) dropped for missing RNA or ADT")

    if args.subsample and args.subsample < len(cells):
        rng = np.random.default_rng(args.seed)
        cells = sorted(rng.choice(np.array(cells), size=args.subsample, replace=False).tolist())
        print(f"  SUBSAMPLED to {len(cells)} cells (--subsample, testing only)")

    # ---- subset RNA to the chosen cells -------------------------------------
    if args.rna_source == "cellbender":
        print("\n[4/5] subsetting CellBender RNA to the cell set")
        rna = rna_full[:, [rna_index[b] for b in cells]]
    else:
        print("\n[4/5] streaming CellRanger raw RNA counts (slow: ~456 MB gz)")
        wanted_cols = {rna_index[b]: pos for pos, b in enumerate(cells)}
        rna, rna_totals_vec = stream_mtx_columns(_find(paths["rna"], "matrix"),
                                                 wanted_cols)
        rna = rna[rna_rows, :]  # restrict to Gene Expression rows
    print(f"  RNA subset: {rna.shape[0]} genes x {rna.shape[1]} cells")

    # ---- ADT: subset to cells, optional ambient subtraction ----------------
    adt = adt_full[:, [adt_index[b] for b in cells]]

    ambient_meta = {"mode": args.adt_mode}
    if args.adt_mode == "ambient_subtracted":
        print("\n  estimating ADT ambient from cite_qc.R's background droplets")
        print("  CAVEAT: these are emptyDrops-rejected CellBender cells, not empty "
              "droplets - expect over-subtraction (see module docstring)")
        rna_totals = {b: int(rna_totals_vec[i]) for i, b in enumerate(rna_barcodes)}
        cell_list = _read_lines(paths["emptydrops"])
        ambient, n_bg = estimate_ambient(adt_full, adt_barcodes, cell_list, rna_totals)
        adt = apply_ambient_subtraction(adt, ambient)
        ambient_meta.update({
            "n_background_droplets": n_bg,
            "background_definition": "in ADT matrix, not in emptyDrops cell list, "
                                     "log10(ADT+1) in [1.5, 4.0], log10(RNA+1) < 2.5",
            "ambient_median_per_marker": dict(
                zip(adt_features, ambient.round(3).tolist())),
        })

    # ---- RNA gene prefilter -------------------------------------------------
    print("\n[5/5] prefiltering RNA genes")
    rna, rna_features = prefilter_rna_genes(rna, rna_features_all, args.rna_min_detection)

    adt_mtx = write_mtx_int(adt, os.path.join(tmpdir, "ADT.mtx"))
    rna_mtx = write_mtx_int(rna, os.path.join(tmpdir, "RNA.mtx"))
    print(f"\n  wrote {adt_mtx}")
    print(f"  wrote {rna_mtx}")

    return cells, meta, adt_mtx, rna_mtx, adt_features, rna_features, ambient_meta


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="COMPOSITE doublet calling on CITE-seq ADT + RNA, benchmarked "
                    "against HTO / vireo / scDblFinder.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument("--run-id", default=DEFAULT_RUN_ID)
    ap.add_argument("--sample", default=DEFAULT_SAMPLE, help="e.g. LK2-GEX")
    ap.add_argument("--sample-short", default=DEFAULT_SHORT, help="e.g. LK2")
    ap.add_argument("--results-nf", default=DEFAULT_RESULTS_NF)
    ap.add_argument("--outroot", default=DEFAULT_OUTROOT)
    ap.add_argument("--rna-source", choices=("cellbender", "cellranger_raw"),
                    default="cellbender",
                    help="cellbender = ambient-REMOVED denoised counts; "
                         "cellranger_raw = ambient-RETAINED raw counts, which is "
                         "what scDblFinder itself saw. Results are written to "
                         "separate output trees so the two never mix.")
    ap.add_argument("--adt-mode", choices=("raw", "ambient_subtracted"), default="raw",
                    help="see module docstring; DSB is not an option and cannot be")
    ap.add_argument("--cell-set", choices=("scdblfinder", "demux"), default="scdblfinder",
                    help="scdblfinder = the same 38,478 droplets scDblFinder scored, "
                         "from the same CellRanger raw counts (head-to-head). "
                         "demux = the post-scDblFinder 33,224 with full HTO truth")
    ap.add_argument("--keep-isotypes", action="store_true",
                    help="keep isotype controls as modelling features (not advised)")
    ap.add_argument("--exclude-features", nargs="*", default=[],
                    help="extra ADT markers to drop, e.g. biotin")
    ap.add_argument("--rna-min-detection", type=float, default=0.5,
                    help="gene detection-rate floor; matches select_stable()")
    ap.add_argument("--max-cells-per-droplet", type=int, default=3,
                    help="COMPOSITE N")
    ap.add_argument("--singlet-prior", type=float, default=0.7,
                    help="COMPOSITE p. LK2's HTO calls imply ~0.86 observed "
                         "singlets, ~0.81 once same-hash doublets are accounted for")
    ap.add_argument("--lr-adt", type=float, default=0.02)
    ap.add_argument("--lr-rna", type=float, default=0.001)
    ap.add_argument("--tolerance", type=int, default=15)
    ap.add_argument("--subsample", type=int, default=0,
                    help="run on N random cells only, for a quick smoke test")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep-mtx", action="store_true",
                    help="keep the intermediate RNA.mtx / ADT.mtx in the output dir")
    args = ap.parse_args(argv)

    run_dir = os.path.join(args.results_nf, args.run_id)
    paths = {
        "adt": os.path.join(run_dir, "04_cite_seq_count", args.sample,
                            f"adt_counts_{args.sample_short}_raw", "umi_count"),
        "rna": (
            os.path.join(run_dir, "02_cellbender", args.sample, "cellbender_out",
                         f"{args.sample}_cellbender_filtered.h5")
            if args.rna_source == "cellbender" else
            os.path.join(run_dir, "01_cellranger", args.sample, args.sample,
                         "outs", "raw_feature_bc_matrix")
        ),
        "demux": os.path.join(run_dir, "06_demux_comparison", args.sample, "tables",
                              f"cell_metadata_HTO_vireo_combined_{DEMUX_TAG}"
                              "_with_sample_name_unfiltered.csv"),
        "scdblfinder": os.path.join(run_dir, "05_scdblfinder", args.sample, "tables",
                                    "cell_metadata_after_RNA_scDblFinder_nonfiltered.csv"),
        "emptydrops": os.path.join(run_dir, "02_emptydrops", args.sample, "barcodes",
                                   "emptydrops_barcodes.txt"),
    }
    missing = [k for k, v in paths.items() if not os.path.exists(v)]
    if missing:
        for k in missing:
            print(f"ERROR: missing {k}: {paths[k]}", file=sys.stderr)
        return 1

    # Output tree is keyed on RNA source FIRST, so ambient-retained and
    # ambient-removed results can never land in the same directory.
    out_dir = os.path.join(args.outroot, args.run_id, args.sample,
                           f"rna_{args.rna_source}", f"adt_{args.adt_mode}")
    figures_dir = os.path.join(out_dir, "figures")
    tables_dir = os.path.join(out_dir, "tables")
    os.makedirs(figures_dir, exist_ok=True)
    os.makedirs(tables_dir, exist_ok=True)

    print("=" * 72)
    print(f"COMPOSITE doublet calling - {args.run_id} / {args.sample}")
    print(f"RNA source: {args.rna_source}"
          f"  ({'ambient REMOVED' if args.rna_source == 'cellbender' else 'ambient RETAINED'})")
    print(f"ADT mode : {args.adt_mode}")
    print(f"cell set : {args.cell_set}")
    print(f"output   : {out_dir}")
    print("=" * 72)

    tmpdir = tempfile.mkdtemp(prefix="composite_mtx_",
                              dir=out_dir if args.keep_mtx else None)
    cells, meta, adt_mtx, rna_mtx, adt_features, rna_features, ambient_meta = \
        build_matrices(args, paths, tmpdir)

    results = run_composite(rna_mtx, adt_mtx, args)

    # ---- assemble per-cell output ------------------------------------------
    calls_df = pd.DataFrame({"barcode": cells})
    for k, v in results.items():
        if len(v) != len(cells):
            raise RuntimeError(
                f"{k} has {len(v)} values for {len(cells)} cells - COMPOSITE "
                f"returned an unexpected length"
            )
        calls_df[k] = v

    merged = calls_df.merge(meta, on="barcode", how="left")
    merged.to_csv(os.path.join(tables_dir, "00_composite_calls_with_metadata.csv"),
                  index=False)

    rates_df, bench_df, calls = build_benchmark(merged, tables_dir)

    plot_rates(rates_df, os.path.join(figures_dir, "01_doublet_rate_by_method.pdf"))
    plot_benchmark(bench_df, os.path.join(figures_dir, "02_agreement_with_HTO.pdf"))
    plot_consistency(merged, os.path.join(figures_dir, "03_composite_confidence.pdf"))
    plot_overlap(calls, os.path.join(figures_dir, "04_method_overlap.pdf"))

    with open(os.path.join(tables_dir, "99_run_parameters.json"), "w") as fh:
        json.dump({
            "run_id": args.run_id,
            "sample": args.sample,
            "adt_mode": args.adt_mode,
            "cell_set": args.cell_set,
            "n_cells": len(cells),
            "n_adt_features": len(adt_features),
            "adt_features": adt_features,
            "n_rna_genes_offered": len(rna_features),
            "composite_params": {
                "N": args.max_cells_per_droplet,
                "p": args.singlet_prior,
                "lr_adt": args.lr_adt,
                "lr_rna": args.lr_rna,
                "tolerance": args.tolerance,
            },
            "rna_source": args.rna_source,
            "ambient_rna": ("removed (CellBender)" if args.rna_source == "cellbender"
                            else "retained (CellRanger raw)"),
            "ambient": ambient_meta,
        }, fh, indent=2)

    print("\n" + "=" * 72)
    print("doublet rate by method")
    print(rates_df.to_string(index=False))
    if not bench_df.empty:
        print("\nagreement with reference calls")
        print(bench_df.to_string(index=False))
    print("=" * 72)
    print(f"\ntables  -> {tables_dir}")
    print(f"figures -> {figures_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
