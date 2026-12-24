#!/usr/bin/env python3
# 29c.scvelo.py
# RNA velocity analysis per donor for AML (human GRCh38).
# Prerequisites: run 29a (velocyto) and 29b (export) first.
# Usage: python 29c.scvelo.py --sample LK2-GEX --donor APOP576-TP53

import os
import argparse
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scvelo as scv
from scipy import io

parser = argparse.ArgumentParser()
parser.add_argument("--sample", required=True, help="GEX sample name, e.g. LK2-GEX")
parser.add_argument("--donor", required=True, help="Donor/sample_name, e.g. APOP576-TP53")
args = parser.parse_args()

NF_RESULTS = "/scratch/users/nbartonicek/projects/amgen/results_nf/260528_VH01624_464_222K7VKNX"
SAMPLE     = args.sample
DONOR      = args.donor
VEL_BASE   = os.path.join("/scratch/users/nbartonicek/projects/amgen/results/velocity", SAMPLE)
DONOR_DIR  = os.path.join(VEL_BASE, DONOR)
FIG_DIR    = os.path.join(DONOR_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Loom lives at the sample level (one BAM = one loom)
_loom_candidates = [f for f in os.listdir(VEL_BASE) if f.endswith(".loom")]
assert len(_loom_candidates) == 1, f"Expected 1 loom in {VEL_BASE}, found: {_loom_candidates}"
LOOM = os.path.join(VEL_BASE, _loom_candidates[0])

print(f"Running scVelo for sample: {SAMPLE}, donor: {DONOR}")

scv.settings.figdir = FIG_DIR
scv.settings.set_figure_params(dpi=120, frameon=False)

# ── 1. Build AnnData from per-donor exported counts ─────────────────────────
X     = io.mmread(os.path.join(DONOR_DIR, "counts.mtx")).T.tocsr()
meta  = pd.read_csv(os.path.join(DONOR_DIR, "metadata.csv"), index_col="barcode")
genes = pd.read_csv(os.path.join(DONOR_DIR, "gene_names.csv"), header=None)[0].tolist()

adata = ad.AnnData(X=X, obs=meta, var=pd.DataFrame(index=genes))

adata.obsm["X_umap"] = adata.obs[["UMAP1_projected", "UMAP2_projected"]].to_numpy()
adata.obs.drop(columns=["UMAP1_projected", "UMAP2_projected"], inplace=True)

print(f"Cells: {adata.n_obs}, Genes: {adata.n_vars}")

# ── 2. Merge with velocyto loom (spliced / unspliced counts) ────────────────
ldata = ad.read_loom(LOOM, sparse=True, cleanup=True)

# Velocyto barcodes: <sample>:<barcode>x — strip to match pipeline barcodes
ldata.obs.index = [bc.split(":")[1].rstrip("x") + "-1" for bc in ldata.obs.index]
ldata.var_names_make_unique()

# Subset loom to this donor's barcodes before merging
donor_bcs = set(adata.obs.index)
ldata = ldata[[bc for bc in ldata.obs.index if bc in donor_bcs]]

adata = scv.utils.merge(adata, ldata)
print(f"After loom merge: {adata.n_obs} cells")

# ── 3. Pre-processing ────────────────────────────────────────────────────────
scv.pp.filter_and_normalize(adata, min_shared_counts=20)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)

# ── 3b. MURK gene detection and exclusion (Barile et al. 2021) ──────────────
# Erythroid velocity is reversed by genes with a step-change in transcription
# rate (e.g. hemoglobins) that violate scVelo's constant-kinetics assumption.
# Detect these per-donor: fit unspliced~spliced slope per erythroid cluster,
# exclude genes where slope in late erythroid >> slope in early erythroid.

from scipy import stats as _stats

ERYTHROID_KEYWORDS = ["erythroid", "ery", "erythroblast", "erythrocyte"]

def _is_erythroid(label):
    l = str(label).lower()
    return any(k in l for k in ERYTHROID_KEYWORDS)

cell_type_col = "predicted_CellType_Broad"
murk_genes = set()

if cell_type_col in adata.obs.columns:
    all_types = sorted(adata.obs[cell_type_col].dropna().unique())
    print(f"All cell types in this donor: {all_types}")
    ery_mask = adata.obs[cell_type_col].apply(_is_erythroid)
    ery_types = sorted(adata.obs.loc[ery_mask, cell_type_col].unique())
    print(f"Erythroid populations found: {ery_types}")

    if len(ery_types) >= 2:
        spliced_mat   = adata.layers["Ms"]   # moments-smoothed spliced
        unspliced_mat = adata.layers["Mu"]   # moments-smoothed unspliced
        genes = adata.var_names.tolist()

        # Compute per-population unspliced/spliced slope for each gene
        slopes = {}
        for pop in ery_types:
            mask = (adata.obs[cell_type_col] == pop).values
            s = np.asarray(spliced_mat[mask].mean(axis=0)).flatten()
            u = np.asarray(unspliced_mat[mask].mean(axis=0)).flatten()
            slope = np.where(s > 0, u / s, 0.0)
            slopes[pop] = slope

        # Flag genes where slope in last population >> slope in second-to-last
        early_pop = ery_types[-2]
        late_pop  = ery_types[-1]
        slope_early = slopes[early_pop]
        slope_late  = slopes[late_pop]

        # Per-gene one-sided t-test approximation using mean ± se across cells
        for i, gene in enumerate(genes):
            mask_early = (adata.obs[cell_type_col] == early_pop).values
            mask_late  = (adata.obs[cell_type_col] == late_pop).values
            s_e = np.asarray(spliced_mat[mask_early, i]).flatten()
            u_e = np.asarray(unspliced_mat[mask_early, i]).flatten()
            s_l = np.asarray(spliced_mat[mask_late,  i]).flatten()
            u_l = np.asarray(unspliced_mat[mask_late,  i]).flatten()
            ratio_e = np.where(s_e > 0, u_e / s_e, 0.0)
            ratio_l = np.where(s_l > 0, u_l / s_l, 0.0)
            if ratio_l.std() > 0 and ratio_e.std() > 0:
                t, p = _stats.ttest_ind(ratio_l, ratio_e, alternative="greater")
                mean_s_late = s_l.mean()
                mean_s_early = s_e.mean()
                # MURK: slope significantly higher in late ery AND expression higher in late
                if p < 0.05 and slope_late[i] > 0 and mean_s_late > mean_s_early:
                    murk_genes.add(gene)

        print(f"MURK genes detected (excluded from velocity): {len(murk_genes)}")
        if murk_genes:
            murk_list = sorted(murk_genes)
            pd.Series(murk_list).to_csv(os.path.join(DONOR_DIR, "murk_genes.csv"), index=False, header=False)
            print("Examples:", murk_list[:10])
    else:
        print("Only one erythroid population — skipping MURK detection")
else:
    print(f"Column '{cell_type_col}' not found — skipping MURK detection")

# Restrict velocity to non-MURK genes
velocity_genes_mask = ~adata.var_names.isin(murk_genes)
print(f"Genes used for velocity: {velocity_genes_mask.sum()} / {len(velocity_genes_mask)}")

# ── 4. Velocity (dynamical model) ────────────────────────────────────────────
var_names_velocity = adata.var_names[velocity_genes_mask].tolist()
adata.var["velocity_genes"] = velocity_genes_mask
scv.tl.recover_dynamics(adata, var_names=var_names_velocity, n_jobs=4)
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)

# ── 5. Velocity confidence & latent time ────────────────────────────────────
scv.tl.velocity_confidence(adata)
scv.tl.latent_time(adata)

# ── 6. Plots ─────────────────────────────────────────────────────────────────
color_by = ["predicted_CellType_Broad", "numbat_compartment",
            "copykat_call", "latent_time", "velocity_confidence"]

for c in color_by:
    if c not in adata.obs.columns:
        continue
    sc.pl.umap(adata, color=c, legend_loc="on data", title=f"{DONOR} — {c}",
               save=f"_{DONOR}_{c}.pdf", show=False)

scv.pl.velocity_embedding_stream(
    adata, basis="umap", color="predicted_CellType_Broad",
    legend_loc="right margin", title=f"{DONOR} — RNA velocity",
    save=f"_{DONOR}_velocity_stream.pdf"
)

scv.pl.velocity_embedding_grid(
    adata, basis="umap", color="predicted_CellType_Broad",
    scale=0.3, title=f"{DONOR} — RNA velocity grid",
    save=f"_{DONOR}_velocity_grid.pdf"
)

scv.pl.scatter(
    adata, color="latent_time", color_map="gnuplot",
    size=80, title=f"{DONOR} — Latent time",
    save=f"_{DONOR}_latent_time.pdf"
)

# ── 7. Top velocity genes ────────────────────────────────────────────────────
scv.tl.rank_velocity_genes(adata, groupby="predicted_CellType_Broad", min_corr=0.3)
top_genes = pd.DataFrame(adata.uns["rank_velocity_genes"]["names"]).head(5)
print("Top velocity genes per cell type:")
print(top_genes)
top_genes.to_csv(os.path.join(DONOR_DIR, "top_velocity_genes.csv"))

# ── 8. Save ──────────────────────────────────────────────────────────────────
adata.write(os.path.join(DONOR_DIR, f"{DONOR}_velocity.h5ad"))
print(f"Done. Results in {DONOR_DIR}")
