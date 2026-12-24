#!/usr/bin/env python
"""Tabula Sapiens v2: per gene x organ x cell type RNA summaries from CELLxGENE Census.

Reads only the genes of script 61's table (plus a few reference genes) for the
Tabula Sapiens v2 "All Cells" dataset, 10x cells only, and writes compact
summaries for the candidate explorer (script 61.1.1):

  units.tsv            organ (tissue_general) x cell type: n cells, n donors
  genes_matched.tsv    requested genes found / not found in Census; a symbol
                       with several Census ids (X/Y pseudoautosomal genes, e.g.
                       IL3RA, CD99) is queried under every id, status
                       "ambiguous_symbol"; script 61.1.1 keeps the id that
                       matches its Ensembl annotation
  ts_v2_summary.tsv.gz gene x unit rows WITH detection only (frac_detected > 0);
                       a missing row for a matched gene in a listed unit = 0 cells
                       detected (not missing data)
  run_info.json        Census version, dataset, filters, counts, timings

With --n-parts N the queried genes are split into N contiguous parts and
--part i (1..N) writes only part i, into <out-dir>/part_<i>_of_<N>/ (for a
Slurm array; script 61.1.1 checks all N parts are present and combines them).

Expression unit: log1p(counts / cell library x 1e4), Seurat's LogNormalize, with
the cell library = Census `raw_sum` (all genes). Detected = >= 1 count.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import cellxgene_census

# Tabula Sapiens v2 "All Cells" (CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5)
TS_DATASET = "53d208b0-2cfd-4366-9866-c3c6114081bc"
# 10x assays only: Smart-seq2/3 detect genes at a different depth, so mixing them
# would change what "fraction of cells detected" means.
ASSAYS_10X = ["10x 3' v3", "10x 5' v2"]
# Reference genes for validation, kept even if not in script 61's table.
EXTRA_GENES = ["CD33", "ERBB2", "ALB", "MYH7", "GFAP", "CD34", "PTPRC"]
OBS_COLS = ["cell_type", "tissue_general", "donor_id", "assay", "raw_sum"]


# Command line: everything that changes the result is an explicit argument, and
# the Census version has no default so the release is always pinned.
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--census-version", required=True, help="pinned Census release, e.g. an LTS date")
    p.add_argument("--genes-csv", required=True, help="script 61 table (column 'gene' = symbols)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--chunk", type=int, default=500, help="genes per Census query")
    p.add_argument("--min-cells", type=int, default=20, help="keep units with at least this many 10x cells")
    p.add_argument("--max-genes", type=int, default=0, help="test run: first N genes only (0 = all)")
    p.add_argument("--n-parts", type=int, default=1, help="split the genes into this many parts")
    p.add_argument("--part", type=int, default=1, help="which part to run (1..n-parts)")
    return p.parse_args()


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# Median per unit of one gene's log-normalised values, zeros included, from the
# non-zero values only: with z zeros among n cells, the k-th smallest value is 0
# for k < z, else the (k - z)-th smallest non-zero value.
def unit_medians(unit_of_nz, vals, n_units, n_cells):
    med = np.zeros(n_units)
    if vals.size == 0:
        return med
    order = np.lexsort((vals, unit_of_nz))
    u_sorted, v_sorted = unit_of_nz[order], vals[order]
    starts = np.searchsorted(u_sorted, np.arange(n_units), side="left")
    ends = np.searchsorted(u_sorted, np.arange(n_units), side="right")
    for u in np.nonzero(ends - starts)[0]:
        n, nz = n_cells[u], ends[u] - starts[u]
        z = n - nz
        v = v_sorted[starts[u]:ends[u]]

        def kth(k):
            return 0.0 if k < z else v[k - z]

        med[u] = kth(n // 2) if n % 2 else 0.5 * (kth(n // 2 - 1) + kth(n // 2))
    return med


def main():
    a = parse_args()
    if not 1 <= a.part <= a.n_parts:
        sys.exit(f"--part must be in 1..{a.n_parts}")
    out = Path(a.out_dir)
    if a.n_parts > 1:
        out = out / f"part_{a.part:02d}_of_{a.n_parts:02d}"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # Requested genes: script 61's symbols plus the reference genes.
    req = pd.read_csv(a.genes_csv, usecols=["gene"])["gene"].astype(str).tolist()
    req = list(dict.fromkeys(req + EXTRA_GENES))
    if a.max_genes:
        req = req[: a.max_genes] + [g for g in EXTRA_GENES if g not in req[: a.max_genes]]
    log(f"{len(req)} genes requested")

    obs_filter = f"dataset_id == '{TS_DATASET}' and assay in {json.dumps(ASSAYS_10X)}"
    with cellxgene_census.open_soma(census_version=a.census_version) as census:
        hs = census["census_data"]["homo_sapiens"]

        # Gene matching on the symbol (feature_name); Census also gives the
        # Ensembl id, which script 61.1.1 uses to check the match. A symbol
        # with several ids keeps one row per id (all queried).
        var = hs.ms["RNA"].var.read(column_names=["feature_id", "feature_name"]).concat().to_pandas()
        var = var[var["feature_name"].isin(req)]
        dup = var["feature_name"].duplicated(keep=False)
        matched = pd.DataFrame({"gene": req}).merge(var, left_on="gene", right_on="feature_name", how="left").drop(columns="feature_name")
        matched["status"] = np.where(matched["feature_id"].isna(), "not_in_census",
                                     np.where(matched["gene"].isin(var.loc[dup, "feature_name"]), "ambiguous_symbol", "matched"))
        # Ids to query, in request order, split into the parts; this part's
        # genes only in its genes_matched.tsv (+ the not-found ones in part 1).
        ids = matched.loc[matched["status"] != "not_in_census", "feature_id"].tolist()
        ids = [x.tolist() for x in np.array_split(np.array(ids, dtype=object), a.n_parts)][a.part - 1]
        mine = matched["feature_id"].isin(ids) | ((matched["status"] == "not_in_census") & (a.part == 1))
        matched[mine].to_csv(out / "genes_matched.tsv", sep="\t", index=False)
        genes = ids
        log(f"part {a.part}/{a.n_parts}: {len(genes)} Census ids to query; overall {sum(matched.status == 'matched')} matched, "
            f"{sum(matched.status == 'not_in_census')} not in Census, {matched.loc[matched.status == 'ambiguous_symbol', 'gene'].nunique()} ambiguous symbols")

        # Cells: TS v2, 10x only. Units = organ (tissue_general) x cell type,
        # kept with >= min_cells cells.
        obs = hs.obs.read(value_filter=obs_filter, column_names=["soma_joinid"] + OBS_COLS).concat().to_pandas()
        if obs.empty:
            sys.exit(f"No 10x cells for dataset {TS_DATASET} in Census {a.census_version}")
        obs["unit"] = obs["tissue_general"].astype(str) + "||" + obs["cell_type"].astype(str)
        uc = obs.groupby("unit").agg(organ=("tissue_general", "first"), cell_type=("cell_type", "first"),
                                     n_cells=("unit", "size"), n_donors=("donor_id", "nunique")).reset_index()
        uc = uc[uc["n_cells"] >= a.min_cells].reset_index(drop=True)
        uc.to_csv(out / "units.tsv", sep="\t", index=False)
        log(f"{len(obs):,} 10x cells; {len(uc)} units with >= {a.min_cells} cells ({uc.n_cells.sum():,} cells)")

        # Cells of the kept units only, with their unit index and library size.
        obs = obs[obs["unit"].isin(uc["unit"])].reset_index(drop=True)
        uidx = pd.Categorical(obs["unit"], categories=uc["unit"]).codes.astype(np.int64)
        lib = obs["raw_sum"].to_numpy(dtype=np.float64)
        if np.any(lib <= 0):
            sys.exit("Cells with raw_sum <= 0; cannot normalise")
        n_units, n_cells_u = len(uc), uc["n_cells"].to_numpy()
        K = sp.csr_matrix((np.ones(len(obs)), (np.arange(len(obs)), uidx)), shape=(len(obs), n_units))
        joinids = obs["soma_joinid"].to_numpy()

        # Genes in chunks: raw counts of the kept cells, then per unit the cells
        # detected, mean and median log-normalised expression. Only rows with
        # detection are written.
        part = out / "ts_v2_summary.tsv.gz.partial"
        first = True
        for s in range(0, len(genes), a.chunk):
            chunk = genes[s: s + a.chunk]
            ad = cellxgene_census.get_anndata(census, organism="Homo sapiens", measurement_name="RNA", X_name="raw",
                                              obs_value_filter=obs_filter, var_value_filter=f"feature_id in {json.dumps(chunk)}",
                                              obs_column_names=["soma_joinid"])
            # The query returns every TS 10x cell, in its own order: keep the
            # cells of the kept units, in obs order.
            pos = pd.Index(ad.obs["soma_joinid"].to_numpy()).get_indexer(joinids)
            if np.any(pos < 0):
                sys.exit("Census returned a different cell set than requested")
            X = sp.csc_matrix(ad.X)[pos, :]
            fid = ad.var["feature_id"].to_numpy(); fname = ad.var["feature_name"].to_numpy()
            L = X.tocsr(copy=True).astype(np.float64)
            L.data = np.log1p(L.data / np.repeat(lib, np.diff(L.indptr)) * 1e4)
            L = L.tocsc()
            det = np.asarray((K.T @ (X > 0).astype(np.float64)).todense())       # units x genes
            mean = np.asarray((K.T @ L).todense()) / n_cells_u[:, None]
            rows = []
            for j in range(X.shape[1]):
                nz = slice(L.indptr[j], L.indptr[j + 1])
                med = unit_medians(uidx[L.indices[nz]], L.data[nz], n_units, n_cells_u)
                keep = np.nonzero(det[:, j] > 0)[0]
                rows.append(pd.DataFrame({"gene": fname[j], "feature_id": fid[j], "unit": uc["unit"].to_numpy()[keep],
                                          "n_detected": det[keep, j].astype(np.int64),
                                          "frac_detected": np.round(det[keep, j] / n_cells_u[keep], 5),
                                          "mean_lognorm": np.round(mean[keep, j], 5), "median_lognorm": np.round(med[keep], 5)}))
            df = pd.concat(rows, ignore_index=True)
            df.to_csv(part, sep="\t", index=False, header=first, mode="w" if first else "a", compression="gzip")
            first = False
            log(f"genes {s + 1}-{s + len(chunk)} of {len(genes)}: {len(df):,} rows")

    # Appended gzip members form one valid gzip file; rename only when complete.
    part.rename(out / "ts_v2_summary.tsv.gz")
    info = {"census_version": a.census_version, "dataset_id": TS_DATASET, "assays": ASSAYS_10X,
            "part": a.part, "n_parts": a.n_parts, "ids_queried": len(genes),
            "min_cells": a.min_cells, "n_cells": int(len(obs)), "n_units": int(n_units),
            "genes_requested": len(req), "max_genes": a.max_genes,
            "unit": "log1p(counts / raw_sum x 1e4); detected = >= 1 count",
            "cellxgene_census": cellxgene_census.__version__, "minutes": round((time.time() - t0) / 60, 1)}
    (out / "run_info.json").write_text(json.dumps(info, indent=2))
    log(f"done in {info['minutes']} min")


if __name__ == "__main__":
    main()
