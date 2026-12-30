import anndata as ad
import numpy as np

infile = "../../results/AML_atlas/6e37b9b1-185c-4505-9842-8138157c1923.h5ad"
outfile = "../../results/AML_atlas_bonemarrowmap_normal_projection/aml_atlas_normal_5000_per_donor.h5ad"

adata = ad.read_h5ad(infile, backed="r")

obs = adata.obs.copy()
obs["cell_id"] = obs.index

normal = obs[obs["disease"] == "normal"].copy()

normal_small = (
    normal
    .dropna(subset=["donor_id"])
    .groupby("donor_id", group_keys=False)
    .apply(lambda x: x.sample(n=min(len(x), 5000), random_state=1))
)

idx = np.where(adata.obs_names.isin(normal_small.index))[0]

print("Selected cells:", len(idx))

adata_sub = adata[idx, :].to_memory()

# Save Ensembl IDs before replacing var_names
adata_sub.var["ensembl_id"] = adata_sub.var_names

if "gene_symbol" not in adata_sub.var.columns:
    raise ValueError("gene_symbol not found in adata_sub.var")

gene_symbols = adata_sub.var["gene_symbol"].astype(str)

bad = gene_symbols.isna() | (gene_symbols == "") | (gene_symbols == "nan") | (gene_symbols == "None")
gene_symbols[bad] = adata_sub.var_names[bad]

adata_sub.var_names = gene_symbols
adata_sub.var_names_make_unique()

print("First gene names:", adata_sub.var_names[:10].tolist())

adata_sub.write_h5ad(outfile, compression="gzip")

print("Wrote:", outfile)