#velocyto run10x /researchers/nenad.bartonicek/projects/dane_scRNA/scripts/dane_frozen /johnstone_lab/reference/indices/mm39/refdata-gex-GRCm39-2024-A/genes/genes.gtf.gz


import scanpy as sc
import anndata
from scipy import io
from scipy.sparse import coo_matrix, csr_matrix
import numpy as np
import os
import pandas as pd
import scvelo as scv
import cellrank as cr
import pandas as pd
import anndata as ad

# load sparse matrix:
X = io.mmread("counts.mtx")

# create anndata object
adata = anndata.AnnData(
    X=X.transpose().tocsr()
)

# load cell metadata:
cell_meta = pd.read_csv("metadata.csv")

# load gene names:
with open("gene_names.csv", 'r') as f:
    gene_names = f.read().splitlines()

# set anndata observations and index obs by barcodes, var by gene names
adata.obs = cell_meta
adata.obs.index = adata.obs['barcode']
adata.var.index = gene_names

# load dimensional reduction:
pca = pd.read_csv("pca.csv")
pca.index = adata.obs.index

# set pca and umap
adata.obsm['X_pca'] = pca.to_numpy()
adata.obsm['X_umap'] = np.vstack((adata.obs['UMAP_1'].to_numpy(), adata.obs['UMAP_2'].to_numpy())).T

# plot a UMAP colored by sampleID to test:
sc.pl.umap(adata, color=['celltype'],frameon=False, save=True)

# save dataset as anndata format
adata.write('my_data.h5ad')

# reload dataset
adata = sc.read_h5ad('my_data.h5ad')

ldata1 = scv.read('dane_frozen_redo.loom', cache=True)

barcodes = [bc.split(':')[1] for bc in ldata1.obs.index.tolist()]
barcodes = [bc[0:len(bc)-1] + '_10' for bc in barcodes]
ldata1.obs.index = barcodes
ldata1.var_names_make_unique()
ldata = ldata1

adata = scv.utils.merge(adata, ldata)
sc.pl.umap(adata, color='celltype',frameon=False, legend_loc='on data', title='', save='_celltypes.pdf')

scv.pl.proportions(adata, groupby='celltype')
scv.pp.filter_and_normalize(adata)
scv.pp.moments(adata)

scv.tl.velocity(adata, mode='stochastic')
scv.tl.velocity_graph(adata)

scv.pl.velocity_embedding(adata, basis='umap', frameon=False, save='embedding.pdf')

scv.pl.velocity_embedding_grid(adata, basis='umap', color='celltype', save='embedding_grid.pdf', title='', scale=0.25)


scv.pl.velocity(adata, var_names=['Tcf7'], color='celltype', save='Tcf7.pdf')
scv.pl.velocity(adata, var_names=['Gzmb'], color='celltype', save='Gzmb.pdf')
scv.pl.velocity(adata, var_names=['Slamf6'], color='celltype', save='Slamf6.pdf')
scv.pl.velocity(adata, var_names=['Sell'], color='celltype', save='Sell.pdf')





























