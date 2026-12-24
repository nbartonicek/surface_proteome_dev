module load samtools/1.8
conda activate scvelo

raw_data="/researchers/nenad.bartonicek/projects/dane_scRNA/scripts/dane_frozen_redo"

bam_file=$raw_data"/outs/possorted_genome_bam.bam"
out_bam=$raw_data"/outs/cellsorted_possorted_genome_bam.bam" 

#sinteractive  --time 0-6:00 -c 1 --mem 48G
samtools sort -l 7 -m 32G -t CB -O BAM -@ 1 -o $out_bam $bam_file

velocyto run10x $raw_data /johnstone_lab/reference/indices/mm39/refdata-gex-GRCm39-2024-A/genes/genes.gtf


import scvelo as scv

scv.set_figure_params()

raw_data="/researchers/nenad.bartonicek/projects/dane_scRNA/scripts/dane_frozen_redo/outs/filtered_feature_bc_matrix"
filename_loom="/researchers/nenad.bartonicek/projects/dane_scRNA/scripts/dane_frozen_redo/velocyto/dane_frozen_redo.loom"

adata = scv.read(raw_data, cache=True)
ldata = scv.read(filename.loom, cache=True)
adata = scv.utils.merge(adata, ldata)
adata = scv.datasets.pancreas()

scv.pp.filter_and_normalize(adata, **params)
scv.pp.moments(adata, **params)
scv.tl.velocity(adata, mode='stochastic', **params)

scv.pl.velocity(adata, var_names=['gene_A', 'gene_B'], **params)
scv.pl.velocity_graph(adata, **params)