library(Seurat)


setwd("/researchers/nenad.bartonicek/projects/dane_scRNA/scripts")

project_dir<-"/researchers/nenad.bartonicek/projects/dane_scRNA"
project_name<-"dane_frozen"
robjects_dir<-paste0(project_dir,"/Robjects/",project_name)
tables_dir<-paste0(project_dir,"/tables/",project_name)
figure_dir<-paste0(project_dir,"/figures/",project_name,"_nodemux")
system(paste0("mkdir -p ",robjects_dir))
system(paste0("mkdir -p ",figure_dir))
system(paste0("mkdir -p ",tables_dir))
########### Step 1 Initial analysis
#perform basic QC, identify naive cells

raw_dir<-paste0(project_dir,"/scripts/dane_frozen/outs/filtered_feature_bc_matrix")
from_raw<-paste0("../Robjects/seurat_object_fromRaw.Rdata")
withUmap.2<-paste0(robjects_dir,"/2.seurat_object_withUmap.Rdata")

load(withUmap.2)

# save metadata table:
sct.2$celltype<-sct.2$orig.ident
seurat_obj<-sct.2
seurat_obj$barcode <- colnames(seurat_obj)
seurat_obj$UMAP_1 <- seurat_obj@reductions$umap@cell.embeddings[,1]
seurat_obj$UMAP_2 <- seurat_obj@reductions$umap@cell.embeddings[,2]
write.csv(seurat_obj@meta.data, file='metadata.csv', quote=F, row.names=F)

# write expression counts matrix
library(Matrix)
counts_matrix <- GetAssayData(seurat_obj, assay='RNA', slot='counts')
writeMM(counts_matrix, file=paste0('counts.mtx'))

# write dimesnionality reduction matrix, in this example case pca matrix
write.csv(seurat_obj@reductions$pca@cell.embeddings, file='pca.csv', quote=F, row.names=F)

# write gene names
write.table(
  data.frame('gene'=rownames(counts_matrix)),file='gene_names.csv',
  quote=F,row.names=F,col.names=F
)
