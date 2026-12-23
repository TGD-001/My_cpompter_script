#h5ad转换为rds文件
#python部分
import scanpy as sc
import anndata as ad
adata = sc.read_h5ad('Y40218DD.bin20_1.0.h5ad')

# 1. 确认 raw 确实是 counts（可选，用于心里有底）
print(adata.raw.X.max())

clean_adata = ad.AnnData(
    X=adata.raw.X.copy(),
    obs=adata.obs.copy(),
    var=adata.raw.var.copy(),
    obsm={
        'spatial': adata.obsm['spatial'].copy(),
        'X_pca': adata.obsm['X_pca'].copy(),
        'X_umap': adata.obsm['X_umap'].copy()
    }
)
# 保存这个干净的对象，绝对不会报错
clean_adata.write_h5ad("bin20_pre_rds.h5ad")


#R部分
library(capseuratconverter)
library(Seurat)
library(tidyverse)
library(ggplot2)
library(qs)

SC_data <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/G&S_integration_annotation.qs")

h5ad2rds("/histor/wangxh/tangguodong/singlecell/data/STO_data/exp_matrix/bin20_pre_rds.h5ad")
STO_data <- readRDS("/histor/wangxh/tangguodong/singlecell/data/STO_data/exp_matrix/bin20_pre_rds.rds")

data_mat <- GetAssayData(STO_data, assay = "RNA", layer = "data")
new_rna_assay <- CreateAssay5Object(
  counts = data_mat,
  data = data_mat,
  min.cells = 0,
  min.features = 0
)
STO_data[["RNA"]] <- new_rna_assay

st_query <- SCTransform(STO_data, assay = "RNA", verbose = FALSE)

anchors <- FindTransferAnchors(
  reference = SC_data,
  query = st_query,
  normalization.method = "SCT",
  reference.reduction = "pca",
  dims = 1:30 #SC_data的PCA维度
)

predictions <- TransferData(
  anchorset = anchors,
  refdata = SC_data$new_celltype, # 参考数据中存储注释的列名
  weight.reduction = st_query[["pca"]], # 若空间数据已做PCA
  dims = 1:20  #sc_query的pca维度
)

st_query <- AddMetaData(st_query, metadata = predictions)

Idents(st_query) <- "predicted.id"

library(ggsci)
p <- DimPlot(st_query, reduction = "umap", label = FALSE, pt.size = 0.2) + scale_color_igv() # 或者 scale_color_npg(), scale_color_lancet()
ggsave("cellbin_umap.pdf", p, width = 8, height = 8)

p <- DimPlot(st_query, reduction = "spatial", label = FALSE, pt.size = 0.2) +scale_color_igv()
ggsave("cellbin_spatial.pdf", p, width = 8, height = 8)

p <- DimPlot(st_query, reduction = "spatial", label = FALSE, pt.size = 0.2, split.by = "predicted.id", ncol = 3, raster=FALSE) +scale_color_igv()
ggsave("bin20_spatial_split.pdf", p, width = 8, height = 8)

#应该在这里保存R对象
qsave(st_query, "bin20_annotation.qs", nthreads = 4)