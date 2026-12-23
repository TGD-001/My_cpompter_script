#蝗虫提取细胞、转换为h5ad


library(Seurat)
library(ggplot2)
library(dplyr)

seurat_obj <- readRDS("./R/R_01_GS_combin/G&S_integration_annotation.rds")
celltype_set <- c("Myocyte","Myocyte_Act88F+","MTJ","NMJ","Adipocyte","Glial","Plasma")
sub_cells <- subset(seurat_obj, subset = new_celltype %in% celltype_set)
set.seed(123)

# 1. 拆分每个细胞类型的barcode列表
cell_list <- split(colnames(sub_cells), sub_cells$new_celltype)

# 2. 遍历分组抽样
keep_barcodes <- c()
for (ct in names(cell_list)) {
  bc <- cell_list[[ct]]
  if (length(bc) > 1000) {
    # 超过1000，随机抽1000
    samp_bc <- sample(bc, size = 1000, replace = FALSE)
  } else {
    # 不足1000，全部保留
    samp_bc <- bc
  }
  keep_barcodes <- c(keep_barcodes, samp_bc)
}

# 3. 提取新子集
sub_samp <- sub_cells[, keep_barcodes]

# 4. 校验抽样后数量
table(sub_samp$new_celltype)

sub_samp$celltype <- NULL

sub_samp$celltype.type <- paste(sub_samp$type,sub_samp$new_celltype,sep = "_")

library(anndata)
library(Seurat)
library(reticulate)

use_condaenv("/histor/wangxh/tangguodong/miniconda3/envs/sc_python", required = TRUE)


sub_samp[["RNA"]] <- JoinLayers(sub_samp[["RNA"]])
counts_mat <- LayerData(sub_samp, assay = "RNA", layer = "counts")

ad <- AnnData(
  X = t(as.matrix(counts_mat)),                      # 细胞 x 基因
  layers = list(counts = t(as.matrix(counts_mat))), # 保留原始 counts
  obs = sub_samp@meta.data,
  var = data.frame(row.names = rownames(sub_samp[["RNA"]]))
)

ad$write_h5ad("locust_rna.h5ad")

