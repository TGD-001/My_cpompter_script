library(Seurat)
library(dplyr)
library(Matrix)


seurat_obj <- readRDS("./R/R_02_Integration/integration_SCT_CCA.rds")
target_cells <- subset(seurat_obj, idents = c("NMJ"))
Idents(target_cells)<- target_cells$group
av.exp<- AverageExpression(target_cells)$SCT


marker <- read.table("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/all_markers.xls",header=TRUE)
marker_NMJ <- marker[marker$cluster == "NMJ", ]
marker_NMJ_sort <- marker_NMJ[order(-marker_NMJ$avg_log2FC), ]

# 转换表达矩阵
exp_df <- as.data.frame(as.matrix(av.exp)) %>%
  tibble::rownames_to_column("gene") # 行名转gene列

# 左连接，全程保持marker原有顺序、排序
marker_final <- marker_NMJ_sort %>%
  left_join(exp_df, by = "gene")