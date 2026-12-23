library(Seurat)
library(ggplot2)

# 1. 剔除 NA（也就是那 1482 个被 RCTD 过滤掉的低质量点）
STO_data_clean <- subset(STO_data, !is.na(first_type))

# 2. 画图：看细胞类型的空间分布
p1 <- DimPlot(STO_data_clean, reduction = "spatial", group.by = "first_type", pt.size = 0.5)

barcodes <- colnames(RCTD@spatialRNA@counts)
weights <- RCTD@results$weights
norm_weights <- normalize_weights(weights)

p <- plot_puck_continuous(RCTD@spatialRNA,
                        barcodes,
                        norm_weights[,'Adipocyte'],
                        ylimit=c(0,0.5),
                        title='plotofDentateweights',
                        size=0.5,alpha=0.8)

p1 <- DimPlot(STO_data_clean, reduction = "spatial", group.by = "first_type", pt.size = 0.5,, split.by = "first_type", ncol = 3, raster=FALSE)
