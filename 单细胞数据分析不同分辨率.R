library(dplyr)
library(Seurat)
library(patchwork)
library("loupeR")
# 加载测试数据集
pbmc.data <- Read10X(data.dir = "D:/读研/原始数据/testall/LVmtref/filtered_feature_bc_matrix")
# 创建Seurat对象
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
#增加线粒体信息列，方便之后质控
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
# 使用小提琴图可视化QC指标
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
# FeatureScatter是一种典型的可视化特征与特征之间关系的方法
plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1+plot2
#过滤质控
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
#数据标准化
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
#查看标准化前后数据
#head(pbmc[["RNA"]]@layers$counts[1:6, 1:25])
#head(pbmc[["RNA"]]@layers$data[1:6, 1:25])
# FindVariableFeatures鉴定高可变基因
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
# 鉴定10个最高变的基因
top10 <- head(VariableFeatures(pbmc), 10)
# 绘制高可变基因的火山图
plot1 <- VariableFeaturePlot(pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 
plot2
#数据缩放，为PCA做准备
# 将Seurat对象的行名（所有基因）抓取出来
all.genes <- rownames(pbmc)
# 以基因为单位对矩阵数据进行缩放
pbmc <- ScaleData(pbmc, features = all.genes)
#删除不需要的变异来源
pbmc <- ScaleData(pbmc, vars.to.regress = "percent.mt")
#PCA分析
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc))
print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
# 绘制前两个主成分，降维方式采用pca方法。
VizDimLoadings(pbmc, dims = 1:2, reduction = "pca") # 没啥用其实
DimPlot(pbmc, reduction = "pca") # 也没啥用，但是分析基本都会展示一下
DimHeatmap(pbmc, dims = 1:3, cells = 500, balanced = TRUE) # 也没啥用
ElbowPlot(pbmc)#肘形图，用来判断各主成分的重要性
#细胞聚类
pbmc <- FindNeighbors(pbmc, dims = 1:15)

#不同分辨率聚类
for (res in c(0.01, 0.05, 0.1, 1, 1.5, 2, 2.5, 3, 3.5, 4)) {
  pbmc <- FindClusters(
    pbmc, 
    graph.name = "RNA_snn", 
    resolution = res, 
    algorithm = 1
  )
}
#统计每个分辨率下，不同细胞聚类群（用聚类编号标识）包含的细胞数量
apply(pbmc@meta.data[,grep("RNA_snn_res",colnames(pbmc@meta.data))],2,table)
# 1. 生成 clustree 对象
p2_tree <- clustree(
  pbmc@meta.data, 
  prefix = "RNA_snn_res."
)

# 2. 开启 PDF 设备并绘图
pdf(file = "分辨率.pdf", width = 12, height = 10)
print(p2_tree)  # 显式打印绘图对象（ggplot2 绘图需用 print）
dev.off()       # 关闭 PDF 设备
p2_tree

pbmc <- FindClusters(pbmc, resolution = 0.4)
#umap降维
pbmc <- RunUMAP(pbmc, dims = 1:14)
DimPlot(pbmc, reduction = "umap")
# 咱再试试tSNE
pbmc <- RunTSNE(pbmc, dims = 1:14)
DimPlot(pbmc, reduction = "tsne")
#计算所有簇的markers
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE)
pbmc.markers %>% group_by(cluster)#展示markers
#计算特定簇间的markers，只计算一下第2簇的markers
cluster2.markers <- FindMarkers(pbmc, ident.1 = 2)
#FindMarkers中的一些参数
#cluster0.markers <- FindMarkers(pbmc, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
#保存markers
All_markers <- pbmc.markers %>% group_by(cluster)
write.table(All_markers[All_markers$p_val_adj <= 0.05,], file = "./pbmc_all_markers.xls", sep = "\t", col.names = TRUE, row.names = F, quote = F)
#保存当前对象
saveRDS(pbmc, file = "./pbmc_tutorial.rds")
#基因表达可视化
#山脊图
features <- c("LG08101", "LG08102", "LG08103", "LG09314")
features <- c("LG04393")
RidgePlot(pbmc, features = features, ncol = 1)
#小提琴图
VlnPlot(pbmc, features = features, ncol = 2) 
#各markers基因在各群中表达示意图
#FeaturePlot(pbmc, features = features) 
FeaturePlot(pbmc, features = features, cols = c("gray", "red"))
#点阵图
DotPlot(pbmc, features = features) + RotatedAxis() 
#热图
DoHeatmap(subset(pbmc, downsample = 100), features = features, size = 3) 
saveRDS(pbmc, file = "./pbmc_tutorial.rds")
