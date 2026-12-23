library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(tidyverse)
library(ggplot2)
library(readxl)
data.file <- "D:/读研/超算传递/output_filtered_seurat.h5"
data.data <- Read10X_h5(filename = data.file, use.names = TRUE)
FM <- CreateSeuratObject(counts = data.data, project = "pbmc3k", min.cells = 3, min.features = 200)
FM[["percent.mt"]] <- PercentageFeatureSet(FM, pattern = "^MT-")
# 使用小提琴图可视化QC指标
VlnPlot(FM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
# FeatureScatter是一种典型的可视化特征与特征之间关系的方法
plot1 <- FeatureScatter(FM, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(FM, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1+plot2
#过滤质控
FM <- subset(FM, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 1)

#数据标准化
FM <- NormalizeData(FM, normalization.method = "LogNormalize", scale.factor = 10000)
#查看标准化前后数据
#head(FM[["RNA"]]@layers$counts[1:6, 1:25])
#head(FM[["RNA"]]@layers$data[1:6, 1:25])
# FindVariableFeatures鉴定高可变基因
FM <- FindVariableFeatures(FM, selection.method = "vst", nfeatures = 2000)
# 鉴定10个最高变的基因
top10 <- head(VariableFeatures(FM), 10)
# 绘制高可变基因的火山图
plot1 <- VariableFeaturePlot(FM)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 
plot2
#数据缩放，为PCA做准备
# 将Seurat对象的行名（所有基因）抓取出来
all.genes <- rownames(FM)
# 以基因为单位对矩阵数据进行缩放
FM <- ScaleData(FM, features = all.genes)
#PCA分析
FM <- RunPCA(FM, features = VariableFeatures(FM))
print(FM[["pca"]], dims = 1:5, nfeatures = 5)
# 绘制前两个主成分，降维方式采用pca方法。
VizDimLoadings(FM, dims = 1:2, reduction = "pca") # 没啥用其实
DimPlot(FM, reduction = "pca") # 也没啥用，但是分析基本都会展示一下
DimHeatmap(FM, dims = 1:3, cells = 500, balanced = TRUE) # 也没啥用
ElbowPlot(FM)#肘形图，用来判断各主成分的重要性
#细胞聚类
FM <- FindNeighbors(FM, dims = 1:20)
FM <- FindClusters(FM, resolution = 2.0)
#umap降维
FM <- RunUMAP(FM, dims = 1:20)
DimPlot(FM, reduction = "umap")
# 咱再试试tSNE
FM <- RunTSNE(FM, dims = 1:15)
DimPlot(FM, reduction = "tsne")

#DoubletFinder去除双胞
## (2)pK Identification ----------------------------------------------------------
#这是一个测试最佳参数的过程，运行速度慢
sweep.res.list_FM <- paramSweep(FM, PCs = 1:30, sct = FALSE)
#head(sweep.res.list_FM)
sweep.stats_FM <- summarizeSweep(sweep.res.list_FM, GT = FALSE)
bcmvn_FM <- find.pK(sweep.stats_FM) #可以看到最佳参数的点
## 所以最佳的参数是：
mpK<-as.numeric(as.vector(bcmvn_FM$pK[which.max(bcmvn_FM$BCmetric)]))


# 基于细胞总数计算（通常5-10%）
homotypic.prop <- modelHomotypic(FM$seurat_clusters) 
# 计算总的双细胞数量（假设双细胞形成率为 7.5%）
nExp_poi <- round(0.04 *nrow(FM@meta.data)) 
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) # 计算异源双细胞数量


FM <- doubletFinder(FM, PCs = 1:20, pN = 0.25, pK = mpK,nExp = nExp_poi.adj)
# 查看双胞检测结果
doublet_table <- table(FM$DF.classifications_0.25_0.01_196)
print("双胞检测结果:")
print(doublet_table)
# 计算双胞比例
doublet_rate <- doublet_table["Doublet"] / sum(doublet_table)
print(paste("双胞比例:", round(doublet_rate * 100, 2), "%"))

FM_filtered <- subset(FM, DF.classifications_0.25_0.01_196 == "Singlet")
DimPlot(FM, reduction = "umap", group.by = "DF.classifications_0.25_0.01_196",
        cols = c("Singlet" = "blue", "Doublet" = "red"))





#计算所有簇的markers
FM.markers <- FindAllMarkers(FM_filtered, only.pos = TRUE)
FM.markers %>% group_by(cluster)#展示markers
#计算特定簇间的markers，只计算一下第2簇的markers
cluster2.markers <- FindMarkers(FM_filtered, ident.1 = 2)
#FindMarkers中的一些参数
#cluster0.markers <- FindMarkers(FM, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
#保存markers
All_markers <- FM.markers %>% group_by(cluster)
write.table(All_markers[All_markers$p_val_adj <= 0.05 & All_markers$avg_log2FC > 0.5 & All_markers$pct.1 > 0.25 & All_markers$pct.2 < 0.2,], file = "./all_markers.xls", sep = "\t", col.names = TRUE, row.names = F, quote = F)
#保存当前对象
saveRDS(FM_filtered, file = "./FM_filtered.rds")
FM_filtered<-readRDS("./FM_filtered.rds")
#基因表达可视化
#山脊图
features <- read_excel("C:/Users/唐国栋/Desktop/markergene.xlsx", col_names = TRUE) %>% pull(2)
features <- c("LG17611","LG07471","LG04354","LG07141","LG00581","LG10645","LG02138","LG15019","LG02630","LG02736","LG10941","LG17716","LG16826","LG08926","LG04418","LG03547","LG03548","LG04226","LG08102","LG03301","LG02403","LG02321","LG08594","LG01111","LG15926","LG06896","LG07315","LG10724","LG07591","LG06055")

RidgePlot(FM_filtered, features = features, ncol = 2)
#小提琴图
VlnPlot(FM_filtered, features = features, ncol = 2) 
#各markers基因在各群中表达示意图
FeaturePlot(FM_filtered, features = features) 
#点阵图
DotPlot(FM_filtered, features = features) + RotatedAxis() 
DotPlot(FM_filtered, features = features, cols = c("white", "red")) + coord_flip() + RotatedAxis()
#热图
DoHeatmap(subset(FM_filtered, downsample = 100), features = features, size = 3) 
saveRDS(FM, file = "./FM_tutorial.rds")
