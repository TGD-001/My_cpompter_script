library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(tidyverse)
library(ggplot2)
library(readxl)

FM_filtered<-readRDS("./FM_filtered.rds")

features <- read_excel("C:/Users/唐国栋/Desktop/markergene.xlsx", col_names = TRUE) %>% pull(1)
new_gene_names <- read_excel("C:/Users/唐国栋/Desktop/markergene.xlsx", col_names = TRUE) %>% pull(2)

gene_name_map <- setNames(new_gene_names, features)
#点图
DotPlot(FM_filtered, features = features, cols = c("white", "red")) +scale_x_discrete(labels = gene_name_map[features])+ coord_flip() + RotatedAxis()

#umap图
p <- plot_with_gene_names(FM_filtered, features[1:10], gene_name_map)
print(p)

#小提琴图
p<- plot_vln(FM_filtered, features[1:8], gene_name_map)
print(p)


# 批量小提琴图函数
plot_vln <- function(seurat_obj, feature_ids, gene_map) {
  # 输入验证
  if (length(feature_ids) == 0) {
    stop("错误：feature_ids不能为空")
  }
  
  # 绘制基础图形
  p <- VlnPlot(FM_filtered, features = feature_ids)
  
  # 安全地访问子图（使用实际数量）
  plot_count <- length(p$patches$plots)
  feature_count <- length(feature_ids)
  
  if (plot_count != feature_count) {
    warning("图形数量(", plot_count, ")与特征数量(", feature_count, ")不匹配")
  }
  
  # 安全循环（不超过实际图形数）
  for (i in seq_len(min(plot_count, feature_count))) {
    if (i <= length(p$patches$plots) && 
        feature_ids[i] %in% names(gene_map)) {
      p$patches$plots[[i]]$labels$title <- gene_map[feature_ids[i]]
    }
  }
  
  return(p)
}


# 批量umap图函数
plot_with_gene_names <- function(seurat_obj, feature_ids, gene_map) {
  # 输入验证
  if (length(feature_ids) == 0) {
    stop("错误：feature_ids不能为空")
  }
  
  # 绘制基础图形
  p <- FeaturePlot(seurat_obj, features = feature_ids)
  
  # 安全地访问子图（使用实际数量）
  plot_count <- length(p$patches$plots)
  feature_count <- length(feature_ids)
  
  if (plot_count != feature_count) {
    warning("图形数量(", plot_count, ")与特征数量(", feature_count, ")不匹配")
  }
  
  # 安全循环（不超过实际图形数）
  for (i in seq_len(min(plot_count, feature_count))) {
    if (i <= length(p$patches$plots) && 
        feature_ids[i] %in% names(gene_map)) {
      p$patches$plots[[i]]$labels$title <- gene_map[feature_ids[i]]
    }
  }
  
  return(p)
}


