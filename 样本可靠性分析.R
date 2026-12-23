# 安装并加载必要的包
if (!require("readxl")) install.packages("readxl")
if (!require("corrplot")) install.packages("corrplot")
if (!require("pheatmap")) install.packages("pheatmap")
library(readxl)
library(corrplot)
library(pheatmap)
library(magrittr)
library(tibble)
library(tidyverse)
library(ggplot2)
library(ggrepel)
# 读取Excel文件（替换为你的文件路径）
#data <- read_excel("C:/Users/唐国栋/Desktop/gene_exp.xlsx", sheet = 1)  # 假设数据在第一个Sheet
data <- read_excel("C:/Users/唐国栋/Desktop/gene_exp.xlsx") %>% 
  column_to_rownames("Gene")
data <- log2(data + 1)  # 单独执行对数转换
# 计算Pearson相关系数（默认方法）
cor_matrix <- cor(data, method = "spearman")  # 可选 "spearman" 或 "kendall"
pheatmap(cor_matrix,
         clustering_method = "complete",  # 聚类方法
         color = colorRampPalette(c("blue", "white", "red"))(100),  # 颜色梯度
         show_rownames = TRUE, 
         show_colnames = TRUE,
         main = "Sample-Sample Correlation Heatmap")
pca_input <- t(data)  # PCA要求行=样本，列=变量（基因）
pca_result <- prcomp(pca_input, scale. = TRUE)  # scale.=TRUE对基因进行标准化
summary(pca_result)
pca_df <- as.data.frame(pca_result$x[, 1:2])
ggplot(pca_df, aes(x = PC1, y = PC2)) +
  geom_point(size = 3) +
  stat_ellipse(level = 0.95) +  # 添加95%置信椭圆
  labs(title = "PCA Plot of Transcriptome Samples",
       x = paste0("PC1 (", round(100*pca_result$sdev[1]^2/sum(pca_result$sdev^2), 1), "%)"),
       y = paste0("PC2 (", round(100*pca_result$sdev[2]^2/sum(pca_result$sdev^2), 1), "%)")) +
  theme_minimal()
ggplot(pca_df, aes(x = PC1, y = PC2, label = rownames(pca_df))) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = 20) +  # 避免标签重叠
  labs(title = "PCA with Sample Labels") +
  theme_bw()
