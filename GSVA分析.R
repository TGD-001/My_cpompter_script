library(GSVA)
library(GSEABase) # 用于处理基因集
library(readxl)
library(tibble)
library(dplyr)
library(pheatmap)
library(limma)
library(tidyr)
library(ggplot2)
#读取表达矩阵
data <- read_excel("C:/Users/唐国栋/Desktop/gene_exp_bulk_1and2.xlsx")
# 将数据转换为矩阵并设置行名
expr_matrix <- as.matrix(data[, -1])  # 排除第一列（基因名）
rownames(expr_matrix) <- data[[1]]    # 设置第一列为行名
# 确保数据类型为数值型
gene_names <- rownames(expr_matrix)   # 保存基因名（行名）
sample_names <- colnames(expr_matrix) # 保存样本名（列名）
expr_matrix_numeric <- apply(expr_matrix, 2, as.numeric)
rownames(expr_matrix_numeric) <- gene_names   # 恢复基因行名
colnames(expr_matrix_numeric) <- sample_names # 恢复样本列名
expr_matrix <- expr_matrix_numeric
expr_matrix_log <- log2(expr_matrix + 1)
#加载基因集
gene_list <- read_excel("C:/Users/唐国栋/Desktop/OXPHOS_genelist.xlsx", col_names = FALSE) %>% pull(2)
geneSets <- list(oxphos_genes = gene_list)

gsvapar <- gsvaParam(expr_matrix_log, geneSets)
gsva_results <- gsva(gsvapar)
oxph<-as.data.frame(gsva_results)
#画图
gsva_long <- oxph %>% 
  tibble::rownames_to_column("gene_set") %>%  # 将行名转为一列
  pivot_longer(-gene_set, names_to = "sample", values_to = "gsva_score")
ggplot(gsva_long, aes(x = sample, y = gsva_score)) +
  geom_bar(stat = "identity", fill = "steelblue") +  # 柱状图，stat="identity" 表示用原始值
  labs(x = "Sample", y = "GSVA Score", title = "GSVA Score of oxphos_genes Across Samples") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # 调整 x 轴标签角度，避免重叠
