library(tidyverse)
library(readxl)
library(pheatmap)  
library(dplyr)
data <- read_excel("D:/读研/数据处理/gene_exp_all_.diff.reformat.anno.xlsx") %>%select(1,58:93)%>%
  column_to_rownames("GeneID")

# 保留在至少3个样本中表达量>1的基因
keep_genes <- rowSums(data > 1) >= 3
data_filtered <- data[keep_genes, ]
numeric_data <- apply(data_filtered, 2, function(x) as.numeric(as.character(x)))
log_data <- log2(numeric_data + 1)  # 避免log(0)
# 计算Spearman相关系数矩阵（对非正态数据更稳健）
cor_matrix <- cor(log_data, method = "spearman")

# 查看部分结果
cor_matrix[1:3, 1:3]

# 从样本名称提取多分组信息
sample_groups <- data.frame(
  Group = case_when(
    str_detect(colnames(log_data), "G14") ~ "G14",
    str_detect(colnames(log_data), "G21") ~ "G21",
    str_detect(colnames(log_data), "G28") ~ "G28",
    str_detect(colnames(log_data), "S14") ~ "S14",
    str_detect(colnames(log_data), "S21") ~ "S21",
    str_detect(colnames(log_data), "S28") ~ "S28",
    str_detect(colnames(log_data), "S42") ~ "S42",
    TRUE ~ "Other"  # 兜底分类（可选）
  ),
  row.names = colnames(log_data)
)

# 检查分组结果
table(sample_groups$Group)
pheatmap(cor_matrix,
         annotation_col = sample_groups,
         show_rownames = TRUE,
         show_colnames = TRUE,
         fontsize_row = 8,
         fontsize_col = 8)

