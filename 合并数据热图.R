library(tidyverse)
library(readxl)
library(dplyr)
library(pheatmap)  
#读取固定列的数据,根据情况决定
data1 <- read_excel("C:/Users/唐国栋/Desktop/gene_exp_bulk_1and2.xlsx")
data2 <- read_excel("C:/Users/唐国栋/Desktop/gene_exp_guo.xlsx")
merged_data <- full_join(data1, data2, by = "GeneID")%>%
  column_to_rownames("GeneID")  
newmerged_data<-as.data.frame(merged_data)
keep_genes <- rowSums(newmerged_data > 1) >= 3
data_filtered <- newmerged_data[keep_genes, ]
data_filtered <- na.omit(data_filtered)  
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

