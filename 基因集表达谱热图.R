library(readxl)
library(dplyr)
library(tidyverse)
library(pheatmap)
library(tibble)

#选择保留哪些样品
sample_list <- read_excel("C:/Users/唐国栋/Desktop/样本筛选.xlsx", sheet="样本列表",col_names = TRUE) %>% pull(3) 
#选择保留哪些基因
gene_list <- read_excel("C:/Users/唐国栋/Desktop/genelist.xlsx", col_names = TRUE) %>% pull(2)
#读取表达数据并筛选
expression_data <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx"))%>% rename(GeneID = 1) %>%
  filter(GeneID %in% gene_list)
rownames(expression_data)<-expression_data[,1]
expression_data <- expression_data[,-1] 
data<-expression_data[,colnames(expression_data) %in% sample_list]


expr_matrix <- as.matrix(data)
mode(expr_matrix) <- "numeric"  # 强制转换为数值型


pheatmap(expr_matrix,
         cluster_rows = FALSE,  # 不聚类基因
         cluster_cols = FALSE,  # 不聚类样本
         scale = "row",         # 按基因标准化（可选）
         color = colorRampPalette(c("blue", "white", "red"))(100),
         show_rownames = FALSE,  # 基因太多时不显示名称
         show_colnames = TRUE,   # 显示样本名称
         main = "群散磷酸化",
         fontsize_col = 8)      # 调整样本名字体大小
