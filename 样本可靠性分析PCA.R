library(tidyverse)
library(readxl)
#读取固定列的数据,根据情况决定
data <- read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx") %>% select(1,58:93)%>%
  column_to_rownames("GeneID")  # 第一列"LG00002"等基因名设为行名
# 保留在至少3个样本中表达量>0的基因
keep_genes <- rowSums(data > 0) >= 3
data_filtered <- data[keep_genes, ]
numeric_data <- apply(data_filtered, 2, function(x) as.numeric(as.character(x)))
log_data <- log2(numeric_data + 1)
pca_input <- t(log_data)  # PCA要求行=样本，列=变量（基因）
pca_result <- prcomp(pca_input, scale. = TRUE, center = TRUE)  # scale.=TRUE对基因进行标准化
summary(pca_result) #查看主成分贡献率

#可视化
library(ggrepel)
pca_df <- as.data.frame(pca_result$x[, 1:2])
#添加分组标签
pca_df$Group <- case_when(
  grepl("G14", rownames(pca_df)) ~ "G14",
  grepl("G21", rownames(pca_df)) ~ "G21",
  grepl("G28", rownames(pca_df)) ~ "G28",
  grepl("S14", rownames(pca_df)) ~ "S14",
  grepl("S21", rownames(pca_df)) ~ "S21",
  grepl("S28", rownames(pca_df)) ~ "S28",
  grepl("S42", rownames(pca_df)) ~ "S42",
  TRUE ~ "Other"  # 兜底分类（可选）
)

ggplot(pca_df, aes(x = PC1, y = PC2, color = Group,label = rownames(pca_df))) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = 50) +  # 避免标签重叠
  labs(title = "PCA with Sample Labels") +
  theme_bw()

