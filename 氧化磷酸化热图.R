# 加载必要的包
library(readxl)
library(dplyr)
library(pheatmap)
# 1. 读取第一个表格（基因ID列表）
gene_list <- read_excel("D:/读研/数据处理/genelist.xlsx", col_names = TRUE) %>% pull(2)  # 提取第一列作为向量

# 2. 读取第二个表格（转录组数据）
expression_data <- read_excel("D:/读研/数据处理/gene_exp.diff_guo.reformat.anno3.xlsx") %>% select(1:22) %>% rename(GeneID = 1)
#expression_data <- read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx")  %>% rename(GeneID = 1)
# 3. 筛选表达数据，只保留基因列表中的基因
filtered_data <- expression_data %>%
  filter(GeneID %in% gene_list)
dt_filtered_data <- as.data.frame(filtered_data)
rownames(dt_filtered_data) <- dt_filtered_data[,1] 
dt_filtered_data <- dt_filtered_data[,-1]
expr_matrix <- as.matrix(dt_filtered_data)
mode(expr_matrix) <- "numeric"  # 强制转换为数值型


pheatmap(expr_matrix,
         cluster_rows = FALSE,  # 不聚类基因
         cluster_cols = FALSE,  # 不聚类样本
         scale = "row",         # 按基因标准化（可选）
         color = colorRampPalette(c("blue", "white", "red"))(100),
         show_rownames = FALSE,  # 基因太多时不显示名称
         show_colnames = TRUE,   # 显示样本名称
         main = "群散氧化磷酸化",
         fontsize_col = 8)      # 调整样本名字体大小

