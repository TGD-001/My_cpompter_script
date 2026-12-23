library(readxl)
library(dplyr)
library(pheatmap)
library(ggplot2)
# 1. 读取第一个表格（基因ID列表）
gene_list <- read_excel("C:/Users/唐国栋/Desktop/genelist.xlsx", col_names = FALSE) %>% pull(3)  # 提取第一列作为向量

# 2. 读取第二个表格（转录组数据）
expression_data <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx"))%>% select(1:93)%>% rename(GeneID = 1) %>% filter(GeneID %in% gene_list)


rownames(expression_data)<-expression_data[,1]
expression_data <- expression_data[,-1]  
#expression_data<-log(expression_data+1)
#提取衰老样本的数据
youth_data<-expression_data[,25:56]
avg_expression_youth <- rowMeans(youth_data)

# 初始化存储 SAG - index 的向量
youth_index <- numeric(length = ncol(expression_data))
names(youth_index) <- colnames(expression_data)

# 遍历每个样本
for (sample_col in colnames(expression_data)) {
  # 提取该样本的表达数据
  sample_expression <- expression_data[, sample_col]
  names(sample_expression) <- rownames(expression_data)
  # 计算每个核心 SAG 的相对表达水平（该样本表达量 / S5和S6平均表达量 ）
  relative_expression <- sample_expression[gene_list] / avg_expression_youth[gene_list]
  
  print(str(sample_expression[gene_list]))
  # 计算 SAG - index（核心 SAGs 相对表达水平的平均值 ）
  youth_index[sample_col] <- mean(relative_expression, na.rm = TRUE)
}

# 转换为数据框以便查看
youth_index_result <- data.frame(Youth_index = youth_index)
print(youth_index_result)
youth_df <- youth_index_result %>% 
  tibble::rownames_to_column("Sample")  # 新增 Sample 列存样本名

# 绘制柱状图
ggplot(youth_df, aes(x = Sample, y = Youth_index)) + 
  geom_bar(stat = "identity",  # 直接用数值绘制柱子
           fill = "steelblue", 
           color = "black") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # 旋转 x 轴标签避免重叠
  labs(
    title = "样本 OXPH_index 柱状图", 
    x = "样本名称", 
    y = "Yough_index 值"
  )

