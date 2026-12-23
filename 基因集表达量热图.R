library(readxl)
library(dplyr)
library(pheatmap)
library(tibble)
#读取参考数据
dt <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp.diff_guo.reformat.anno3.xlsx"))
rownames(dt) <- dt[,1]  # 假设第一列是GeneID
dt<- dt[,-1]  # 移除已作为行名的列


#筛选差异基因
Gup <- row.names(dt[dt[,"GFM14_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM14)"] > 1 & !apply(dt[,9:12],1,function(x){any(x< 5)}),])
Sup <- row.names(dt[dt[,"SFM14_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM14)"] > 1 & !apply(dt[,19:21],1,function(x){any(x< 5)}),])
Gdown <- row.names(dt[dt[,"GFM14_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM14)"] < -1 & !apply(dt[,1:4],1,function(x){any(x< 5)}),])
Sdown <- row.names(dt[dt[,"SFM14_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM14)"] < -1 & !apply(dt[,13:15],1,function(x){any(x< 5)}),])


#读取实验数据
Gexpression_data <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx")) %>% select(1:57) %>%rename(GeneID = 1)
Gup_data <- Gexpression_data %>% filter(GeneID %in% Gup)
Gdown_data <- Gexpression_data %>% filter(GeneID %in% Gdown)

Sexpression_data <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx")) %>% select(1,58:93) %>%rename(GeneID = 1)
Sup_data <- Sexpression_data %>% filter(GeneID %in% Gup)
Sdown_data <- Sexpression_data %>% filter(GeneID %in% Gdown)



#转换数据格式
Gup_matrix <- Gup_data %>%{rownames(.) <- .[,1]; .[,-1]} %>%as.matrix() %>%{mode(.) <- "numeric"; .}
Gdown_matrix <- Gdown_data %>%{rownames(.) <- .[,1]; .[,-1]} %>%as.matrix() %>%{mode(.) <- "numeric"; .}

Sup_matrix <- Sup_data %>%{rownames(.) <- .[,1]; .[,-1]} %>%as.matrix() %>%{mode(.) <- "numeric"; .}
Sdown_matrix <- Sdown_data %>%{rownames(.) <- .[,1]; .[,-1]} %>%as.matrix() %>%{mode(.) <- "numeric"; .}




#手动修改数据对象
pheatmap(Sdown_matrix,
         cluster_rows = FALSE,  # 不聚类基因
         cluster_cols = FALSE,  # 不聚类样本
         scale = "row",         # 按基因标准化（可选）
         color = colorRampPalette(c("blue", "white", "red"))(100),
         show_rownames = FALSE,  # 基因太多时不显示名称
         show_colnames = TRUE,   # 显示样本名称
         main = "散居下调（群居基因）",
         fontsize_col = 8)      # 调整样本名字体大小
