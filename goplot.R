# 加载必要的包
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(openxlsx)
# 1. 读取GO富集结果文件（假设制表符分隔）
#df<- read.table("C:/Users/唐国栋/Desktop/cluster1marker.csv", header = TRUE, sep = "\t")
df <- read.xlsx("C:/Users/唐国栋/Desktop/integrate_GO.xlsx", sheet = "Sheet12")
# 2. 数据过滤（可选：过滤掉NA行）
df <- df %>% filter(!is.na(GO_Term) & !is.na(AdjustedPv) & !is.na(GO_Class))

# 3. 选择需要可视化的GO Class（如'CC'）
#go_class <- 'BP'  # 替换为目标GO分类（BP/CC/MF）
df_filtered <- df %>% arrange(AdjustedPv)
  #filter(GO_Class == go_class) %>%
    # 按p.adjust排序

# 4. 转换p值为-log10(p)（可选，增强视觉效果）
df_filtered$AdjustedPv <- as.numeric(df_filtered$AdjustedPv)
df_filtered$log_p <- -log10(df_filtered$AdjustedPv)

# 5. 绘制柱状图
ggplot(df_filtered, aes(x = reorder(GO_Term, x1), y = x1, fill = AdjustedPv)) +
  geom_col() +
  coord_flip() +  # 横向柱状图
  scale_fill_gradientn(
    colors = brewer.pal(9, "RdPu"),  # 使用RColorBrewer的红色-紫色调色板
    trans = "log10",  # 对数转换，使颜色更直观
    guide = guide_colorbar(title = "Adjusted p-value")
  ) +
  labs(
    x = "GO Term",
    y = "Gene count",
    title = paste("Cluster12 GO Enrichment Analysis")
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),  # 调整Y轴文本大小
    plot.title = element_text(hjust = 0.5, face = "bold"),  # 居中并加粗标题
    legend.position = "right"  # 颜色条位置
  )

# 6. 保存图表（可选）
#ggsave("go_enrichment_plot.png", width = 10, height = 8, dpi = 300)

