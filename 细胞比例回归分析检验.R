library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpmisc)
library(patchwork)

# 1. 读取 Excel 数据
df <- read_excel("D:/读研/超算传递/群散两型/cell_counts_by_sample.xlsx",sheet = "Sheet3")

# 初始化一个空列表，用来存放所有图
plot_list <- list()

# 2. 提取分组信息（从 orig.ident 列提取 G14/G21/G28 的数值）
df <- df %>%
  mutate(group = as.numeric(substr(orig.ident, 2, 3)))  # 提取数字部分转为数值

# 3. 定义批量回归分析与绘图函数
plot_regression <- function(cell_col) {
  # 提取该细胞类型的数据
  cell_data <- df %>%
    select(group, all_of(cell_col)) %>%
    rename(value = all_of(cell_col)) %>%
    drop_na()  # 去除缺失值
  
  # 生成回归图
  p <- ggplot(cell_data, aes(x = group, y = value)) +
    geom_point(size = 1, color = "#4E79A7") +
    geom_smooth(method = "lm", se = TRUE, color = "#E15759") +
    stat_poly_eq(
      aes(label = paste(..eq.label.., ..rr.label.., ..p.value.label.., sep = "~~~")),
      formula = y ~ x,
      parse = TRUE,
      label.x = 0.1,
      label.y = 0.9,
      size = 1.5
    ) +
    labs(
      x = "时间（天）",
      y = "细胞比例",
      title = paste0(cell_col)
    ) +
    theme_bw()+
    theme(
      plot.title = element_text(
        size = 10,          # 🔴 字体大小：数值越大字体越大
        face = "bold",      # 可选：加粗 (plain/italic/bold)
        color = "black",    # 可选：颜色
        hjust = 0.5         # 可选：水平居中 (0左对齐 1右对齐 0.5居中)
      )
    )
  
  # 保存图片
  #ggsave(paste0(cell_col, "_regression.png"),p,width = 8,height = 6,dpi = 300)
  
  return(p)
}

# 4. 批量处理所有细胞类型
cell_types <- colnames(df)[!colnames(df) %in% c("orig.ident", "group")]
for (cell in cell_types) {
  p <- plot_regression(cell)
  plot_list[[cell]] <- p
}

combined_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_annotation(
    title = "S细胞比例回归分析",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 15, vjust = 1.02)
    )
  )


# 保存拼接后的大图
ggsave(
  "all_cell_types_combined.png",
  combined_plot,
  width = 20,  # 宽度根据列数调整
  height = 18, # 高度根据行数调整
  dpi = 300
)

