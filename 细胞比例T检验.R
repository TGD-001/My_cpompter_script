library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggsignif)
library(patchwork)

# 初始化一个空列表，用来存放所有图
plot_list <- list()

# 1. 读取Excel数据
df <- read_excel("D:/读研/R分析/单细胞数据分析/cellradio.xlsx")

# 2. 提取样本分组信息（从orig.ident列提取G14/G21/G28）
df <- df %>%
  mutate(group = substr(orig.ident, 1, 3))  # 从orig.ident中提取前3个字符作为分组

# 3. 定义函数：对单个细胞类型做统计检验和绘图
plot_cell_type <- function(cell_col) {
  # 提取该细胞类型的数据
  cell_data <- df %>%
    select(group, all_of(cell_col)) %>%
    rename(value = all_of(cell_col))
  
  # 计算每组均值和标准差
  summary_data <- cell_data %>%
    group_by(group) %>%
    summarise(
      mean = mean(value),
      sd = sd(value),
      .groups = "drop"
    )
  
  # 提取各组数据
  G14 <- cell_data %>% filter(group == "G14") %>% pull(value)
  G21 <- cell_data %>% filter(group == "G21") %>% pull(value)
  G28 <- cell_data %>% filter(group == "G28") %>% pull(value)
  
  # 两两t检验
  test1 <- t.test(G14, G21, var.equal = TRUE)
  test2 <- t.test(G14, G28, var.equal = TRUE)
  test3 <- t.test(G21, G28, var.equal = TRUE)
  
  # 整理p值和显著性标记
  p_vals <- data.frame(
    group1 = c("G14", "G14", "G21"),
    group2 = c("G21", "G28", "G28"),
    p = c(test1$p.value, test2$p.value, test3$p.value)
  ) %>%
    mutate(
      significance = case_when(
        p < 0.001 ~ "***",
        p < 0.01  ~ "**",
        p < 0.05  ~ "*",
        TRUE      ~ "ns"
      )
    )
  
  # 计算显著性标记的y轴位置（取最大值+10%作为基准）
  max_y <- max(summary_data$mean + summary_data$sd)
  y_pos <- max_y * 1.2
  
  # 绘制柱状图
  # 绘制柱状图
  # 绘制柱状图
  p <- ggplot(summary_data, aes(x = group, y = mean, fill = group)) +
    geom_col(width = 0.6, alpha = 0.8) +
    geom_errorbar(
      aes(ymin = mean - sd, ymax = mean + sd),
      width = 0.2, size = 0.8
    ) +
    geom_jitter(
      data = cell_data,  # 用原始数据，而不是汇总数据
      aes(x = group, y = value),
      width = 0.05,      # 点在x轴上的分散程度，避免重叠
      color = "black",   # 点的颜色
      size = 2,          # 点的大小
      alpha = 0.7        # 点的透明度
    ) +
    
    # 1. G14 vs G21
    geom_signif(
      comparisons = list(c("G14", "G21")),
      y_position = max_y * 1.15,  # 较低的位置
      annotations = p_vals$significance[1],
      tip_length = 0.05,
      size = 0.8
    ) +
    
    # 2. G14 vs G28
    geom_signif(
      comparisons = list(c("G14", "G28")),
      y_position = max_y * 1.25,  # 最高的位置
      annotations = p_vals$significance[2],
      tip_length = 0.05,
      size = 0.8
    ) +
    
    # 3. G21 vs G28
    geom_signif(
      comparisons = list(c("G21", "G28")),
      y_position = max_y * 1.05,  # 和G14 vs G21同高度
      annotations = p_vals$significance[3],
      tip_length = 0.05,
      size = 0.8
    ) +
    scale_fill_manual(values = c("#4E79A7", "#F28E2B", "#E15759")) +
    labs(
      x = "分组",
      y = "细胞比例",
      title = paste0(cell_col)
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "none"
    )+expand_limits(y = max_y * 1.40)
  
  return(p)
}

# 4. 批量处理所有细胞类型（跳过orig.ident和group列）
cell_types <- colnames(df)[!colnames(df) %in% c("orig.ident", "group")]
for (cell in cell_types) {
  p <- plot_cell_type(cell)
  plot_list[[cell]] <- p
}

combined_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_annotation(title = "细胞比例统计检验", theme = theme(plot.title = element_text(hjust = 0.5)))

# 保存拼接后的大图
ggsave(
  "all_cell_types_combined.png",
  combined_plot,
  width = 20,  # 宽度根据列数调整
  height = 18, # 高度根据行数调整
  dpi = 300
)
