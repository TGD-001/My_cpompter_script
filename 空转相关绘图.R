outfolder <-"./RCTDd_result/"
type <- "cellbin"

STO_data_clean <- qread("/histor/wangxh/tangguodong/singlecell/data/STO_data/exp_matrix/RCTDd_result/cellbinSTO_data_clean_doublet.qs")
STO_data_clean <- NormalizeData(STO_data_clean)
Idents(STO_data_clean) <- "first_type"
#st_counts <- GetAssayData(STO_data_clean, assay = "RNA", layer = "data")

new_levels <- c("Myocyte", "Myocyte_Act88F+", "MTJ", "NMJ", "Adipocyte", "Tracheal","Glial","Prohemocyte","Plasma","Plasma_Ten-m+","oenocytoids","oenocytoids_COMP+")
new_levels_reversed <- rev(new_levels)
STO_data_clean@active.ident <- factor(STO_data_clean@active.ident, levels = new_levels_reversed)

#features <- readtable("marker.txt")
features <- read_excel("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/marker_gene.xlsx", col_names = FALSE) %>% pull(2)
new_gene_names <- read_excel("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/marker_gene.xlsx", col_names = FALSE) %>% pull(1)
gene_name_map <- setNames(new_gene_names, features)


p <- DotPlot(STO_data_clean, features = features, cols = c("white", "red")) +scale_x_discrete(labels = gene_name_map[features])+ RotatedAxis()
ggsave(paste0(outfolder, type, "marker_dot_plot.pdf"), p, width = 12, height = 8)

#基因表达示意图
FeaturePlot(STO_data_clean, features = "LG16404", reduction = "spatial", pt.size = 0.1,cols = c("white", "red"))


# 同时表现两种细胞的分布
cell_list <- list(
  "NMJ" = colnames(STO_data_clean)[STO_data_clean$first_type == "NMJ"],
  "Glial"   = colnames(STO_data_clean)[STO_data_clean$first_type == "Glial"]
)

DimPlot(STO_data_clean, 
        reduction = "spatial", 
        cells.highlight = cell_list, 
        cols.highlight = c("#E41A1C", "#377EB8"),
        pt.size = 0.2) 

#分隔不同处理
y_coords <- Embeddings(STO_data_clean, "spatial")[, 2]
STO_data_clean$Treatment <- ifelse(y_coords > 12500, "28D", "14D")
DimPlot(STO_data_clean,
        reduction = "spatial",
        group.by = "Treatment",
        pt.size = 0.2)