library(spacexr)
library(Matrix)
library(Seurat)
library(SummarizedExperiment)
library(qs)
library(ggplot2)
library(BiocParallel)
register(MulticoreParam(workers = 8, progressbar = TRUE))

sc_data <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/G&S_integration_annotation.qs")
STO_data <- readRDS("bin50_pre_rds.rds")

ref_counts <- GetAssayData(sc_data, assay = "SCT", layer = "counts")
ref_celltype <- as.factor(sc_data$new_celltype)
#ref_nUMI <- sc_data$nCount_SCT

names(ref_celltype) <- colnames(ref_counts)
#names(ref_nUMI) <- colnames(ref_counts)


ref_colData <- DataFrame(cell_type = ref_celltype)
reference_se <- SummarizedExperiment(
  assays = list(counts = ref_counts),
  colData = ref_colData
)


st_counts <- GetAssayData(STO_data, assay = "RNA", layer = "data")
st_counts <- as(st_counts, "dgCMatrix")
STO_data[["RNA"]]$counts <- st_counts
spatial_coords <- Embeddings(STO_data, "spatial")
coords <- as.data.frame(spatial_coords)
colnames(coords) <- c("x", "y")
#st_nUMI <- colSums(st_counts)
coords <- coords[colnames(st_counts), , drop = FALSE]

spatial_spe <- SpatialExperiment(
  assays = list(counts = st_counts),
  spatialCoords = as.matrix(coords)
)

rctd_data <- createRctd(spatial_spe, reference_se)
rctd_config <- createRctdConfig(rctd_data, max_cores = 4)
rctd_config <- fitBulk(rctd_config)
rctd_config <- chooseSigmaC(rctd_config)