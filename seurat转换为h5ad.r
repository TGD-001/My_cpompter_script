#seurat转换为h5ad

library(anndata)
library(Seurat)
library(reticulate)

use_condaenv("/histor/wangxh/tangguodong/miniconda3/envs/sc_python", required = TRUE)

counts_mat <- GetAssayData(seu_sub, assay = "RNA", layer = "counts")
data_mat   <- GetAssayData(seu_sub, assay = "RNA", layer = "data")

ad <- AnnData(
  X = t(as.matrix(data_mat)),                      # 细胞 x 基因
  layers = list(counts = t(as.matrix(counts_mat))), # 保留原始 counts
  obs = seu_sub@meta.data,
  var = data.frame(row.names = rownames(seu_sub[["RNA"]]))
)

ad$write_h5ad("locust_rna.h5ad")



#python环境对h5ad对象的操作

import scanpy as sc
mouse_data = sc.read_h5ad('/histor/wangxh/tangguodong/singlecell/data/download_sn_data/locust_seurat_data.h5ad')
print(mouse_data)
print(mouse_data.X[:10, :8].toarray())
mouse_data.layers["counts"][:5, :10].toarray()
print(human_data.X.data[:20])
print(human_data.layers['counts'].data[:20])

mouse_data.layers['lognorm'] = mouse_data.X.copy()
human_data.X = human_data.layers['counts'].copy()

human_data.write_h5ad('/histor/wangxh/tangguodong/singlecell/data/download_sn_data/human_for_samap.h5ad')


#随机抽取一定细胞
import scanpy as sc

mouse_data = sc.read_h5ad('/histor/wangxh/tangguodong/singlecell/data/download_sn_data/mouse_for_SAMap.h5ad')
sample_num = min(3000, mouse_data.n_obs)

# copy=True 生成新adata，不修改原数据
adata_sub = sc.pp.subsample(mouse_data, n_obs=sample_num, copy=True, random_state=42)

adata_sub.write_h5ad("sampled_3000cells.h5ad")




