import scanpy as sc
human_data = sc.read_h5ad('/histor/wangxh/tangguodong/singlecell/data/download_sn_data/human_for_samap.h5ad')
print(human_data.obs["annotation_level1"].value_counts())
cell_stat = human_data.obs["annotation_level2"].value_counts().reset_index()

import pandas as pd
diff = human_data.X - human_data.layers['counts']
print("差值非零元素数:", diff.nnz)

keep_celltypes = ["MF-I", "MF-II", "MTJ", "NMJ","Adipocyte","nmSchwann_cell","Macrophage"]
mask = human_data.obs["annotation_level1"].isin(keep_celltypes)
human_sub = human_data[mask, :].copy()
del human_sub.obs["annotation_level0"]

print(human_data.obs["annotation_level1"].value_counts())

import scanpy as sc
import pandas as pd
import numpy as np

# 1. 复制一份防止修改原数据
adata = human_sub.copy()
cell_col = "annotation_level1"

# 2. 统计每个细胞类型数量
cell_counts = adata.obs[cell_col].value_counts()

# 3. 存储最终要保留的细胞barcode
keep_cells = []

# 遍历每一种细胞亚型
for cell_type, total_num in cell_counts.items():
    # 取出当前类型所有细胞
    type_cells = adata.obs[adata.obs[cell_col] == cell_type].index.tolist()
    if total_num > 1000:
        # 数量超过3000，随机抽1000个
        selected = np.random.choice(type_cells, size=1000, replace=False)
        keep_cells.extend(selected)
    else:
        # 不足3000，全部保留
        keep_cells.extend(type_cells)

# 4. 生成新子集
human_sub_sampled = adata[keep_cells, :].copy()
print(human_sub_sampled.obs["annotation_level1"].value_counts())
human_sub_sampled.write_h5ad("SAMap_data/human.h5ad")
