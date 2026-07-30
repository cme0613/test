# Core scverse libraries
from __future__ import annotations
import anndata as ad
# Data retrieval
import pooch
import os
import scanpy as sc
sc.settings.set_figure_params(dpi=50, facecolor="white")
#dpi图像分辨率，facecolor画布颜色
samples = {
    "pbmc6k": "pbmc6k_filtered_gene_bc_matrices.tar",
    "pbmc8k": "pbmc8k_filtered_gene_bc_matrices.tar",
}#数据集
adatas = {}
data_dir = os.getcwd()   
for sample_id, filename in samples.items():
    path = os.path.join(data_dir, filename)
    sample_adata = sc.read_10x_mtx(path) #读取10x H5文件为AnnData对象（Scanpy专用函数） 
    sample_adata.var_names_make_unique()
    adatas[sample_id] = sample_adata
adata = ad.concat(adatas, label="sample")
adata.obs_names_make_unique()
print(adata.obs["sample"].value_counts())
adata
#Quality control:过滤低质量细胞：如线粒体含量过多
# mitochondrial genes, "MT-" for human, "Mt-" for mouse
adata.var["mt"] = adata.var_names.str.startswith("MT-")
# ribosomal genes
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
# hemoglobin genes
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True)
#log1p(x) = log(1+x),使 10000 和 9999 的差距，会远小于 2 和 1 的差距
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.4, #适度抖动，既能看清点的分布，又不会过度分散
    multi_panel=True, #生成独立子图
)
