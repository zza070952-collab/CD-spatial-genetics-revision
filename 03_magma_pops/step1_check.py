import pandas as pd
import scanpy as sc
import os

WORKDIR = "/home/asset/IBD/magma_analysis/"
os.chdir(WORKDIR)

print("========== [诊断 1] MAGMA 原始输出结构 ==========")
try:
    cd_df = pd.read_csv("CD_Gene_Analysis.genes.out", delim_whitespace=True, nrows=5)
    print(cd_df.head())
except Exception as e:
    print(f"读取 MAGMA 失败: {e}")

print("\n========== [诊断 2] 空间数据 (.h5ad) 基因名结构 ==========")
try:
    # 使用 backed='r' 模式，只读元数据不加载整个表达矩阵，速度极快且不占内存
    adata = sc.read_h5ad("gsMap_input_final.h5ad", backed='r')
    
    print(f"1. 数据维度: {adata.n_obs} 个细胞/Spots, {adata.n_vars} 个基因")
    print(f"2. 基因名 (var_names) 示例前 10 个:\n   {adata.var_names[:10].tolist()}")
    print(f"3. 基因注释信息 (adata.var) 包含的列:\n   {adata.var.columns.tolist()}")
    
    if len(adata.var.columns) > 0:
        print("\n4. 基因注释表前 3 行预览:")
        print(adata.var.head(3))
        
    print("\n5. 空间注释信息 (adata.obs) 包含的列:\n   {adata.obs.columns.tolist()}")
except Exception as e:
    print(f"读取 .h5ad 失败: {e}")

print("\n========== 诊断结束 ==========")