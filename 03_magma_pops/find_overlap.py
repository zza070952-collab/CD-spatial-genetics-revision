import pandas as pd
import os

# 1. 读取 MAGMA 严格筛选出的 57 个金标准基因
magma_df = pd.read_csv('/home/asset/IBD/magma_analysis/Table2_Final_with_Symbols.csv')
magma_genes = set(magma_df['Gene_Symbol'].dropna().tolist())

print(f"MAGMA 金标准基因池共有 {len(magma_genes)} 个基因。")

# 2. 定义你的三个 plot_genes.csv 的路径 (请根据你的实际路径修改)
# 假设它们在 report 文件夹下，如果没有，请换成你昨天截图里的实际路径
gsmap_files = {
    "Overall IBD": "/home/asset/IBD/official_run/results_final_repro/E16.5_E1S1_MOSTA/report/IBD_Verma2024/GSS_plot/plot_genes.csv",
    "Crohn's Disease": "/home/asset/IBD/official_run/results_final_repro/E16.5_E1S1_MOSTA/report/CD_Loya2025/GSS_plot/plot_genes.csv",
    "Ulcerative Colitis": "/home/asset/IBD/official_run/results_final_repro/E16.5_E1S1_MOSTA/report/UC_Verma2024/GSS_plot/plot_genes.csv"
}

# 3. 循环比对，寻找交集
total_overlap = set()

for phenotype, file_path in gsmap_files.items():
    if os.path.exists(file_path):
        # 假设 plot_genes.csv 里有一列叫基因名，或者它本身就是一个纯基因名的单列文件
        try:
            # 尝试读取，只取第一列
            spatial_df = pd.read_csv(file_path, header=None) 
            spatial_genes = set(spatial_df.iloc[:, 0].dropna().tolist())
            
            overlap = magma_genes.intersection(spatial_genes)
            total_overlap.update(overlap)
            
            print(f"\n[{phenotype}] 空间高分基因共有 {len(spatial_genes)} 个。")
            if len(overlap) > 0:
                print(f"🎉 发现交集基因！！！ -> {overlap}")
            else:
                print("未发现交集基因。")
                
        except Exception as e:
            print(f"读取 {phenotype} 文件出错: {e}")
    else:
        print(f"\n找不到文件: {file_path} (请检查路径)")

print(f"\n=====================================")
print(f"最终在三个亚型中找到的完美双重证据基因: {total_overlap if total_overlap else '无'}")