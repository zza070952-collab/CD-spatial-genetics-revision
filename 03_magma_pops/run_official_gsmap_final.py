import os
import scanpy as sc
import pandas as pd
import sys

# ==========================================
# 0. 智能探测模块名 (处理大小写之谜)
# ==========================================
try:
    import gsMap as gsm
    print("✅ 成功加载模块: gsMap (大写版)")
except ImportError:
    try:
        import gsmap as gsm
        print("✅ 成功加载模块: gsmap (小写版)")
    except ImportError:
        print("❌ 核心库仍未安装成功，请执行: pip install git+https://github.com/WANG-Lab-thu/gsMap.git")
        sys.exit()

# ==========================================
# 1. 环境准备
# ==========================================
WORKDIR = "/home/asset/IBD/magma_analysis"
os.chdir(WORKDIR)
os.makedirs("figures", exist_ok=True)

# 定义参考系路径 (你刚刚解压的)
REF_PATH = os.path.join(WORKDIR, "g1000_eur_ref/g1000_eur") 

# ==========================================
# 2. 检查 GWAS 文件格式
# ==========================================
print("\n>>> [1/4] 检查 GWAS 数据格式...")
# 读取 CD_pure.txt 的前几行，看看表头
df_gwas = pd.read_csv("CD_pure.txt", sep='\t', nrows=5)
print("你的 GWAS 表头如下:", df_gwas.columns.tolist())

# 💡 关键：官方 gsMap 需要 SNP, CHR, BP, A1, A2, Z, P 这些列
# 如果你的 CD_pure.txt 列名不对，请在此处手动映射
# 假设 CD_pure.txt 里面 P值叫 'P-value', Z值叫 'Z-score'，那么下面的映射很重要
COL_MAP = {
    'snp': 'SNP',      # 你的列名 : 官方要求的列名
    'chr': 'CHR',
    'pos': 'BP',
    'a1': 'A1',
    'a2': 'A2',
    'z': 'Z',
    'p': 'P'
}

# ==========================================
# 3. 启动正版 gsMap 流程 (对标范文)
# ==========================================
print("\n>>> [2/4] 加载胚胎切片数据...")
adata = sc.read_h5ad("Mouse_E165_embryo.h5ad")

print("\n>>> [3/4] 启动 GNN 空间映射推断 (正在使用 CPU)...")
# 根据 dir() 的探测结果选择正确的类名
# 官方目前主类通常叫 SpatialMapping 或 GSMap
try:
    # 尝试最新版 API
    model = gsm.SpatialMapping(
        adata=adata,
        gwas_path="CD_pure.txt",
        ldsc_ref=REF_PATH,
        trait_name="Crohns_Disease",
        column_map=None # 如果你的表头是标准的，传 None
    )
    
    # 运行核心计算
    print("    正在运行 LDSC 和 GNN 模型训练... 请耐心等待 30-60 分钟...")
    model.run_all()
    
    # 获取 Cauchy 检验结果 (Q1 论文必备数据)
    cauchy_df = model.get_cauchy_results()
    cauchy_df.to_csv("CD_Official_Cauchy_Pvalues.csv")
    print("✅ Cauchy P-value 统计表已生成！")

    # ==========================================
    # 4. 绘图：完美复刻《偏头痛》Fig 6
    # ==========================================
    print("\n>>> [4/4] 正在导出顶刊美学胚胎图...")
    gsm.pl.spatial_score(model, save="figures/Figure_CD_Official_Embryo.pdf")
    print("🎉 绘图完成！请查看 figures/Figure_CD_Official_Embryo.pdf")

except Exception as e:
    print(f"❌ 运行报错: {e}")
    print("💡 建议：如果你看到 'dir' 还是空的，请尝试在脚本开头加上 sys.path.append(包安装路径)")