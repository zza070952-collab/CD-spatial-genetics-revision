import os
import gsMap as gsmap
import scanpy as sc
import pandas as pd

# 1. 设置路径
WORKDIR = "/home/asset/IBD/magma_analysis"
os.chdir(WORKDIR)
os.makedirs("figures", exist_ok=True)

print(">>> [1/3] 正在加载范文同款：E16.5 小鼠胚胎空间转录组数据...")
# 官方接口会自动从库中抓取那个“腰果”形状的全身数据
try:
    adata = gsmap.datasets.E165_mouse_embryo()
    print(f"✅ 数据加载成功！当前组织包含 {adata.n_obs} 个空间位点。")
except Exception as e:
    print(f"❌ 自动下载失败，请联系导师获取备份链接。错误信息: {e}")
    exit()

print("\n>>> [2/3] 正在预检你的 GWAS 数据 (CD_pure.txt)...")
# 读取前几行看看格式，确保我们要的 P值、Z值或者BETA都在
gwas_preview = pd.read_csv("CD_pure.txt", sep='\t', nrows=5)
print("你的 GWAS 数据前5行如下：")
print(gwas_preview)

# 💡 核心：正式启动官方 gsMap 建模
# 这一步在 CPU 上跑会比较慢（大约需要 30-60 分钟），它正在构建图神经网络
print("\n>>> [3/3] 启动官方训练流程 (GNN Training)... 这一步耗时较长，请保持终端开启。")

# 初始化对象
# 这里的 config 可以保持默认，它会自动识别你目录下的 g1000_eur 参考面板
# 如果报错找不到参考面板，我们需要 unzip g1000_eur.zip
model = gsmap.SpatialMapping(adata)

# 加载 GWAS 信息并运行映射
# 注意：你需要确认 CD_pure.txt 里的列名。gsmap 默认寻找 'SNP', 'CHR', 'BP', 'P', 'Z' (或 BETA)
# 如果列名不对，我们需要在下面加一个 map 参数。
try:
    results = model.run_gwas(
        gwas_path="CD_pure.txt",
        trait_name="Crohns_Disease",
        # 如果你的文件列名不是标准的，取消下面注释并修改：
        # column_map={'snp': 'SNP', 'p': 'P', 'beta': 'BETA'} 
    )
    
    # 保存 Cauchy 检验结果 (Table 3 的核心数据)
    results.to_csv("CD_Official_Cauchy_Results.csv")
    print("\n✅ 恭喜！CD 的空间映射与 Cauchy 检验已完成。结果已保存。")

    # 绘图：复刻范文图 Figure 6
    print(">>> 正在生成顶刊美学空间分布图...")
    gsmap.pl.spatial_score(model, save="figures/Figure_CD_Official_Embryo.pdf")
    
except Exception as e:
    print(f"❌ 运行中途报错：{e}")
    print("💡 提示：这通常是因为 GWAS 文件的列名（如 P-value 的列名）不符合 gsMap 默认要求。")