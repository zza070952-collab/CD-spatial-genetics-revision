import os

files = [
    "IBD_Overall_Gene_Analysis_ENSG.genes.raw",
    "CD_Gene_Analysis_ENSG.genes.raw",
    "UC_Gene_Analysis_ENSG.genes.raw"
]

for f in files:
    if not os.path.exists(f):
        continue
        
    print(f"正在对 {f} 进行完美降级适配...")
    with open(f, "r") as fin, open(f+".fixed", "w") as fout:
        for line in fin:
            # 彻底删除带 # 号的头部注释行，防止 PoPS 认错
            if line.startswith("#"):
                continue 
                
            tokens = line.strip().split()
            if len(tokens) == 0:
                continue
            
            # MAGMA v1.10 的基因行至少有9列，且以 ENSG 开头
            # 我们精准删掉第8列(方差)，让第9列(Z-score)自动前进一格，完美伪装成旧版
            if tokens[0].startswith("ENSG") and len(tokens) >= 9:
                del tokens[7]
                
            fout.write(" ".join(tokens) + "\n")
            
    os.rename(f+".fixed", f)

print("🎉 所有文件已完美降级！准备迎接胜利！")
