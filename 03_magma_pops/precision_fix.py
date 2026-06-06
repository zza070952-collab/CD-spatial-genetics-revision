import os

def fix_file(filename):
    print(f"正在处理 {filename}...")
    with open(filename, 'r') as f, open(filename + '.tmp', 'w') as out:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split()
            if not parts: continue
            
            # 这个逻辑是核心：
            # 每一行的前 7 列是基本信息。
            # 第 8 列是 Variance，第 9 列是 Z-score。
            # 我们需要把第 9 列（Z-score）删掉，保留后面的协方差。
            # 如果这一行只有 9 列（第一个基因），处理后剩下 8 列。
            # 如果这一行有 10 列（第二个基因），处理后剩下 9 列。
            if len(parts) >= 9:
                del parts[8] # 删掉第 9 列 (索引为8)
            
            out.write(" ".join(parts) + "\n")
    os.rename(filename + '.tmp', filename)

fix_file("IBD_Overall_ULTIMATE.genes.raw")
