#!/bin/bash
set -e

echo ">>> Locating LDSC paths automatically..."
# 自动搜索所需脚本和参考文件夹的位置
MUNGE_PATH=$(find ~ -name "munge_sumstats.py" -type f 2>/dev/null | head -n 1)
LDSC_PATH=$(find ~ -name "ldsc.py" -type f 2>/dev/null | head -n 1)
WHM3_PATH=$(find ~ -name "w_hm3.snplist" -type f 2>/dev/null | grep -v "ldsc_ref" | head -n 1)
LDSC_REF_DIR=$(find ~ -type d -name "ldsc_ref" 2>/dev/null | head -n 1)

echo "Found Munge: $MUNGE_PATH"
echo "Found LDSC: $LDSC_PATH"
echo "Found snplist: $WHM3_PATH"
echo "Found ldsc_ref dir: $LDSC_REF_DIR"

# 记录当前工作目录的绝对路径
WORK_DIR=$(pwd)

echo ">>> [4/5] Running Munge..."
python $MUNGE_PATH \
    --sumstats IBD_clean.tsv.gz \
    --p p_value \
    --snp rsid \
    --a1 effect_allele \
    --a2 other_allele \
    --frq effect_allele_frequency \
    --signed-sumstats odds_ratio,1 \
    --out IBD_Verma_2024_EUR \
    --merge-alleles $WHM3_PATH

echo ">>> [5/5] Switching to ldsc_ref and running LDSC-SEG..."
if [ -f "IBD_Verma_2024_EUR.sumstats.gz" ]; then
    # 按照你之前的要求，无缝切换到 ldsc_ref 目录
    cd $LDSC_REF_DIR
    
    # 运行 ldsc.py，并指定输入/输出文件回到原来的工作目录
    python $LDSC_PATH \
        --h2-cts $WORK_DIR/IBD_Verma_2024_EUR.sumstats.gz \
        --ref-ld-chr baseline_v1.1/baseline. \
        --out $WORK_DIR/IBD_Overall_tissue_enrichment \
        --ref-ld-chr-cts GTEx_v8_Multi_Tissue.ldcts \
        --w-ld-chr weights_hm3_no_hla/weights.
        
    echo ">>> ALL DONE! The 1st and 2nd stage are totally completed!"
    echo ">>> Target file: IBD_Overall_tissue_enrichment.cell_type_results.txt is ready in your IBD folder."
else
    echo "ERROR: Munge failed to generate sumstats.gz."
    exit 1
fi
