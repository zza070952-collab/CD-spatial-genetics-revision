import pandas as pd
import mygene

print("开始读取数据...")
# 1. 读取包含 Gene Symbol 的表
df_symbols = pd.read_csv('/home/asset/IBD/magma_analysis/Table2_Final_with_Symbols.csv')

# 2. 翻译 ID
print("正在通过网络将 Gene Symbol 转换为 Ensembl ID，请稍候...")
mg = mygene.MyGeneInfo()
symbols = df_symbols['Gene_Symbol'].tolist()
gene_info = mg.querymany(symbols, scopes='symbol', fields='ensembl.gene', species='human', as_dataframe=True)

ensg_dict = {}
for symbol, row in gene_info.iterrows():
    if pd.notna(row.get('ensembl.gene')):
        ensg_id = row['ensembl.gene']
        if isinstance(ensg_id, list):
            ensg_id = ensg_id[0]
        ensg_dict[symbol] = ensg_id

df_symbols['ENSGID'] = df_symbols['Gene_Symbol'].map(ensg_dict)

# 3. 读取 PoPS 结果
print("正在读取 PoPS 结果...")
pops_ibd = pd.read_csv('/home/asset/IBD/pops/out_results/IBD_Overall_PoPS.preds', sep='\t', usecols=['ENSGID', 'PoPS_Score'])
pops_cd = pd.read_csv('/home/asset/IBD/pops/out_results/CD_PoPS.preds', sep='\t', usecols=['ENSGID', 'PoPS_Score'])
pops_uc = pd.read_csv('/home/asset/IBD/pops/out_results/UC_PoPS.preds', sep='\t', usecols=['ENSGID', 'PoPS_Score'])

pops_ibd.rename(columns={'PoPS_Score': 'PoPS_Score_Overall_IBD'}, inplace=True)
pops_cd.rename(columns={'PoPS_Score': 'PoPS_Score_CD'}, inplace=True)
pops_uc.rename(columns={'PoPS_Score': 'PoPS_Score_UC'}, inplace=True)

# 4. 合并数据
print("正在合并数据...")
final_table = pd.merge(df_symbols, pops_ibd, on='ENSGID', how='left')
final_table = pd.merge(final_table, pops_cd, on='ENSGID', how='left')
final_table = pd.merge(final_table, pops_uc, on='ENSGID', how='left')

# 5. 排序并保存
final_table = final_table.sort_values(by='PoPS_Score_Overall_IBD', ascending=False)
final_table.drop(columns=['ENSGID'], inplace=True)
final_table.to_csv('/home/asset/IBD/pops/Manuscript_Table2_Final_with_PoPS.csv', index=False)

print("完美！带有 PoPS 打分的 Table 2 已经生成在 /home/asset/IBD/pops/ 目录下！")