import requests

print("1. 读取原始注释文件...")
entrez_ids = set()
with open("IBD_annotation.genes.annot", "r") as f:
    for line in f:
        tokens = line.strip().split()
        if tokens:
            entrez_ids.add(tokens[0])

entrez_list = list(entrez_ids)
print(f"2. 发现 {len(entrez_list)} 个基因，正在联网获取 ENSG 映射表...")

mapping = {}
chunk_size = 1000
for i in range(0, len(entrez_list), chunk_size):
    chunk = entrez_list[i:i+chunk_size]
    res = requests.post('https://mygene.info/v3/query', data={'q': ','.join(chunk), 'scopes': 'entrezgene', 'fields': 'ensembl.gene', 'species': 'human'})
    if res.status_code == 200:
        for hit in res.json():
            if 'ensembl' in hit:
                ens = hit['ensembl']
                mapping[hit['query']] = ens[0]['gene'] if isinstance(ens, list) else ens['gene']

print(f"3. 成功获取 {len(mapping)} 个映射！正在生成新的原生注释文件...")

with open("IBD_annotation.genes.annot", "r") as f_in, open("IBD_annotation_ENSG.genes.annot", "w") as f_out:
    for line in f_in:
        tokens = line.strip().split()
        if tokens and tokens[0] in mapping:
            tokens[0] = mapping[tokens[0]]
            f_out.write("\t".join(tokens) + "\n")

print("🎉 完美解决！新注释文件 IBD_annotation_ENSG.genes.annot 已生成！")
