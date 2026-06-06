import os
import glob
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

indir = "03_input_h5ad/SCP2959_all"
outdir = "06_results/SCP2959_CD_barrier_module_all_samples"
os.makedirs(outdir, exist_ok=True)

modules = {
    "CD_structural_barrier_core": ["KRT15","DSP","OCLN","TJP1","S100A14","PYCARD"],
    "Epithelial_barrier_extended": ["KRT15","KRT5","KRT8","KRT18","KRT19","DSP","DSG2","DSC2","OCLN","TJP1","CLDN1","CLDN4","EPCAM","MUC1"],
    "Inflammatory_sensing_core": ["IL23R","NOD2","ATG16L1","JAK2","CYLD","PYCARD"]
}

candidate_genes = sorted(set(sum(modules.values(), [])))

# h5ad files are stored as SCP2959_all/<sample>/<sample>.h5ad
h5ads = sorted(glob.glob(os.path.join(indir, "*", "*.h5ad")))
if len(h5ads) == 0:
    raise FileNotFoundError(f"No h5ad files found in {indir}/*/*.h5ad")

print(f"Found {len(h5ads)} h5ad files", flush=True)

all_spot_tables = []
all_detection = []

def to_dense_1d(x):
    if sp.issparse(x):
        return np.asarray(x.toarray()).ravel()
    return np.asarray(x).ravel()

for path in h5ads:
    sample = os.path.basename(path).replace(".h5ad", "")
    print(f"Processing {sample}: {path}", flush=True)

    a = ad.read_h5ad(path)

    if "counts" in a.layers:
        X = a.layers["counts"]
    else:
        X = a.X

    genes = list(a.var_names)
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    obs = a.obs.copy()
    obs["spot_id"] = obs.index.astype(str)
    obs["sample_from_file"] = sample

    if "sample" not in obs.columns:
        obs["sample"] = sample

    if "spatial" in a.obsm:
        obs["x"] = a.obsm["spatial"][:, 0]
        obs["y"] = a.obsm["spatial"][:, 1]
    else:
        obs["x"] = np.nan
        obs["y"] = np.nan

    libsize = np.asarray(X.sum(axis=1)).ravel() if sp.issparse(X) else X.sum(axis=1)
    libsize = np.maximum(libsize, 1)

    for g in candidate_genes:
        all_detection.append({
            "sample": sample,
            "gene": g,
            "present": g in gene_to_idx
        })

    for m, gene_list in modules.items():
        present = [g for g in gene_list if g in gene_to_idx]
        if len(present) == 0:
            obs[f"{m}_score"] = np.nan
        else:
            idx = [gene_to_idx[g] for g in present]
            vals = np.asarray(X[:, idx].sum(axis=1)).ravel() if sp.issparse(X) else X[:, idx].sum(axis=1)
            obs[f"{m}_score"] = np.log1p(vals / libsize * 10000)
        obs[f"{m}_n_genes_detected"] = len(present)

    for g in candidate_genes:
        if g in gene_to_idx:
            vals = to_dense_1d(X[:, gene_to_idx[g]])
            obs[f"{g}_expr"] = np.log1p(vals / libsize * 10000)
        else:
            obs[f"{g}_expr"] = np.nan

    all_spot_tables.append(obs)

spot = pd.concat(all_spot_tables, axis=0, ignore_index=True)
spot.to_csv(os.path.join(outdir, "SCP2959_CD_barrier_module_spot_scores_all20.tsv"), sep="\t", index=False)

det = pd.DataFrame(all_detection)
det.to_csv(os.path.join(outdir, "SCP2959_CD_candidate_gene_detection_all20.tsv"), sep="\t", index=False)

score_cols = [c for c in spot.columns if c.endswith("_score")]
expr_cols = [c for c in spot.columns if c.endswith("_expr")]
group_cols_available = [c for c in ["sample","dx","inflamed","region","cluster"] if c in spot.columns]

pd.DataFrame({"group_column": group_cols_available}).to_csv(
    os.path.join(outdir, "SCP2959_available_group_columns_all20.tsv"),
    sep="\t", index=False
)

def summarize(df, group_cols, value_cols, outfile):
    if not all(c in df.columns for c in group_cols):
        return
    tmp = df[group_cols + value_cols].melt(
        id_vars=group_cols,
        value_vars=value_cols,
        var_name="feature",
        value_name="score"
    )
    res = tmp.groupby(group_cols + ["feature"], dropna=False).agg(
        n_spots=("score", "size"),
        mean_score=("score", "mean"),
        median_score=("score", "median"),
        sd_score=("score", "std"),
        q25=("score", lambda x: np.nanquantile(x, 0.25)),
        q75=("score", lambda x: np.nanquantile(x, 0.75))
    ).reset_index()
    res.to_csv(os.path.join(outdir, outfile), sep="\t", index=False)

for gc in [
    ["sample"],
    ["dx"],
    ["inflamed"],
    ["region"],
    ["cluster"],
    ["sample","dx","inflamed"],
    ["sample","region"],
    ["sample","cluster"],
    ["dx","region"],
    ["dx","cluster"]
]:
    if all(c in spot.columns for c in gc):
        suffix = "_".join(gc)
        summarize(spot, gc, score_cols, f"SCP2959_module_summary_by_{suffix}_all20.tsv")
        summarize(spot, gc, expr_cols, f"SCP2959_candidate_gene_expr_summary_by_{suffix}_all20.tsv")

print("Done.")
print(f"h5ad files processed: {len(h5ads)}")
print(f"spots processed: {spot.shape[0]}")
print("group columns:", group_cols_available)
