from pathlib import Path
import pandas as pd
import math

base = Path("/home/asset/IBD/adult_gsmap_official_run")
summary = pd.read_csv(base / "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv", sep="\t")
meta = summary.set_index("sample").to_dict("index")

workdir = base / "05_workdir/SCP2959_CD_all_cluster"
outdir = base / "06_results/SCP2959_CD_all_cluster"
outdir.mkdir(parents=True, exist_ok=True)

rows = []
for p in sorted(workdir.glob("*/cauchy_combination/*_CD.Cauchy.csv.gz")):
    sample = p.parts[-3]
    df = pd.read_csv(p)
    for _, r in df.iterrows():
        m = meta.get(sample, {})
        rows.append({
            "sample": sample,
            "dx": m.get("dx", "NA"),
            "inflamed": m.get("inflamed", "NA"),
            "n_spots": m.get("n_spots", "NA"),
            "annotation": r["annotation"],
            "p_cauchy": float(r["p_cauchy"]),
            "p_median": float(r["p_median"]),
            "source_file": str(p)
        })

long = pd.DataFrame(rows)
long.to_csv(outdir / "SCP2959_CD_all_cluster_cauchy_long.tsv", sep="\t", index=False)

def acat(ps):
    vals = []
    for p in ps:
        if pd.isna(p):
            continue
        p = min(max(float(p), 1e-15), 1 - 1e-15)
        vals.append(math.tan((0.5 - p) * math.pi))
    if not vals:
        return float("nan")
    t = sum(vals) / len(vals)
    return 0.5 - math.atan(t) / math.pi

agg_rows = []
for anno, sub in long.groupby("annotation"):
    for subset_name, sub2 in [
        ("all_samples", sub),
        ("fibrotic_only", sub[sub["dx"] == "Fibrotic"]),
        ("adjacent_only", sub[sub["dx"] == "Adjacent"]),
        ("inflamed_Y_only", sub[sub["inflamed"] == "Y"]),
        ("noninflamed_N_only", sub[sub["inflamed"] == "N"]),
    ]:
        if len(sub2) == 0:
            continue
        agg_rows.append({
            "annotation": anno,
            "subset": subset_name,
            "n_samples": sub2["sample"].nunique(),
            "min_p": sub2["p_cauchy"].min(),
            "median_p": sub2["p_cauchy"].median(),
            "acat_p": acat(sub2["p_cauchy"].tolist())
        })

agg = pd.DataFrame(agg_rows).sort_values(["subset", "acat_p"])
agg.to_csv(outdir / "SCP2959_CD_all_cluster_cauchy_acat_summary.tsv", sep="\t", index=False)

print("n completed samples:", long["sample"].nunique())
print(agg.head(50).to_string(index=False))
