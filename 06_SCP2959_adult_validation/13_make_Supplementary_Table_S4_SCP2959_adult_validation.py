import os
import pandas as pd

outdir = "06_results/SCP2959_CD_supplementary"
os.makedirs(outdir, exist_ok=True)

module_dir = "06_results/SCP2959_CD_barrier_module_all_samples"
fig6_dir = "06_results/SCP2959_CD_Figure6_v3"
fig6_v2_dir = "06_results/SCP2959_CD_Figure6_v2"

# v3 used v2 source tables, so read from v2 if v3 has no source tables
sample_file = "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv"
gene_detection_file = f"{module_dir}/SCP2959_CD_candidate_gene_detection_all20.tsv"
module_region_file = f"{module_dir}/SCP2959_module_summary_by_region_all20.tsv"
module_cluster_file = f"{module_dir}/SCP2959_module_summary_by_cluster_all20.tsv"
gene_region_dotplot_file = f"{fig6_v2_dir}/Figure6E_gene_dotplot_source.tsv"
author_enrichment_file = f"{fig6_v2_dir}/Figure6F_enrichment_bubble_source.tsv"
acat_file = f"{fig6_v2_dir}/Figure6G_ACAT_lollipop_source.tsv"

out_xlsx = f"{outdir}/Supplementary_Table_S4_SCP2959_adult_CD_spatial_validation.xlsx"

def read_tsv(path):
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")

sample = read_tsv(sample_file)
gene_detection = read_tsv(gene_detection_file)
module_region = read_tsv(module_region_file)
module_cluster = read_tsv(module_cluster_file)
gene_region_dotplot = read_tsv(gene_region_dotplot_file)
author_enrichment = read_tsv(author_enrichment_file)
acat = read_tsv(acat_file)

# Compact gene detection summary
gene_detection_summary = (
    gene_detection.groupby("gene")["present"]
    .agg(samples_present="sum", samples_total="count")
    .reset_index()
)
gene_detection_summary["detected_in_all_samples"] = (
    gene_detection_summary["samples_present"] == gene_detection_summary["samples_total"]
)

# Keep main regions/clusters only
region_keep = ["Epithelial", "LP", "Immune", "Muscle"]
module_region_main = module_region[module_region["region"].isin(region_keep)].copy()

cluster_keep = [
    "Mature", "TA", "Stem", "Myeloid", "Follicle", "Inflammatory",
    "Plasma cell", "Endothelium", "Glia", "Myenteric plexus",
    "Muscle", "ICC", "Neuron", "Blood vessel", "Adipose"
]
module_cluster_main = module_cluster[module_cluster["cluster"].isin(cluster_keep)].copy()

# Adult validation note
note = pd.DataFrame({
    "item": [
        "Dataset",
        "Sections",
        "Total spatial spots",
        "Main use",
        "Interpretation",
        "Full spot-level source data"
    ],
    "description": [
        "SCP2959 adult stricturing Crohn's disease spatial transcriptomic dataset",
        str(sample.shape[0]),
        str(int(sample["n_spots"].sum())) if "n_spots" in sample.columns else "58815",
        "Adult human spatial validation of epithelial/barrier and lesion-context localization",
        "Module score results are descriptive/spatial corroboration; author-derived enrichment and adult gsMap ACAT results are interpreted using nominal/suggestive evidence labels.",
        "SCP2959_CD_barrier_module_spot_scores_all20.tsv contains 58,815 spot-level records and should be deposited with the code/source-data repository rather than embedded in the manuscript file."
    ]
})

with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
    note.to_excel(writer, sheet_name="S4_note", index=False)
    sample.to_excel(writer, sheet_name="S4A_sample_metadata", index=False)
    gene_detection_summary.to_excel(writer, sheet_name="S4B_gene_detection_summary", index=False)
    module_region_main.to_excel(writer, sheet_name="S4C_module_by_region", index=False)
    module_cluster_main.to_excel(writer, sheet_name="S4D_module_by_cluster", index=False)
    gene_region_dotplot.to_excel(writer, sheet_name="S4E_gene_by_region", index=False)
    author_enrichment.to_excel(writer, sheet_name="S4F_author_enrichment", index=False)
    acat.to_excel(writer, sheet_name="S4G_adult_gsMap_ACAT", index=False)

print("Wrote:", out_xlsx)
