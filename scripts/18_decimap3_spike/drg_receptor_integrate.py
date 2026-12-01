import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"))
lr = pd.read_csv(os.path.join(str(PATHS["work"]), "lr_reference.csv"))
liver = pd.read_csv(os.path.join(str(PATHS["work"]), "liver_ligand_disease_logFC.csv"))

# 所有受体基因（展开复合物）
rec_genes = set()
for x in lr["receptor_ensembl_list"].dropna():
    for g in str(x).split(";"):
        rec_genes.add(g)
present = [g for g in rec_genes if g in drg.var.index]
print("receptor genes measurable in DRG:", len(present), "of", len(rec_genes))

idx = [drg.var.index.get_loc(g) for g in present]
Xr = drg.X[:, idx]
if not sp.issparse(Xr):
    Xr = sp.csr_matrix(Xr)

clusters = pd.Categorical(drg.obs["clusters"].astype(str))
n_g = len(clusters.categories)
indicator = sp.csr_matrix(
    (np.ones(len(drg)), (clusters.codes, np.arange(len(drg)))),
    shape=(n_g, len(drg)))
counts = np.asarray(indicator.sum(axis=1)).ravel()
means = (indicator @ Xr).multiply(1.0 / counts[:, None]).toarray()
cluster_expr = pd.DataFrame(means, index=clusters.categories, columns=present)

# 每个 LR 对在每个 cluster 的受体功能表达（复合物取最弱亚基）
sym_map = drg.var["hgnc_symbol"]
rows = []
for _, r in lr.iterrows():
    subunits = [g for g in str(r["receptor_ensembl_list"]).split(";")]
    if not all(g in cluster_expr.columns for g in subunits):
        continue
    for cl in cluster_expr.index:
        vals = [cluster_expr.loc[cl, g] for g in subunits]
        functional = min(vals)  # 复合物受限于最缺的亚基
        rows.append({
            "ligand_symbol": r["ligand_symbol"],
            "ligand_ensembl": r["ligand_ensembl"],
            "receptor_partner": r["receptor_partner"],
            "receptor_subunits": ";".join(
                str(sym_map.get(g, g)) for g in subunits),
            "is_complex": r["receptor_is_complex"],
            "drg_cluster": cl,
            "receptor_functional_expr": functional,
        })
rec_long = pd.DataFrame(rows)

# 合并肝侧 PSC/PBC 上调信息
liv_keep = liver[["gene", "cell_type", "logFC_PSC", "mean_PSC",
                  "logFC_PBC", "mean_PBC", "mean_normal"]].copy()
liv_keep = liv_keep.rename(columns={"gene": "ligand_symbol",
                                    "cell_type": "liver_source_cell"})
merged = rec_long.merge(liv_keep, on="ligand_symbol", how="inner")

# 候选评分：DRG 受体有表达 + 肝 PSC 上调
cand = merged[(merged["receptor_functional_expr"] > 0.2) &
              (merged["mean_PSC"] > 0.2)].copy()
cand = cand.sort_values(["logFC_PSC", "receptor_functional_expr"],
                        ascending=False)
out = os.path.join(str(PATHS["work"]), "candidate_paths.csv")
cand.to_csv(out, index=False, encoding="utf-8-sig")
print("\ncandidate path rows:", len(cand))
print("unique ligands in candidates:",
      cand["ligand_symbol"].nunique())
print("\n=== top candidate paths ===")
cols = ["ligand_symbol", "liver_source_cell", "receptor_partner",
        "receptor_subunits", "drg_cluster", "logFC_PSC",
        "receptor_functional_expr"]
print(cand[cols].head(30).to_string(index=False))
print("\nsaved:", out)
