import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd
import anndata as ad

OUT = os.path.join(str(PATHS["work"]), "wp22_response")
drg = ad.read_h5ad(os.path.join(str(PATHS["drg"]), "human_drg.h5ad"))
reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))

# 基因 -> 列索引（优先 hgnc_symbol，回退 feature_name）
sym_to_idx = {}
for i, (h, f) in enumerate(zip(drg.var["hgnc_symbol"], drg.var["feature_name"])):
    for g in (h, f):
        if isinstance(g, str) and g not in sym_to_idx:
            sym_to_idx[g] = i

clusters = sorted(drg.obs["clusters"].unique())
X = drg.X
if hasattr(X, "toarray"):
    X = X.toarray()

# 受体级表（去重），保留亚基与复合物标记
recs = reg[["receptor_partner", "receptor_is_complex",
            "receptor_subunit_symbols"]].drop_duplicates("receptor_partner")

rows = []
missing_genes = set()
for _, r in recs.iterrows():
    subunits = [s.strip() for s in str(r.receptor_subunit_symbols).split(";")]
    sub_idx = []
    for s in subunits:
        if s in sym_to_idx:
            sub_idx.append(sym_to_idx[s])
        else:
            missing_genes.add(s)
    if not sub_idx:
        continue
    # 每个 cluster：先算各亚基均值，复合物取最弱亚基
    for c in clusters:
        cell_mask = (drg.obs["clusters"] == c).values
        sub_means = [X[cell_mask, j].mean() for j in sub_idx]
        abundance = min(sub_means)  # 复合物最弱亚基决定完整受体
        pct = np.mean(X[np.ix_(cell_mask, sub_idx)].max(axis=1) > 0)
        rows.append({"receptor_partner": r.receptor_partner,
                     "is_complex": r.receptor_is_complex,
                     "cluster": c, "receptor_mrna": abundance,
                     "pct_expressing": pct,
                     "n_subunits_found": len(sub_idx),
                     "n_subunits_total": len(subunits)})

ab = pd.DataFrame(rows)
ab.to_csv(OUT + r"\receptor_cluster_mrna.csv", index=False, encoding="utf-8-sig")
print("受体数:", ab.receptor_partner.nunique(), "受体×cluster 行:", len(ab))
print("缺失亚基基因数:", len(missing_genes))
# 宽表预览
wide = ab.pivot(index="receptor_partner", columns="cluster",
                values="receptor_mrna")
print("\n受体表达宽表:", wide.shape)
print(wide[["H1", "H13", "H15"]].head(8).round(3))
ab[["receptor_partner"]].drop_duplicates().to_csv(
    OUT + r"\receptors_found.csv", index=False)
pd.DataFrame({"missing_gene": sorted(missing_genes)}).to_csv(
    OUT + r"\missing_subunit_genes.csv", index=False, encoding="utf-8-sig")
