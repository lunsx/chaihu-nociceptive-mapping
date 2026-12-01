import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

cand = pd.read_csv(os.path.join(str(PATHS["work"]), "candidate_paths.csv"))

# 配体级汇总：优先单蛋白受体（非复合物），取受体表达最高的 cluster
rows = []
for lig, sub in cand.groupby("ligand_symbol"):
    simple = sub[~sub["is_complex"]]
    pool = simple if len(simple) > 0 else sub
    best = pool.loc[pool["receptor_functional_expr"].idxmax()]
    n_simple_rec = sub[~sub["is_complex"]]["receptor_partner"].nunique()
    n_complex_rec = sub[sub["is_complex"]]["receptor_partner"].nunique()
    rows.append({
        "ligand": lig,
        "liver_cell": best["liver_source_cell"],
        "logFC_PSC": round(best["logFC_PSC"], 2),
        "mean_PSC": round(best["mean_PSC"], 3),
        "best_receptor": best["receptor_partner"],
        "receptor_subunits": best["receptor_subunits"],
        "receptor_is_complex": best["is_complex"],
        "best_drg_cluster": best["drg_cluster"],
        "receptor_expr": round(best["receptor_functional_expr"], 3),
        "n_simple_receptors": n_simple_rec,
        "n_complex_receptors": n_complex_rec,
    })
summary = pd.DataFrame(rows).sort_values("logFC_PSC", ascending=False)
out = os.path.join(str(PATHS["work"]), "candidate_ligand_summary.csv")
summary.to_csv(out, index=False, encoding="utf-8-sig")
print("配体数:", len(summary))
print(summary.to_string(index=False))
print("\nsaved:", out)
