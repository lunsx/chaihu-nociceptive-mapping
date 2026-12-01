import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp24_external")
drg = pd.read_csv(
    os.path.join(str(PATHS["work"]), "geo_external", "GSE296776", "GSE296776_Human_drg_Normalized_count.txt.gz"),
    index_col=0)
drg_mean = drg.mean(axis=1)

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv = f[f.survives_falsification].copy()

def receptor_expr(ens_list, th):
    ens = str(ens_list).split(";")
    vals = []
    for e in ens:
        if e not in drg_mean.index:
            return False, np.nan
        vals.append(drg_mean[e])
    return (min(vals) >= th), min(vals)

# 主阈值 log 均值 >= 1
rows = []
for _, r in surv.iterrows():
    ok, weakest = receptor_expr(r.receptor_ensembl_list, 1.0)
    rows.append({
        "path_id": r.path_id,
        "ligand_symbol": r.ligand_symbol,
        "receptor_subunit_symbols": r.receptor_subunit_symbols,
        "evidence_tier": r.evidence_tier,
        "human_drg_replicated": ok,
        "receptor_weakest_logexpr": weakest,
    })
res = pd.DataFrame(rows)
res.to_csv(OUT + r"\human_drg_replication.csv", index=False, encoding="utf-8-sig")

print("=== 独立人 DRG（GSE296776）受体复制 ===")
print("复制率(阈值1): %.1f%%" % (100 * res.human_drg_replicated.mean()))
print("\n按 Tier:")
print(res.groupby("evidence_tier").human_drg_replicated.agg(["count", "mean"]))

# 阈值敏感性
print("\n阈值敏感性:")
sens = []
for th in [0.0, 1.0, 2.0, 3.0]:
    flags = [receptor_expr(r.receptor_ensembl_list, th)[0]
             for _, r in surv.iterrows()]
    sens.append({"log_threshold": th, "replication_rate": np.mean(flags)})
print(pd.DataFrame(sens).to_string(index=False))
