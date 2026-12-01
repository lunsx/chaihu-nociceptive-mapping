import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import gzip
import numpy as np
import scipy.io
import pandas as pd

D = os.path.join(str(PATHS["work"]), "geo_external", "GSE139103", "extracted")
OUT = os.path.join(str(PATHS["work"]), "wp24_external")
groups = {"control": ["GSM4131028_CON", "GSM4131030_Con2"],
          "injured": ["GSM4131029_INJ", "GSM4131031_Inj2"]}

def load(pre):
    mtx = scipy.io.mmread(os.path.join(D, pre + "_matrix.mtx.txt.gz")).tocsr()
    with gzip.open(os.path.join(D, pre + "_genes.tsv.gz"), "rt") as fh:
        genes = [g.strip().split("\t")[1] for g in fh]
    return mtx, genes

# 基因顺序一致，用第一样本建立符号索引
mtx0, gene_sym = load(groups["control"][0])
gidx = {g: i for i, g in enumerate(gene_sym)}
mouse_genes = set(gene_sym)

def h2m(g):
    m = g[0].upper() + g[1:].lower()
    return m if m in mouse_genes else None

# 合并每池的检测细胞数
pool = {}
for gname, pres in groups.items():
    total = 0
    detected = {}
    for pre in pres:
        mtx, genes = load(pre)
        total += mtx.shape[1]
        binmat = (mtx > 0)
        cnt = np.asarray(binmat.sum(axis=1)).ravel()
        for i, g in enumerate(genes):
            detected[g] = detected.get(g, 0) + cnt[i]
    pool[gname] = (detected, total)

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv = f[f.survives_falsification]
rows = []
for _, r in surv.iterrows():
    subs = str(r.receptor_subunit_symbols).split(";")
    msym = [h2m(s) for s in subs]
    pcts = {}
    ok = True
    for gname in ["control", "injured"]:
        det, tot = pool[gname]
        vals = [det[m] / tot if (m and m in det) else 0.0 for m in msym]
        weakest = min(vals)  # 复合物取最弱
        pcts[gname] = weakest
        if weakest < 0.05:
            ok = False
    rows.append({
        "path_id": r.path_id, "ligand_symbol": r.ligand_symbol,
        "receptor_subunit_symbols": r.receptor_subunit_symbols,
        "receptor_mouse": ";".join(m if m else "NA" for m in msym),
        "control_pct": pcts["control"], "injured_pct": pcts["injured"],
        "replicated_complete_drg": ok,
        "injury_change": pcts["injured"] - pcts["control"],
    })
res = pd.DataFrame(rows)
res.to_csv(OUT + r"\complete_drg_replication.csv", index=False, encoding="utf-8-sig")
print("完整 DRG 受体复制率(5%%): %.1f%%" % (100 * res.replicated_complete_drg.mean()))
# 多阈值敏感性
for th in [0.01, 0.02, 0.05]:
    flags = (res.control_pct >= th) | (res.injured_pct >= th)
    print(f"  阈值 {th:.0%}（任一池达标）复制率: {100*flags.mean():.1f}%")
print("\n按 Tier:")
print(res.merge(surv[["path_id", "evidence_tier"]], on="path_id")
      .groupby("evidence_tier").replicated_complete_drg.agg(["count", "mean"]))
print("\nCCL5 受体:")
print(res[res.ligand_symbol == "CCL5"][["receptor_mouse", "control_pct",
      "injured_pct", "replicated_complete_drg"]].to_string(index=False))
