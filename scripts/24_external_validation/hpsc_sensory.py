import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp24_external")
df = pd.read_csv(
    os.path.join(str(PATHS["work"]), "geo_external", "GSE307973", "GSE307973_Processed_count_data.txt.gz"),
    sep="\t")
df = df.set_index("Symbol")
sample_cols = [c for c in df.columns if c.startswith("BW")]
print("样本数:", len(sample_cols))

# T 编号 -> 处理（按 GEO 样本表，循环 Vehicle/TGF/IL6/IL4+13）
tmap = {"0017": "Vehicle", "0021": "Vehicle", "0025": "Vehicle", "0029": "Vehicle",
        "0014": "TGFb", "0018": "TGFb", "0022": "TGFb", "0026": "TGFb", "0030": "TGFb",
        "0015": "IL6", "0019": "IL6", "0023": "IL6", "0027": "IL6",
        "0020": "IL4_13", "0024": "IL4_13", "0028": "IL4_13"}
def tnum(c):
    return c.split("T")[1]
groups = {}
for c in sample_cols:
    t = tmap.get(tnum(c))
    if t:
        groups.setdefault(t, []).append(c)
print("分组:", {k: len(v) for k, v in groups.items()})

# 库大小归一化（CPM）后 log1p
cpm = df[sample_cols].div(df[sample_cols].sum(axis=0), axis=1) * 1e6
logcpm = np.log1p(cpm)
grp_mean = pd.DataFrame({t: logcpm[v].mean(axis=1) for t, v in groups.items()})

# 存活受体验证
f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv = f[f.survives_falsification]
rows = []
for _, r in surv.iterrows():
    subs = str(r.receptor_subunit_symbols).split(";")
    # 基线（Vehicle）表达，复合物取最弱
    base_vals = [grp_mean.loc[s, "Vehicle"] if s in grp_mean.index else np.nan
                 for s in subs]
    base = np.nanmin(base_vals)
    tgf_vals = [grp_mean.loc[s, "TGFb"] if s in grp_mean.index else np.nan
                for s in subs]
    tgf = np.nanmin(tgf_vals)
    rows.append({
        "path_id": r.path_id, "ligand_symbol": r.ligand_symbol,
        "receptor_subunit_symbols": r.receptor_subunit_symbols,
        "vehicle_logcpm": base, "tgfb_logcpm": tgf,
        "baseline_expressed": base > 1.0 if not np.isnan(base) else False,
        "tgfb_induction": tgf - base if not np.isnan(tgf) and not np.isnan(base) else np.nan,
    })
res = pd.DataFrame(rows)
res.to_csv(OUT + r"\hpsc_sensory_replication.csv", index=False, encoding="utf-8-sig")
print("\n基线受体表达率(logCPM>1): %.1f%%" % (100 * res.balance_expressed.mean() if False
      else 100 * res.baseline_expressed.mean()))
print("TGF-β 诱导(中位 logCPM 变化):", round(res.tgfb_induction.median(), 3))
print("TGF-β 上调比例: %.1f%%" % (100 * (res.tgfb_induction > 0.2).mean()))
print("\nCCL5 受体:")
print(res[res.ligand_symbol == "CCL5"][["receptor_subunit_symbols",
      "vehicle_logcpm", "tgfb_logcpm", "baseline_expressed"]].to_string(index=False))
