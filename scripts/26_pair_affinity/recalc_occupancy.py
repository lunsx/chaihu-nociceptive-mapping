import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
pa = pd.read_csv(D + "pair_affinity_summary.csv")
f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
pa = pa.merge(f[["path_id", "c_plasma_M", "blood_source", "final_tier"]], on="path_id")

def theta(c, kd):
    return c / (c + kd)

rows = []
for _, r in pa.iterrows():
    c = r.c_plasma_M
    if pd.isna(c):
        rows.append({**r.to_dict(), "theta_median": np.nan, "E20_median": np.nan, "note": "无血浆浓度，无法算循环占据"})
        continue
    kd_med = r.pair_Kd_median_nM * 1e-9
    kd_lo, kd_hi = r.pair_Kd_min_nM * 1e-9, r.pair_Kd_max_nM * 1e-9
    th = theta(c, kd_med)
    th_lo, th_hi = theta(c, kd_hi), theta(c, kd_lo)  # Kd 越大 theta 越小
    e20 = 0.25 * kd_med / c
    # 分层建议
    if th >= 0.20:
        rec = "循环浓度即可达20%占据，候选升级(需结合分子量/膜物理)"
    elif e20 <= 100:
        rec = "仅需≤100倍局部富集，候选Tier2"
    else:
        rec = "需高倍富集，维持局部旁分泌Tier3"
    rows.append({**r.to_dict(), "theta_median": th, "theta_low": th_lo, "theta_high": th_hi,
                 "E20_median": e20, "recommendation": rec})

out = pd.DataFrame(rows)
cols = ["path_id", "ligand_symbol", "receptor_partner", "pair_Kd_median_nM", "c_plasma_M",
        "theta_median", "theta_low", "theta_high", "E20_median", "recommendation"]
out[cols].to_csv(D + "pair_occupancy_recalc.csv", index=False, encoding="utf-8-sig")
for _, r in out.iterrows():
    if pd.isna(r.c_plasma_M):
        print(r.path_id, r.ligand_symbol, "-> 无血浆浓度，维持数据不足/局部")
    else:
        print(f"{r.path_id} {r.ligand_symbol:6s} Kd={r.pair_Kd_median_nM:8.2f}nM theta={r.theta_median:.4f} "
              f"({r.theta_low:.4f}-{r.theta_high:.4f}) E20={r.E20_median:9.1f}x | {r.recommendation}")
