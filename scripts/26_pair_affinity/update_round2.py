import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
f = pd.read_csv(D + "falsifier_results_updated.csv")
r2 = pd.read_csv(D + "pair_affinity_round2.csv")

f["round2_physics_tier"] = ""
f["round2_theta"] = pd.NA
f["round2_E20"] = pd.NA
f["round2_note"] = ""

idx = f.set_index("path_id")
for _, r in r2.iterrows():
    m = f.path_id == r.path_id
    f.loc[m, "round2_physics_tier"] = r.physics_tier
    f.loc[m, "round2_theta"] = round(r.theta, 4)
    f.loc[m, "round2_E20"] = round(r.E20, 2)
    f.loc[m, "round2_note"] = r.final_recommendation + "｜Kd=" + str(r.Kd_median_nM) + "nM(" + r.sources + ")"

f.to_csv(D + "falsifier_results_updated.csv", index=False, encoding="utf-8-sig")
filled = (f.round2_physics_tier != "").sum()
print("已增量标注 round2 路径数:", filled)
print("主表总行数:", len(f), "列数:", f.shape[1])
