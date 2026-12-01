import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp24_external")
avg = pd.read_csv(OUT + r"\pbmc_avg.csv", index_col=0)
# 列名形如 B-cells|CONTROL-None（下划线被替换为连字符）
f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv_ligs = sorted(f[f.survives_falsification].ligand_symbol.unique())
main_ct = ["B-cells", "CD4+ T-cells", "CD8+ T-cells", "Monocytes", "NK cells"]
conds = ["CONTROL--None", "PAH--None", "PAH--P5", "PAH--P5-M"]

def col(ct, cd):
    name = f"{ct}|{cd}"
    return name if name in avg.columns else None

rows = []
for lig in surv_ligs:
    for ct in main_ct:
        vals = {}
        for cd in conds:
            c = col(ct, cd)
            vals[cd] = avg.loc[lig, c] if (c and lig in avg.index) else np.nan
        if all(np.isnan(vals[c]) for c in conds):
            continue
        delta_dis = vals[conds[1]] - vals[conds[0]]
        delta_treat = vals[conds[3]] - vals[conds[1]]
        rows.append({
            "ligand_symbol": lig, "cell_type": ct,
            "control": vals[conds[0]], "pah_untreated": vals[conds[1]],
            "pah_pde5i": vals[conds[2]], "pah_pde5i_macitentan": vals[conds[3]],
            "disease_delta": delta_dis,
            "treatment_delta_macitentan": delta_treat,
            "disease_up": delta_dis > 0 if not np.isnan(delta_dis) else False,
            "reversed_by_treatment": (delta_treat < 0) if not np.isnan(delta_treat) else False,
        })

res = pd.DataFrame(rows)
res.to_csv(OUT + r"\pbmc_disease_treatment.csv", index=False, encoding="utf-8-sig")
print("配体-细胞类型组合数:", len(res))
print("\n疾病(PAH vs 对照)升高比例: %.1f%%" % (100 * res.disease_up.mean()))
print("macitentan联合治疗后下调(逆转)比例: %.1f%%" %
      (100 * res.reversed_by_treatment.mean()))
both = res.disease_up & res.reversed_by_treatment
print("疾病升高且治疗逆转: %.1f%%" % (100 * both.mean()))

print("\n=== CCL5 ===")
print(res[res.ligand_symbol == "CCL5"].to_string(index=False))
print("\nEDN1 在 PBMC 数据中存在:", "EDN1" in avg.index)
