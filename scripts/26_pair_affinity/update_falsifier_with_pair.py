import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
F = os.path.join(str(PATHS["work"]), "wp23_falsifier")

f = pd.read_csv(F + "falsifier_results.csv")
pa = pd.read_csv(D + "pair_affinity_summary.csv")
oc = pd.read_csv(D + "pair_occupancy_recalc.csv")

# 配对 Kd / 占据查找表
pa_i = pa.set_index("path_id")
oc_i = oc.set_index("path_id")

f["pair_Kd_median_nM"] = f.path_id.map(pa_i["pair_Kd_median_nM"])
f["pair_Kd_range_nM"] = f.path_id.map(
    pa_i.apply(lambda r: f"{r.pair_Kd_min_nM}-{r.pair_Kd_max_nM}", axis=1))
f["pair_theta_median"] = f.path_id.map(oc_i["theta_median"])
f["pair_E20"] = f.path_id.map(oc_i["E20_median"])
f["pair_binding_subunit"] = f.path_id.map(pa_i["binding_labels"])
f["pair_sources"] = f.path_id.map(pa_i["sources"])

# 保留标注（手动策展，基于 PNAS/争议史/片段来源）
# R2: PSAP 两条为 functional potency（EC50/IC50），非平衡结合 Kd；撤回物理 Tier/E20/占据排名。
_R2_NOTE = ("R2: value is functional potency (EC50/IC50), not an equilibrium binding Kd; "
            "withdrawn from physical Tier/E20/occupancy ranking; "
            "await a measured equilibrium Kd before recomputing.")
NOTES = {
 "P0495": "定量Kd来自活性片段prosaptide；完整PSAP经PNAS确认结合GPR37，该配对有争议史；受体GPR37主要在H13(NTRK2/NEFH大神经元)，疼痛相关性弱于GPR37L1 | " + _R2_NOTE,
 "P0496": "定量Kd来自活性片段prosaptide；完整PSAP经PNAS确认结合GPR37L1，该配对有争议史；受体GPR37L1在肽能伤害感受器H5高表达，疼痛相关性强 | " + _R2_NOTE,
 "P0606": "Kd区间宽(0.23-10nM)，IUPHAR实测结合亚基为KDR；循环浓度需约99倍富集，Tier2",
 "P0344": "有配对Kd但循环占据极低(需约1196倍富集)，定为局部旁分泌",
 "P0574": "有配对Kd但循环占据极低(需约10万倍富集)，定为局部旁分泌",
 "P0577": "有配对Kd但循环占据极低(需约10万倍富集)，定为局部旁分泌",
 "P0511": "有配对Kd但无血浆浓度，无法算循环占据，仍数据不足",
 "P0512": "有配对Kd但无血浆浓度，无法算循环占据，仍数据不足",
 "P0513": "有配对Kd但无血浆浓度，无法算循环占据，仍数据不足",
}

def updated_tier(r):
    pid = r.path_id
    if pid in NOTES:
        if pid in ("P0495", "P0496"):
            # functional potency，无平衡结合 Kd；不进物理分层/占据排名
            return "Provisional_功能结合线索(无平衡结合Kd)"
        if pid == "P0606":
            return "Tier2_需局部富集"
        if pid in ("P0344", "P0574", "P0577"):
            return "Tier3_局部旁分泌(有配对Kd)"
        return "Tier3_数据不足(有配对Kd无血浆)"
    if r.evidence_tier == "Tier3_其他":
        return "Tier3_数据不足(已穷尽主流库)"
    return r.evidence_tier

f["updated_evidence_tier"] = f.apply(updated_tier, axis=1)
f["update_note"] = f.path_id.map(NOTES)

# functional potency 路径不回填 Langmuir 占据 θ/E20
for pid in ("P0495", "P0496"):
    f.loc[f.path_id == pid, ["pair_theta_median", "pair_E20"]] = np.nan

f.to_csv(D + "falsifier_results_updated.csv", index=False, encoding="utf-8-sig")

print("=== 更新后存活路径分层变化 ===")
sv = f[f.survives_falsification == True]
print(sv["updated_evidence_tier"].value_counts())
print("\n=== 9 条获配对 Kd 的路径 ===")
show = f[f.path_id.isin(pa.path_id)]
print(show[["path_id", "ligand_symbol", "receptor_partner", "pair_Kd_median_nM",
            "pair_theta_median", "pair_E20", "updated_evidence_tier"]].to_string(index=False))
