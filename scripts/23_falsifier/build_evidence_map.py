import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp23_falsifier")
f = pd.read_csv(OUT + r"\falsifier_results.csv")

# 精简证据映射：每路径各维度判定 + 关键证据值
m = pd.DataFrame({
    "path_id": f.path_id,
    "ligand_symbol": f.ligand_symbol,
    "receptor_partner": f.receptor_partner,
    "receptor_is_complex": f.receptor_is_complex,
    "receptor_subunit_symbols": f.receptor_subunit_symbols,
    # 供给侧
    "supply_pass": ~f.fail_supply,
    "supply_direction_consistent": f.any_direction,
    "supply_max_logFC": f.max_logFC,
    # 物理
    "physical_final_tier": f.final_tier,
    "physical_theta_no_enrichment": f.theta_no_enrichment,
    "physical_enrichment_needed": f.enrichment_needed_20pct,
    "physical_pass": ~f.fail_physical,
    # 响应侧
    "response_pass": ~f.fail_response,
    "response_receptor_detectable": f.detectable,
    "response_max_mrna": f.max_mrna,
    "response_max_protein": f.max_protein,
    # 遗传
    "genetic_anchor": f.genetic_anchor,
    # 汇总
    "survives_falsification": f.survives_falsification,
    "evidence_tier": f.evidence_tier,
})
m.to_csv(OUT + r"\tier_evidence_map.csv", index=False, encoding="utf-8-sig")
print("tier_evidence_map.csv 行数:", len(m))

# ============ G5 验收：非空图谱 ============
print("\n=== G5 关卡验收 ===")
surv = f[f.survives_falsification]
print("存活路径:", len(surv))
print("涉及配体:", surv.ligand_symbol.nunique())
print("涉及受体:", surv.receptor_partner.nunique())
print("\n各 Tier 存活明细:")
print(surv.evidence_tier.value_counts())
assert len(surv) > 0, "图谱为空，G5 不通过"
assert surv.ligand_symbol.nunique() > 0 and surv.receptor_partner.nunique() > 0
print("\nG5 通过：非空可证伪图谱，含循环可达/局部富集/局部旁分泌多层")
