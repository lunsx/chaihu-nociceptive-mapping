import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))
today = "2026-11-30"

# 找 EDN1 相关路径
edn1 = reg[reg["ligand_symbol"] == "EDN1"]
print("EDN1 路径:")
print(edn1[["path_id", "receptor_partner", "receptor_subunit_symbols"]].to_string(index=False))

# EDNRA 受体路径（receptor_partner 对应 EDNRA UniProt P25101）
ednra_paths = edn1[edn1["receptor_partner"] == "P25101"]["path_id"].tolist()
all_edn1_paths = edn1["path_id"].tolist()

IU = "https://www.guidetopharmacology.org/GRAC/ObjectDisplayForward?objectId=219"
PR = "https://journals.physiology.org/doi/full/10.1152/physrev.00060.2009"
SG = "https://journals.sagepub.com/doi/10.1177/1753944714541511"
NJ = "https://www.nejm.org/doi/full/10.1056/NEJM199007053230106"
HM = "https://pubmed.ncbi.nlm.nih.gov/7761628/"

rows = []
def add(paths, param, point, lo, hi, unit, stype, url, notes):
    for p in paths:
        rows.append({"path_id": p, "parameter": param, "value_point": point,
                     "lower": lo, "upper": hi, "unit": unit,
                     "source_type": stype, "source_url": url,
                     "retrieval_date": today, "notes": notes})

# EDNRA 特异：Kd
add(ednra_paths, "Kd", None, 0.032, 0.79, "nM", "experimental_database", IU,
    "IUPHAR pKd 9.1-10.5 换算")
add(ednra_paths, "Kd", None, 0.14, 0.85, "nM", "literature", PR,
    "人体血管组织实测(冠脉/乳内/大隐/主动脉/肺动脉)")
add(ednra_paths, "Kd", 0.6, None, None, "nM", "experimental_database",
    "https://www.bindingdb.org/", "BindingDB 286 条 Ki 的 25 分位")

# EDN1 配体通用属性（所有 EDN1 路径）
add(all_edn1_paths, "molecular_weight", 2491.9, None, None, "Da",
    "derived", "", "成熟 21 肽")
add(all_edn1_paths, "diffusion_coefficient_water", 3.674e-9, None, None,
    "m2/s", "derived", "", "Stokes-Einstein 计算")
add(all_edn1_paths, "diffusion_coefficient_plasma", 1.953e-9, None, None,
    "m2/s", "derived", "", "血浆黏度校正")
add(all_edn1_paths, "decay_length", None, 0.41, 1.3, "mm", "derived", "",
    "lambda=sqrt(D/k_deg)")
add(all_edn1_paths, "plasma_concentration", None, 0.1, 0.4, "pM",
    "literature", PR, "健康循环 ET-1")
add(all_edn1_paths, "local_enrichment_factor", 100, None, None, "fold",
    "literature", SG, "基底外侧分泌，局部比血浆高 100 倍")
add(all_edn1_paths, "big_ET1_half_life", 2.5, None, None, "min",
    "assumed_prior", HM,
    "假设先验（短肽清除半衰期量级，非 Big ET-1 实测值）。实测人体 Big ET-1(1-38) 血浆双相半衰期 "
    "6.6±0.3 min（初始相）/23±1.4 min（晚相），Big ET-1 清除显著慢于成熟 ET-1"
    "（Hemsén 等, Regul Pept 1995; PMID 7761628; DOI 10.1016/0167-0115(94)00119-i）。"
    "2.5 min 假设值及下游衰减长度先验待按实测半衰期校准。")

prov = pd.DataFrame(rows)
out = os.path.join(str(PATHS["work"]), "wp19_registry", "prior_provenance.csv")
prov.to_csv(out, index=False, encoding="utf-8-sig")
print("\n已填入锚点记录数:", len(prov))
print(prov.groupby("parameter").size())

# 全量候选的 unanchored 占位统计
n_paths = len(reg)
anchored = set(prov["path_id"])
print(f"\n候选路径总数 {n_paths}，已有锚点路径 {len(anchored)}，"
      f"待补 unanchored 路径 {n_paths - len(anchored)}")
print("已保存:", out)
