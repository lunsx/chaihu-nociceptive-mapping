import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp21_physical")

# ============ 前体加工登记表（经典肽系统，仅登记有把握的事实）============
proc_reg = pd.DataFrame([
    {"precursor": "AGT", "mature_effector": "Angiotensin II",
     "receptor_gene": "AGTR1/AGTR2", "processing": "renin then ACE"},
    {"precursor": "KNG1", "mature_effector": "Bradykinin",
     "receptor_gene": "BDKRB1/BDKRB2", "processing": "kallikrein"},
    {"precursor": "C3", "mature_effector": "C3a anaphylatoxin",
     "receptor_gene": "C3AR/C5AR2", "processing": "complement convertase"},
    {"precursor": "C5", "mature_effector": "C5a anaphylatoxin",
     "receptor_gene": "C5AR1/C5AR2", "processing": "C5 convertase"},
    {"precursor": "POMC", "mature_effector": "alpha-MSH/ACTH",
     "receptor_gene": "MC1-5R", "processing": "prohormone convertases"},
    {"precursor": "KISS1", "mature_effector": "Kisspeptin",
     "receptor_gene": "KISS1R", "processing": "furin/PC"},
    {"precursor": "PPBP", "mature_effector": "NAP-2/CTAP-3",
     "receptor_gene": "CXCR1/CXCR2", "processing": "leukocyte proteases"},
    {"precursor": "PENK", "mature_effector": "met/leu-enkephalin",
     "receptor_gene": "OPRM1/OPRD1/OPRK1", "processing": "prohormone convertases"},
    {"precursor": "PMCH", "mature_effector": "Melanin-concentrating hormone",
     "receptor_gene": "MCHR1", "processing": "prohormone convertases"},
])
proc_reg.to_csv(OUT + r"\precursor_processing_registry.csv", index=False,
                encoding="utf-8-sig")
precursors = set(proc_reg.precursor)

# 误关联：受体是酶（DPP4）或非对应受体
ENZYME_NOT_RECEPTOR = {"DPP4"}
FALSE_PAIRS = {("KNG1", "RXFP4"), ("PENK", "GHSR")}

# ============ 精炼评分 ============
sc = pd.read_csv(OUT + r"\circulation_accessibility_scoring.csv")
gmap = pd.read_csv(OUT + r"\receptor_gene_map.csv")
sc = sc.merge(gmap, left_on="receptor_partner", right_on="Entry", how="left")
rec_gene = sc["Gene Names"].fillna("").str.split().str[0]

sc["is_precursor_path"] = sc.ligand_symbol.isin(precursors)
sc["is_enzyme_receptor"] = rec_gene.isin(ENZYME_NOT_RECEPTOR)
sc["is_false_pair"] = [
    (l, r) in FALSE_PAIRS for l, r in zip(sc.ligand_symbol, rec_gene)]

def refine(r):
    if r["is_false_pair"] or r["is_enzyme_receptor"]:
        return "剔除_误关联"
    if r["is_precursor_path"]:
        return "前体_需加工后评估"
    return r["circulation_tier"]

sc["final_tier"] = sc.apply(refine, axis=1)
print("=== 最终分层 ===")
print(sc["final_tier"].value_counts())

clean_t1 = sc[sc.final_tier == "Tier1_循环可达"]
print("\n=== 干净的直接循环可达路径 ===", len(clean_t1))
print(clean_t1[["ligand_symbol", "Gene Names", "c_plasma_pM",
      "affinity_median_nM", "theta_no_enrichment",
      "enrichment_needed_20pct"]].sort_values("theta_no_enrichment",
      ascending=False).to_string(index=False))

sc.to_csv(OUT + r"\circulation_score_refined.csv", index=False,
          encoding="utf-8-sig")
print("\n已保存 circulation_score_refined.csv")
