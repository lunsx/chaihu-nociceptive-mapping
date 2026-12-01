import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
it = pd.read_csv(D + "interactions.csv", skiprows=1, low_memory=False)
ppb = pd.read_excel(D + "PPB-Affinity.xlsx")

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
paths = f[(f.survives_falsification == True) & (f.evidence_tier == "Tier3_其他")].copy()

records = []  # path_id, nM, assay, source, target_label

# ---- 来源 1: IUPHAR（自动匹配） ----
h = it[(it["Target Species"] == "Human") & (it["Original Affinity Median nm"].notna())].copy()
h["lg"] = h["Ligand Gene Symbol"].astype(str).str.upper()
for _, p in paths.iterrows():
    lig = p.ligand_symbol.upper()
    sub_syms = [s.upper() for s in str(p.receptor_subunit_symbols).split(";")]
    for _, r in h[h.lg == lig].iterrows():
        tgt_syms = str(r["Target Gene Symbol"]).upper().split("|")
        tgt_uniprot = str(r["Target UniProt ID"])
        ok = (any(s in tgt_syms for s in sub_syms) if p.receptor_is_complex
              else tgt_uniprot == p.receptor_partner)
        if ok:
            records.append((p.path_id, float(r["Original Affinity Median nm"]),
                            str(r["Original Affinity Units"]), "IUPHAR",
                            str(r["Target Gene Symbol"])))

# ---- 来源 2: PPB-Affinity（按配体/受体名策展，仅取信号受体，排除抗体/病毒蛋白） ----
ppb["all"] = (ppb["Ligand Name"].astype(str) + " || " + ppb["Receptor Name"].astype(str)).str.upper()
def ppb_rows(lig_kw, tgt_kw):
    m = ppb["all"].apply(lambda s: any(k in s for k in lig_kw) and any(k in s for k in tgt_kw))
    return ppb[m]

# IL18 -> IL18 receptor（IL18R1 69 nM；IL18RAP 15 nM）
il18_pid = paths[(paths.ligand_symbol == "IL18") & paths.receptor_partner.str.contains("IL18")].path_id
for _, r in ppb_rows(["INTERLEUKIN-18", "INTERLEUKIN 18"],
                     ["INTERLEUKIN-18 RECEPTOR", "INTERLEUKIN 18 RECEPTOR"]).iterrows():
    label = "IL18R1" if "RECEPTOR ALPHA" in str(r["Ligand Name"]).upper() else "IL18RAP"
    for pid in il18_pid:
        records.append((pid, float(r["KD(M)"]) * 1e9, "Kd", "PPB-Affinity", label))

# TGFB3 -> TGF-beta receptor（500 nM）
tgf_pid = paths[(paths.ligand_symbol == "TGFB3") & paths.receptor_partner.str.contains("TGFbeta")].path_id
for _, r in ppb_rows(["TRANSFORMING GROWTH FACTOR BETA-3", "TGF-BETA-3"],
                     ["TGF-BETA RECEPTOR"]).iterrows():
    for pid in tgf_pid:
        records.append((pid, float(r["KD(M)"]) * 1e9, "Kd", "PPB-Affinity", "TGFBR1/2"))

raw = pd.DataFrame(records, columns=["path_id", "nM", "assay", "source", "target_label"])
raw = raw.drop_duplicates()

# ---- 按 path 聚合 ----
agg = raw.groupby("path_id").agg(
    pair_Kd_median_nM=("nM", "median"), pair_Kd_min_nM=("nM", "min"),
    pair_Kd_max_nM=("nM", "max"), n_records=("nM", "size"),
    assay_types=("assay", lambda s: ";".join(sorted(set(s)))),
    sources=("source", lambda s: ";".join(sorted(set(s)))),
    binding_labels=("target_label", lambda s: ";".join(sorted(set(s))))).reset_index()

# 附路径信息
agg = agg.merge(paths[["path_id", "ligand_symbol", "receptor_partner",
                       "receptor_is_complex", "receptor_subunit_symbols"]], on="path_id")
agg = agg.sort_values("path_id")
agg.to_csv(D + "pair_affinity_summary.csv", index=False, encoding="utf-8-sig")
print("配对 Kd 覆盖路径数:", len(agg))
print(agg[["path_id", "ligand_symbol", "receptor_partner", "pair_Kd_median_nM",
           "pair_Kd_min_nM", "pair_Kd_max_nM", "sources"]].to_string())
