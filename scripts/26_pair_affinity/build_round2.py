import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
f = pd.read_csv(D + "falsifier_results_updated.csv")
f["key"] = f.ligand_symbol + "|" + f.receptor_partner
f_i = f.set_index("key")

# (显示名, key): (Kd中位nM, 最小, 最大, 来源, assay, 受体分类, 备注)
CUR = [
 ("APOE-TREM2", "APOE|TREM2_receptor", 300.0, 6.7, 590.0,
  "JBC2015/Atagi2013/BLI2021", "Kd/ELISA/BLI", "髓系免疫受体",
  "Kd方法学差异大(6.7-590nM)；APOE以脂蛋白颗粒存在"),
 ("CD40LG-CD40", "CD40LG|P25942", 2.0, 0.5, 7.0,
  "PMC5477003/tCD156", "Kd/SPR", "免疫共刺激受体",
  "单体0.5-7nM，三聚体~2nM"),
 ("TNFSF13-TACI", "TNFSF13|O14836", 6.4, 6.4, 75.0,
  "PMC2654184/BLI", "Kd/SPR/BLI", "B细胞免疫受体", "APRIL-TACI约6.4nM"),
 ("TNFSF13-BCMA", "TNFSF13|Q02223", 16.0, 1.88, 16.0,
  "PMC2654184/BLI", "Kd/BLI", "B细胞免疫受体", "APRIL-BCMA约16nM"),
 ("TNFSF13B-TACI", "TNFSF13B|O14836", 0.265, 0.16, 0.38,
  "BindingStudies", "Kd", "B细胞免疫受体", "BAFF-TACI约0.265nM"),
 ("TNFSF13B-BCMA", "TNFSF13B|Q02223", 0.223, 0.15, 1550.0,
  "BindingStudies", "Kd", "B细胞免疫受体", "BAFF-BCMA范围极宽，不确定性大"),
 ("TNFSF13B-BAFFR", "TNFSF13B|Q96RJ3", 16.0, 16.0, 16.0,
  "PMC2654184", "Kd", "B细胞免疫受体", "BAFF-BAFFR约16nM"),
 ("TNFSF10-DR4", "TNFSF10|O00220", 70.0, 59.0, 70.0,
  "ITC37C/IUPHAR", "Kd/ITC", "死亡受体(凋亡)", "TRAIL-DR4约70nM"),
 ("LCN2-SLC22A17", "LCN2|Q8WUG5", 0.092, 0.092, 10000.0,
  "PMC10451079", "Kd", "内吞清除受体(非信号)",
  "92pM为小鼠数据，人源有争议；内吞非信号"),
 ("FASLG-FAS", "FASLG|P25445", 14.0, 11.6, 70.0,
  "SPR/PMC3541234", "Kd/SPR", "死亡受体(凋亡)", "FasL约14nM"),
 ("TGFB1-TGFBR2", "TGFB1|TGFbeta_receptor2", 0.113, 0.05, 1.37,
  "Goto2026/SPR", "Kd/SPR", "TGF信号受体(激酶)",
  "TGFB1-TGFBR2约0.113nM(50-1370pM)"),
 ("GDF2-ALK1", "GDF2|ACVL1_ACVR2A", 0.045, 0.045, 0.048,
  "NatCommun/SPR", "Kd/SPR", "BMP信号受体复合物",
  "BMP9-ALK1约45pM，复合物映射至ALK1"),
 ("BMP10-ALK1", "BMP10|ACVL1_ACVR2A", 0.020, 0.010, 0.034,
  "PMC3431715/SPR", "Kd/SPR", "BMP信号受体复合物",
  "BMP10-ALK1约10-34pM"),
 ("GAS6-AXL", "GAS6|P30530", 2.0, 0.18, 4.0,
  "Hafizi2006/PNAS2017", "Kd/SPR", "TAM信号受体(PtdSer协同)",
  "GAS6-AXL约2nM，激活需PtdSer三方组装"),
 ("GAS6-TYRO3", "GAS6|Q06418", 4.2, 4.2, 10.8,
  "Hafizi2006", "Kd/SPR", "TAM信号受体(PtdSer协同)", "GAS6-TYRO3约4.2nM"),
 ("GAS6-MERTK", "GAS6|Q12866", 9.7, 0.3, 9.7,
  "Hafizi2006", "Kd/SPR", "TAM信号受体(PtdSer协同)", "GAS6-MERTK约9.7nM"),
 ("PGF-FLT1", "PGF|P17948", 0.17, 0.17, 0.25,
  "MDPI2020", "Kd", "VEGFR1 RTK(常作decoy)", "PGF-FLT1约170pM"),
 ("IL1B-IL1R1", "IL1B|IL1_receptor", 1.0, 0.03, 1.0,
  "PMC8915186/PNAS", "Kd", "IL1信号受体", "IL1β-IL1R1约0.1-1nM(早期20-50pM)"),
 ("IL1B-IL1R2", "IL1B|IL1_receptor_inhibitor", 2.0, 2.0, 2.2,
  "R&D/Semantic", "Kd", "诱饵受体(decoy)", "IL1β-IL1R2约2nM，decoy"),
 ("PDGFB-PDGFR", "PDGFB|PDGFR_complex", 1.0, 0.5, 830.0,
  "JBC1991/SciRep2020", "Kd", "RTK信号受体", "经典0.5-1nM，2020参考蛋白法420-830nM争议大"),
 ("TNFSF14-LTBR", "TNFSF14|P36941", 1.3, 0.017, 126.0,
  "PMC4777839", "Kd", "免疫共刺激受体", "LIGHT-LTBR 1.3nM(0.017-126)"),
 ("VEGFA-NRP2", "VEGFA|O60462", 0.7, 0.7, 3.0,
  "PMC6149436", "Kd", "共受体(非独立信号)", "VEGFA165-NRP2约0.7nM"),
]

rows = []
for name, key, med, lo, hi, src, assay, rclass, caveat in CUR:
    if key not in f_i.index:
        print("MISSING", key); continue
    pid = f_i.loc[key, "path_id"]
    c = f_i.loc[key, "c_plasma_M"]
    supply = f_i.loc[key, "updated_evidence_tier"]
    kd = med * 1e-9
    th = c / (c + kd)
    e20 = 0.25 * kd / c
    tier = "Tier1" if e20 <= 10 else ("Tier2" if e20 <= 100 else "Tier3局部")
    supply_ok = "供给不稳健" not in str(supply)
    if rclass.startswith("内吞"):
        rec = "不计入信号通讯(内吞受体)；92pM小鼠数据有争议"
    elif not supply_ok:
        rec = f"物理{tier}但供给不稳健，不升级为最终候选"
    elif tier == "Tier1":
        rec = f"物理Tier1，{rclass}，次级候选需实验确认"
    elif tier == "Tier2":
        rec = f"物理Tier2，{rclass}"
    else:
        rec = "循环占据极低，维持局部"
    rows.append({"path_id": pid, "ligand_receptor": name,
                 "Kd_median_nM": med, "Kd_min": lo, "Kd_max": hi,
                 "c_plasma_M": c, "theta": th, "E20": e20,
                 "physics_tier": tier, "supply_robust": supply_ok,
                 "receptor_class": rclass, "sources": src, "assay": assay,
                 "caveat": caveat, "final_recommendation": rec})

out = pd.DataFrame(rows).sort_values("E20")
out.to_csv(D + "pair_affinity_round2.csv", index=False, encoding="utf-8-sig")
for _, r in out.iterrows():
    print(f"{r.path_id} {r.ligand_receptor:15s} θ={r.theta:.4f} E20={r.E20:9.2f}x [{r.physics_tier}/供给{r.supply_robust}] {r.receptor_class}")
print("\n总条数:", len(out))
