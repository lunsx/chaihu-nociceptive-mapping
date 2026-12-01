import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
F = os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv")

f = pd.read_csv(F)
paths = f[(f.survives_falsification == True) & (f.evidence_tier == "Tier3_其他")].copy()

it = pd.read_csv(D + "interactions.csv", skiprows=1, low_memory=False)
# 内源、人源、有中位 nM 的配对记录
eg = it[(it["Endogenous"] == True) &
        (it["Target Species"] == "Human") &
        (it["Original Affinity Median nm"].notna())].copy()
eg["lg"] = eg["Ligand Gene Symbol"].astype(str).str.upper()
eg["tg"] = eg["Target Gene Symbol"].astype(str).str.upper()

print("IUPHAR 人源内源有nM记录:", len(eg), " 唯一配体:", eg.lg.nunique())

# 先看配体 symbol 命中
path_lig = set(paths.ligand_symbol.str.upper())
hit_lig = path_lig & set(eg.lg)
print("\n72条涉及配体数:", len(path_lig), " IUPHAR能找到该配体:", len(hit_lig))
print("未命中配体:", sorted(path_lig - set(eg.lg)))

# 逐路径匹配（symbol 层面：单蛋白比受体symbol，复合物比任一亚基）
rows = []
for _, p in paths.iterrows():
    lig = p.ligand_symbol.upper()
    subunits = [s.upper() for s in str(p.receptor_subunit_symbols).split(";")]
    cand = eg[eg.lg == lig]
    if p.receptor_is_complex:
        m = cand[cand.tg.isin(subunits)]
    else:
        # 单蛋白：用 receptor gene symbol；falsifier 单蛋白受体 partner 是 uniprot，需取 symbol
        # 这里先用 target uniprot 精确匹配
        m = cand[cand["Target UniProt ID"] == p.receptor_partner]
    rows.append((p.path_id, p.ligand_symbol, p.receptor_partner,
                 bool(p.receptor_is_complex), len(m),
                 ";".join(sorted(m.tg.unique())) if len(m) else ""))

r = pd.DataFrame(rows, columns=["path_id", "ligand", "receptor", "complex", "n_records", "hit_targets"])
print("\n=== 匹配结果 ===")
print("有记录命中:", (r.n_records > 0).sum(), "/", len(r))
print(r[r.n_records == 0].to_string())
