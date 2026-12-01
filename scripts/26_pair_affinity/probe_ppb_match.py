import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
ppb = pd.read_excel(D + "PPB-Affinity.xlsx")
ppb["ln"] = ppb["Ligand Name"].astype(str).str.upper()
ppb["rn"] = ppb["Receptor Name"].astype(str).str.upper()

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
paths = f[(f.survives_falsification == True) & (f.evidence_tier == "Tier3_其他")].copy()

# 名称别名关键词（基因符号/常见名），用于在 ppb 的 ligand/receptor 名称里做包含匹配
alias = {
    "IL18": ["INTERLEUKIN-18", "INTERLEUKIN 18", "IL-18", "IL18"],
    "IL1B": ["INTERLEUKIN-1", "INTERLEUKIN 1", "IL-1", "IL1 BETA", "IL-1BETA"],
    "PDGFB": ["PDGF", "PLATELET-DERIVED GROWTH"],
    "VEGFA": ["VASCULAR ENDOTHELIAL GROWTH", "VEGF"],
    "VEGFB": ["VEGF"],
    "TGFB1": ["TRANSFORMING GROWTH FACTOR", "TGF-BETA", "TGF BETA"],
    "TGFB3": ["TRANSFORMING GROWTH FACTOR", "TGF-BETA", "TGF BETA"],
    "GDF2": ["BMP-9", "BMP9", "GROWTH DIFFERENTIATION FACTOR 2"],
    "CCL5": ["CCL5", "RANTES"],
    "APOE": ["APOLIPOPROTEIN E", "APO-E", "APOE"],
    "ADM": ["ADRENOMEDULLIN"],
    "AGRN": ["AGRIN"],
}

def keys_for(sym):
    base = [sym.upper()]
    base += alias.get(sym, [])
    return sorted(set(base))

hit_rows = []
for _, p in paths.iterrows():
    lk = keys_for(p.ligand_symbol)
    sub_syms = [s.upper() for s in str(p.receptor_subunit_symbols).split(";")]
    # 配体名命中（无论在 ligand 还是 receptor 列，PPI 方向可能相反）
    lmask = ppb.ln.apply(lambda s: any(k in s for k in lk)) | ppb.rn.apply(lambda s: any(k in s for k in lk))
    # 受体名命中：任一亚基符号
    rmask = ppb.ln.apply(lambda s: any(k in s for k in sub_syms)) | ppb.rn.apply(lambda s: any(k in s for k in sub_syms))
    m = ppb[lmask & rmask]
    hit_rows.append((p.path_id, p.ligand_symbol, p.receptor_partner, len(m)))

r = pd.DataFrame(hit_rows, columns=["path_id", "ligand", "receptor", "n_ppb"])
print("PPB-Affinity 命中路径数:", (r.n_ppb > 0).sum(), "/", len(r))
print(r[r.n_ppb > 0].to_string())
print("\n未命中:", r[n_ppb := r.n_ppb == 0].shape[0])
