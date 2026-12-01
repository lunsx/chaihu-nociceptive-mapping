import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import pandas as pd

D = os.path.join(str(PATHS["work"]), "wp26_pair_affinity")
it = pd.read_csv(D + "interactions.csv", skiprows=1, low_memory=False)

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
paths = f[(f.survives_falsification == True) & (f.evidence_tier == "Tier3_其他")].copy()

# 只看有中位 nM、人源、配体 gene symbol 可识别
h = it[(it["Target Species"] == "Human") &
       (it["Original Affinity Median nm"].notna())].copy()
h["lg"] = h["Ligand Gene Symbol"].astype(str).str.upper()

hits = []
for _, p in paths.iterrows():
    lig = p.ligand_symbol.upper()
    sub_syms = [s.upper() for s in str(p.receptor_subunit_symbols).split(";")]
    cand = h[h.lg == lig]
    for _, r in cand.iterrows():
        tgt_syms = str(r["Target Gene Symbol"]).upper().split("|")
        tgt_uniprot = str(r["Target UniProt ID"])
        ok = False
        if p.receptor_is_complex:
            ok = any(s in tgt_syms for s in sub_syms)
        else:
            ok = (tgt_uniprot == p.receptor_partner) or any(
                str(p.receptor_partner) == u for u in tgt_uniprot.split("|"))
        if ok:
            hits.append((p.path_id, p.ligand_symbol, r["Target Gene Symbol"],
                         r["Original Affinity Units"], r["Original Affinity Median nm"],
                         r["Ligand"], r["Target"]))

hh = pd.DataFrame(hits, columns=["path_id", "ligand", "target_sym", "type", "nM", "ligand_name", "target_name"])
print("IUPHAR 定量命中条数:", len(hh), " 涉及路径:", hh.path_id.nunique())
print(hh.to_string())
