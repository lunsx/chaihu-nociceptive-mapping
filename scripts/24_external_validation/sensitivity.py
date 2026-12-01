import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import numpy as np
import pandas as pd

OUT = os.path.join(str(PATHS["work"]), "wp24_external")
sn_pct = pd.read_csv(OUT + r"\sn_pct.csv", index_col=0)
cd_pct = pd.read_csv(OUT + r"\cd45_pct.csv", index_col=0)
mouse_genes = set(sn_pct.index) | set(cd_pct.index)

def h2m(g):
    m = g[0].upper() + g[1:].lower()
    return m if m in mouse_genes else None

def det(mg, pct_df, th):
    if mg is None or mg not in pct_df.index:
        return False
    return pct_df.loc[mg].max() >= th

f = pd.read_csv(os.path.join(str(PATHS["work"]), "wp23_falsifier", "falsifier_results.csv"))
surv = f[f.survives_falsification]

records = []
for th in [0.01, 0.05, 0.10]:
    rec_flags, lig_flags = [], []
    for _, r in surv.iterrows():
        subs = str(r.receptor_subunit_symbols).split(";")
        mapped = [h2m(s) for s in subs]
        rec_ok = all(det(m, sn_pct, th) for m in mapped)
        rec_flags.append(rec_ok)
        lg = h2m(r.ligand_symbol)
        lig_ok = det(lg, sn_pct, th)
        if not lig_ok and lg is not None and lg in cd_pct.index:
            lig_ok = cd_pct.loc[lg].max() >= th
        lig_flags.append(lig_ok)
    rec_flags, lig_flags = np.array(rec_flags), np.array(lig_flags)
    records.append({
        "pct_threshold": th,
        "receptor_replication_rate": rec_flags.mean(),
        "ligand_local_source_rate": lig_flags.mean(),
        "complete_local_unit_rate": (rec_flags & lig_flags).mean(),
    })

sens = pd.DataFrame(records)
sens.to_csv(OUT + r"\threshold_sensitivity.csv", index=False, encoding="utf-8-sig")
print(sens.to_string(index=False))
