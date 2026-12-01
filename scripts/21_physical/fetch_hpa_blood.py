import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import ssl
import time
import urllib.request
import io

import pandas as pd

PROXY = "http://127.0.0.1:8902"
OUT = os.path.join(str(PATHS["work"]), "wp21_physical")
CACHE = os.path.join(OUT, "hpa_tsv")
os.makedirs(CACHE, exist_ok=True)
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
opener = urllib.request.build_opener(
    urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}),
    urllib.request.HTTPSHandler(context=ctx))

reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))
genes = reg[["ligand_ensembl", "ligand_symbol"]].drop_duplicates(
    "ligand_ensembl").values.tolist()
print("配体基因数:", len(genes))

IM_COL = "Blood concentration - Conc. blood IM [pg/L]"
MS_COL = "Blood concentration - Conc. blood MS [pg/L]"
rows = []
for i, (ens, sym) in enumerate(genes):
    cache = os.path.join(CACHE, ens + ".tsv")
    txt = None
    if os.path.exists(cache):
        txt = open(cache, encoding="utf-8").read()
    else:
        url = f"https://www.proteinatlas.org/{ens}.tsv"
        for attempt in range(5):
            try:
                with opener.open(url, timeout=120) as r:
                    txt = r.read().decode("utf-8")
                open(cache, "w", encoding="utf-8").write(txt)
                break
            except Exception as e:
                time.sleep(2 * (attempt + 1))
        time.sleep(0.3)
    im = ms = None
    if txt:
        try:
            d = pd.read_csv(io.StringIO(txt), sep="\t")
            if IM_COL in d.columns:
                im = d[IM_COL].iloc[0]
            if MS_COL in d.columns:
                ms = d[MS_COL].iloc[0]
        except Exception:
            pass
    rows.append({"ligand_ensembl": ens, "ligand_symbol": sym,
                 "blood_IM_pg_per_L": im, "blood_MS_pg_per_L": ms})
    if (i + 1) % 50 == 0:
        print(f"  已查 {i+1}/{len(genes)}")

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "ligand_blood_concentration.csv"),
           index=False, encoding="utf-8-sig")
n_im = res["blood_IM_pg_per_L"].notna().sum()
n_ms = res["blood_MS_pg_per_L"].notna().sum()
print(f"\n完成 {len(res)}：免疫分析有值 {n_im}，质谱有值 {n_ms}")
