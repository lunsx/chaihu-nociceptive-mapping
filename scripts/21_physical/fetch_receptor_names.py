import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import re
import ssl
import time
import urllib.request
import urllib.parse
import io

import pandas as pd

PROXY = "http://127.0.0.1:8902"
OUT = os.path.join(str(PATHS["work"]), "wp21_physical")
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
opener = urllib.request.build_opener(
    urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}),
    urllib.request.HTTPSHandler(context=ctx))

sc = pd.read_csv(OUT + r"\circulation_accessibility_scoring.csv")
accs = sc.loc[~sc.receptor_is_complex, "receptor_partner"].dropna().unique().tolist()
pat = re.compile(r"^[A-Z][0-9][A-Z0-9]{3}[0-9]$")
accs = [a for a in accs if pat.match(a)]
print("单蛋白受体数:", len(accs))

fields = "accession,gene_names"
frames = []
for i in range(0, len(accs), 25):
    batch = accs[i:i + 25]
    params = urllib.parse.urlencode({"accessions": ",".join(batch),
                                     "fields": fields, "format": "tsv"})
    url = "https://rest.uniprot.org/uniprotkb/accessions?" + params
    for attempt in range(5):
        try:
            with opener.open(url, timeout=120) as r:
                txt = r.read().decode("utf-8")
            frames.append(pd.read_csv(io.StringIO(txt), sep="\t"))
            break
        except Exception as e:
            time.sleep(2 * (attempt + 1))
    time.sleep(0.4)

m = pd.concat(frames, ignore_index=True).drop_duplicates("Entry")
m.to_csv(OUT + r"\receptor_gene_map.csv", index=False, encoding="utf-8-sig")
print("受体映射:", m.shape)
print(m.head(40).to_string(index=False))
