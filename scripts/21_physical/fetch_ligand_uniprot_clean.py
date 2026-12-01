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

reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))
all_acc = reg["ligand_uniprot"].dropna().unique().tolist()
pat = re.compile(r"^[A-Z][0-9][A-Z0-9]{3}[0-9]$")
valid = [a for a in all_acc if pat.match(a)]
invalid = sorted(set(a for a in all_acc if not pat.match(a)))
print("总", len(all_acc), "合法", len(valid), "非法", invalid)

fields = "accession,gene_names,protein_name,mass,cc_subcellular_location,length"
frames = []
for i in range(0, len(valid), 25):
    batch = valid[i:i + 25]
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
            print(f"  批 {i} 重试 {attempt}: {e}")
            time.sleep(2 * (attempt + 1))
    time.sleep(0.4)

up = pd.concat(frames, ignore_index=True).drop_duplicates("Entry")
up.to_csv(os.path.join(OUT, "ligand_uniprot_info.csv"),
          index=False, encoding="utf-8-sig")
pd.DataFrame({"invalid_uniprot": invalid}).to_csv(
    os.path.join(OUT, "invalid_uniprot_ids.csv"), index=False,
    encoding="utf-8-sig")
print("最终条目:", up.shape, "列:", up.columns.tolist())
print(up.head(3).to_string())
