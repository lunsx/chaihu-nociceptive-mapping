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

# ft_signal / ft_transmem are fetched only as a feature-level fallback for
# entries whose SUBCELLULAR LOCATION comment is absent; they are not written to
# the archived 6-column info table.
fields = ("accession,gene_names,protein_name,mass,cc_subcellular_location,"
          "length,ft_signal,ft_transmem")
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

# Feature-level fallback: when the CC location comment is missing, derive a
# location note from the signal-peptide / transmembrane features, labelled as
# feature-derived rather than a CC annotation. Entries with neither feature
# stay blank rather than being assigned a secreted/membrane call by default.
def _has(v):
    return isinstance(v, str) and v.strip() not in ("", "nan", "NaN")

def fallback_location(row):
    cc = row.get("Subcellular location [CC]")
    if _has(cc):
        return cc
    sig = row.get("Signal peptide")
    tm = row.get("Transmembrane")
    if _has(sig) and not _has(tm):
        return ("Signal peptide " + sig.split(";")[0].strip() +
                " (UniProt feature, secretion signal); no transmembrane feature; "
                "UniProtKB reviewed. Note: the UniProt entry carries no "
                "SUBCELLULAR LOCATION comment; this entry is derived from the "
                "signal-peptide feature rather than a CC location annotation.")
    if _has(tm):
        return ("Transmembrane feature " + tm.split(";")[0].strip() +
                " (UniProt feature); UniProtKB reviewed. Note: derived from "
                "the transmembrane feature rather than a CC location annotation.")
    return cc

up["Subcellular location [CC]"] = up.apply(fallback_location, axis=1)
# Drop the intermediate feature columns before writing the archived table.
for feat in ("Signal peptide", "Transmembrane"):
    if feat in up.columns:
        up = up.drop(columns=[feat])

up.to_csv(os.path.join(OUT, "ligand_uniprot_info.csv"),
          index=False, encoding="utf-8-sig")
pd.DataFrame({"invalid_uniprot": invalid}).to_csv(
    os.path.join(OUT, "invalid_uniprot_ids.csv"), index=False,
    encoding="utf-8-sig")
print("最终条目:", up.shape, "列:", up.columns.tolist())
print(up.head(3).to_string())
