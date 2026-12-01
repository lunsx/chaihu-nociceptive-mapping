import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import time
import json
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "Mozilla/5.0 (research; contact: local)"}


def fetch(url, retries=5):
    for a in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8")
        except Exception as exc:
            print("  retry", a + 1, exc)
            time.sleep(4 * (a + 1))
    raise RuntimeError("failed " + url)


def esearch(term, retmax=40):
    q = urllib.parse.urlencode({"db": "gds", "term": term,
                                "retmax": retmax, "retmode": "json"})
    data = json.loads(fetch(EUTILS + "/esearch.fcgi?" + q))
    return data["esearchresult"].get("idlist", [])


def esummary(ids):
    if not ids:
        return []
    q = urllib.parse.urlencode({"db": "gds", "id": ",".join(ids),
                                "retmode": "json"})
    data = json.loads(fetch(EUTILS + "/esummary.fcgi?" + q))
    out = []
    for i in ids:
        rec = data["result"].get(i)
        if rec:
            out.append(rec)
    return out


queries = [
    '("endothelin-1"[Title] OR "endothelin 1"[Title]) AND '
    '(neuron OR sensory OR ganglion OR nociceptor OR pain)',
    'endothelin AND (dorsal root ganglion OR nociceptor OR sensory neuron)',
    'endothelin receptor antagonist AND (pain OR neuron OR ganglion)',
]

seen = {}
for q in queries:
    print("\nQUERY:", q)
    ids = esearch(q)
    print("  hits:", len(ids))
    time.sleep(4)
    for rec in esummary(ids):
        acc = rec.get("accession", "")
        if acc in seen:
            continue
        seen[acc] = {
            "accession": acc,
            "title": rec.get("title", ""),
            "summary": rec.get("summary", "")[:300],
            "gdsType": rec.get("gdsType", ""),
            "n_samples": rec.get("n_samples", ""),
            "pubdate": rec.get("pubdate", ""),
        }
    time.sleep(4)

out = list(seen.values())
print("\n\n========== 去重后数据集:", len(out), "==========")
for r in out:
    print(f"\n{r['accession']} | {r['gdsType']} | n={r['n_samples']} | "
          f"{r['pubdate']}")
    print("  ", r["title"])
with open(os.path.join(str(PATHS["work"]), "geo_endothelin_hits.json"), "w",
          encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print("\nsaved geo_endothelin_hits.json")
