import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import csv
import json
import time
import urllib.parse
import urllib.request

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/126.0.0.0",
           "Accept": "application/json"}
BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL252"


def get(path, params, retries=6):
    url = BASE + path + "?" + urllib.parse.urlencode(params)
    for a in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as exc:
            print("  retry", a + 1, exc)
            time.sleep(3 * (a + 1))
    raise RuntimeError("failed " + url)


all_acts = []
offset = 0
limit = 100
total = None
while True:
    res = get("/activity.json", {"target_chembl_id": TARGET,
                                 "limit": limit, "offset": offset})
    if total is None:
        total = res["page_meta"]["total_count"]
    acts = res.get("activities", [])
    all_acts.extend(acts)
    print(f"offset {offset}: +{len(acts)} (total {total})")
    offset += limit
    if offset >= total or not acts:
        break
    time.sleep(1)

print("\n下载 activity 总数:", len(all_acts))

# 统计 standard_type
types = {}
for a in all_acts:
    types[a.get("standard_type")] = types.get(a.get("standard_type"), 0) + 1
print("standard_type 分布:", types)

# 整理亲和力记录（仅数值型，单位 nM）
rows = []
for a in all_acts:
    st = a.get("standard_type")
    val = a.get("standard_value")
    if st in ("Kd", "Ki", "IC50", "EC50") and val is not None:
        rows.append({
            "molecule_chembl_id": a.get("molecule_chembl_id"),
            "assay_chembl_id": a.get("assay_chembl_id"),
            "standard_type": st,
            "standard_relation": a.get("standard_relation"),
            "standard_value": val,
            "standard_units": a.get("standard_units"),
            "assay_type": a.get("assay_type"),
            "pchembl_value": a.get("pchembl_value"),
        })
df = pd_sorted = sorted(rows, key=lambda x: (x["standard_type"],
                                             x["standard_value"]))
out_csv = os.path.join(str(PATHS["work"]), "chembl_ednra_activities.csv")
with open(out_csv, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("\n保存亲和力记录:", len(rows), "->", out_csv)

# Kd 子集统计（用于物理模型校准）
kd = [r for r in rows if r["standard_type"] == "Kd"
      and r["standard_units"] == "nM"]
ki = [r for r in rows if r["standard_type"] == "Ki"
      and r["standard_units"] == "nM"]
print(f"\nKd 记录 {len(kd)} 条, Ki 记录 {len(ki)} 条")
if kd:
    vals = [r["standard_value"] for r in kd]
    import numpy as np
    print("Kd(nM) 范围:", min(vals), "–", max(vals),
          "| 中位:", np.median(vals))
    print("\n最强 Kd 前10:")
    for r in kd[:10]:
        print(" ", r["molecule_chembl_id"], r["standard_relation"],
              r["standard_value"], "nM")
