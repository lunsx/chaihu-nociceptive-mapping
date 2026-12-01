import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import json
import ssl
import time
import urllib.request
import urllib.parse

import numpy as np
import pandas as pd

PROXY = "http://127.0.0.1:8902"
RAW_DIR = os.path.join(str(PATHS["work"]), "wp21_physical", "bindingdb_raw")
os.makedirs(RAW_DIR, exist_ok=True)

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
opener = urllib.request.build_opener(
    urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}),
    urllib.request.HTTPSHandler(context=ctx))

reg = pd.read_csv(os.path.join(str(PATHS["work"]), "wp19_registry", "candidate_registry.csv"))

# 单蛋白受体（可查 BindingDB）
single = reg.loc[~reg["receptor_is_complex"],
                 "receptor_partner"].unique().tolist()
complex_recs = reg.loc[reg["receptor_is_complex"],
                       "receptor_partner"].unique().tolist()
print(f"单蛋白受体 {len(single)} 个，复合物受体 {len(complex_recs)} 个")


def fetch(uniprot, retries=5):
    cache = os.path.join(RAW_DIR, uniprot + ".json")
    if os.path.exists(cache):
        return json.load(open(cache, encoding="utf-8"))
    params = urllib.parse.urlencode({"uniprot": uniprot})
    url = "https://www.bindingdb.org/rest/getLigandsByUniprots?" + params
    last = None
    for a in range(retries):
        try:
            with opener.open(url, timeout=120) as r:
                data = json.loads(r.read().decode("utf-8"))
            json.dump(data, open(cache, "w", encoding="utf-8"))
            return data
        except Exception as e:
            last = e
            time.sleep(2 * (a + 1))
    print(f"  {uniprot} 失败: {last}")
    return None


def parse_val(s):
    s = str(s).strip()
    if s and s[0] in (">", "<"):
        s = s[1:]
    try:
        return float(s)
    except ValueError:
        return np.nan


# 逐受体查询
summary_rows = []
for i, u in enumerate(single):
    data = fetch(u)
    n_ki = n_kd = n_ic = 0
    ki_vals, kd_vals = [], []
    if data:
        for a in data["getLindsByUniprotsResponse"]["affinities"]:
            v = parse_val(a["affinity"])
            t = a["affinity_type"]
            if t == "Ki":
                n_ki += 1
                if not np.isnan(v):
                    ki_vals.append(v)
            elif t == "Kd":
                n_kd += 1
                if not np.isnan(v):
                    kd_vals.append(v)
            elif t == "IC50":
                n_ic += 1
    # 优先 Kd，其次 Ki 作为平衡亲和力参考
    pool = kd_vals if kd_vals else ki_vals
    src = "Kd" if kd_vals else ("Ki" if ki_vals else "none")
    summary_rows.append({
        "receptor_partner": u,
        "n_Kd": n_kd, "n_Ki": n_ki, "n_IC50": n_ic,
        "affinity_source": src,
        "affinity_median_nM": np.median(pool) if pool else np.nan,
        "affinity_q25_nM": np.percentile(pool, 25) if pool else np.nan,
        "affinity_q75_nM": np.percentile(pool, 75) if pool else np.nan,
        "affinity_min_nM": np.min(pool) if pool else np.nan,
    })
    if (i + 1) % 25 == 0:
        print(f"  已查 {i+1}/{len(single)}")
    time.sleep(0.5)

summ = pd.DataFrame(summary_rows)
out = os.path.join(str(PATHS["work"]), "wp21_physical", "receptor_affinity_summary.csv")
summ.to_csv(out, index=False, encoding="utf-8-sig")

have = summ[summ["affinity_source"] != "none"]
print(f"\n单蛋白受体 {len(single)}，有实验亲和力 {len(have)}，"
      f"无记录 {len(summ)-len(have)}")
print("复合物受体（BindingDB 不可直接查）:", len(complex_recs))
print("已保存:", out)
