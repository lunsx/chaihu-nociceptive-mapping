import json
import time
import urllib.parse
import urllib.request

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/126.0.0.0",
           "Accept": "application/json"}
BASE = "https://www.ebi.ac.uk/chembl/api/data"


def get(path, params):
    url = BASE + path + "?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            print("  retry", attempt + 1, exc)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("failed: " + url)


# 1. 搜索 EDNRA target
res = get("/target/search.json", {"q": "endothelin receptor type A"})
targets = res.get("targets", [])
print("target 搜索结果数:", len(targets))
ednra_id = None
for t in targets[:10]:
    pref = t.get("pref_name", "")
    org = t.get("organism", "")
    tid = t.get("target_chembl_id")
    components = t.get("target_components", [])
    genes = []
    for c in components:
        for syn in c.get("target_component_synonyms", []):
            if syn.get("syn_type") in ("GENE_SYMBOL", "GENE_SYMBOL_SUFFIX"):
                genes.append(syn.get("component_synonym"))
    print(f"  {tid} | {pref} | {org} | genes={set(genes)}")
    if "Human" in org and "EDNRA" in genes:
        ednra_id = tid

print("\n选定 EDNRA target:", ednra_id)
if ednra_id:
    # 2. 获取该 target 的 activity（binding），看 Kd 数据量与类型
    act = get("/activity.json", {
        "target_chembl_id": ednra_id,
        "limit": 100,
        "offset": 0,
    })
    print("activity 总数:", act.get("page_meta", {}).get("total_count"))
    types = {}
    for a in act.get("activities", []):
        st = a.get("standard_type")
        types[st] = types.get(st, 0) + 1
    print("本页 standard_type 分布:", types)
    # 看几条 Kd/Ki 样例
    kd_rows = [a for a in act.get("activities", [])
               if a.get("standard_type") in ("Kd", "Ki", "IC50")]
    print("\n亲和力数据样例（前8条）:")
    for a in kd_rows[:8]:
        print(" ", a.get("molecule_chembl_id"), a.get("standard_type"),
              a.get("standard_value"), a.get("standard_units"),
              "| assay:", a.get("assay_chembl_id"),
              "| relation:", a.get("standard_relation"))
