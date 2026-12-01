import json, urllib.request

PROXY = "http://127.0.0.1:8902"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}))

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(opener.open(req, timeout=90).read())

# CCR1 SINGLE PROTEIN = CHEMBL2413，第一页 binding 活性
a = get("https://www.ebi.ac.uk/chembl/api/data/activity?target_chembl_id=CHEMBL2413&assay_type=B&limit=100&format=json")
act = a["activities"]
print("activity 字段:", list(act[0].keys()))
print("total:", a["page_meta"]["total_count"])

# 收集所有 molecule id，看是否有名称字段
ids = sorted({x["molecule_chembl_id"] for x in act})
print("\n本页 molecule 数:", len(ids))
# 批量查 molecule 名称（前 60）
mid = ",".join(ids[:60])
m = get(f"https://www.ebi.ac.uk/chembl/api/data/molecule?molecule_chembl_id__in={mid}&format=json")
name_map = {x["molecule_chembl_id"]: x["pref_name"] for x in m["molecules"]}

# 找名称含 CCL5/RANTES 的
for x in act:
    nm = name_map.get(x["molecule_chembl_id"], "")
    if nm and ("CCL5" in nm.upper() or "RANTES" in nm.upper()):
        print("\n命中 CCL5:")
        print(json.dumps(x, indent=1)[:900])
        print("molecule name:", nm)
