import json, os, urllib.request

PROXY = "http://127.0.0.1:8902"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}))

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(opener.open(req, timeout=60).read())

# 1. IL18R1 accession -> targets
r = get("https://www.ebi.ac.uk/chembl/api/data/target?target_components__accession=Q13478&format=json")
print("target 对象字段:", list(r["targets"][0].keys()))
print(json.dumps(r["targets"], indent=1)[:1200])
for t in r["targets"]:
    print("TARGET:", t.get("target_chembl_id"), t["target_type"], t["pref_name"])

# 2. 该复合物 target 的 binding 活性（assay_type=B, D 直接关系），看是否有 IL-18
tid = r["targets"][0].get("target_chembl_id")
a = get(f"https://www.ebi.ac.uk/chembl/api/data/activity?target_chembl_id={tid}&assay_type=B&limit=100&format=json")
print("\nIL18 Receptor binding 活性数(前100):", a["page_meta"]["total_count"])
for x in a["activities"][:15]:
    print(x["molecule_chembl_id"], x["standard_type"], x["standard_value"], x["standard_units"],
          "pchembl:", x.get("pchembl_value"), "conf:", x.get("assay", {}).get("confidence_score"))
