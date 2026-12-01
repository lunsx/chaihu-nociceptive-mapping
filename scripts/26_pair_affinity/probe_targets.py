import json, urllib.request

PROXY = "http://127.0.0.1:8902"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"https": PROXY, "http": PROXY}))

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(opener.open(req, timeout=90).read())

probes = {
    "CCR1": "P32246", "EGFR": "P00533", "CXCR4": "P61073", "IL18R1": "Q13478",
    "PDGFRA": "P16234", "KDR": "P35968", "TGFBR1": "P36897", "IL1R1": "P14778",
    "CXCR2": "P25025", "TNFRSF": "P25445",
}

for name, acc in probes.items():
    try:
        r = get(f"https://www.ebi.ac.uk/chembl/api/data/target?target_components__accession={acc}&format=json")
        ts = r["targets"]
        for t in ts:
            tid = t["target_chembl_id"]
            a = get(f"https://www.ebi.ac.uk/chembl/api/data/activity?target_chembl_id={tid}&assay_type=B&limit=1&format=json")
            n = a["page_meta"]["total_count"]
            print(f"{name:8s} {acc}  {tid:14s} {t['target_type']:16s} binding={n}")
    except Exception as e:
        print(name, acc, "ERROR", repr(e)[:80])
