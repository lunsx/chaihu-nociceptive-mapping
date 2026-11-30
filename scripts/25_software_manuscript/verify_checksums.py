import hashlib
import os
import sys

import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
chk = pd.read_csv(os.path.join(os.path.dirname(__file__), "checksums.csv"))

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

bad, missing = [], []
for _, r in chk.iterrows():
    p = os.path.join(REPO, r.file)
    if not os.path.exists(p):
        missing.append(r.file)
        continue
    if sha256(p) != r.sha256:
        bad.append(r.file)

print("核对文件数:", len(chk))
print("缺失:", len(missing), " 哈希不符:", len(bad))
if missing:
    print("缺失文件:", missing[:10])
if bad:
    print("不符文件:", bad[:10])
if not bad and not missing:
    print("全部 checksum 通过")
sys.exit(1 if (bad or missing) else 0)
