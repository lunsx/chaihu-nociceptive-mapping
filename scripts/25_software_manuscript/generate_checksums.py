import hashlib
import os
import subprocess
from pathlib import Path

# Repository root is located relative to this file
# (scripts/25_software_manuscript/ -> repo root), not the local workstation.
REPO = Path(__file__).resolve().parents[2]
# Git executable: honour GIT_EXECUTABLE, otherwise rely on PATH `git`.
GIT = os.environ.get("GIT_EXECUTABLE", "git")

# All files tracked by git (-z does not escape non-ASCII filenames)
res = subprocess.run([GIT, "-C", str(REPO), "ls-files", "-z"],
                      capture_output=True, check=True)
tracked = [p.decode("utf-8") for p in res.stdout.split(b"\x00") if p]

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

rows = []
for rel in tracked:
    rel = rel.replace("\\", "/")
    # 清单文件无法包含自身的稳定哈希（自引用），排除自身
    if rel == "scripts/25_software_manuscript/checksums.csv":
        continue
    p = os.path.join(REPO, rel)
    rows.append({"file": rel,
                 "size_bytes": os.path.getsize(p),
                 "sha256": sha256(p)})

out = os.path.join(REPO, "scripts", "25_software_manuscript", "checksums.csv")
pd_df = __import__("pandas").DataFrame(rows)
pd_df.to_csv(out, index=False, encoding="utf-8-sig")
print("入仓文件数:", len(rows))
print("checksums.csv 已生成")
print("\n按顶层目录统计:")
top = pd_df.file.str.split("/").str[0]
print(top.value_counts())
