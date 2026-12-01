# LEGACY early converter. The current build uses md_to_docx2.py (CLI:
# `python md_to_docx2.py input.md output.docx`). Kept for traceability only.
import os
import re
from pathlib import Path
from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

_repo = Path(__file__).resolve().parents[2]
SRC = str(_repo / "manuscript" / "Manuscript_DECIMAP3_CMPB.md")
OUT = str(_repo / "manuscript" / "Manuscript_DECIMAP3_CMPB.docx")

lines = open(SRC, encoding="utf-8").read().split("\n")
doc = Document()
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(11)

def add_runs(p, text):
    # 处理 **bold**
    parts = re.split(r"(\*\*[^*]+\*\*)", text)
    for part in parts:
        if part.startswith("**") and part.endswith("**"):
            r = p.add_run(part[2:-2]); r.bold = True
        else:
            part = re.sub(r"\\\((.*?)\\\)", r"\1", part)  # 内联公式去标记
            p.add_run(part)

i = 0
while i < len(lines):
    ln = lines[i]
    s = ln.strip()
    if not s:
        i += 1; continue
    if s.startswith("### "):
        doc.add_heading(s[4:], level=2)
    elif s.startswith("## "):
        doc.add_heading(s[3:], level=1)
    elif s.startswith("# "):
        h = doc.add_heading(s[2:], level=0)
    elif s.startswith(r"\["):
        # 公式块，收集到 \]
        buf = [s.replace(r"\[", "")]
        while not s.endswith(r"\]"):
            i += 1; s = lines[i].strip(); buf.append(s.replace(r"\]", ""))
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(" ".join(b.strip() for b in buf if b.strip())); r.italic = True
    elif s.startswith("- "):
        doc.add_paragraph(s[2:], style="List Bullet")
    else:
        p = doc.add_paragraph(); add_runs(p, s)
    i += 1

doc.save(OUT)
print("Word 已生成，段落数:", len(doc.paragraphs))
