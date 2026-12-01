# -*- coding: utf-8 -*-
import sys, os, re
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

SRC = os.path.abspath(sys.argv[1])
OUT = os.path.abspath(sys.argv[2])
BASE = os.path.dirname(SRC)

lines = open(SRC, encoding="utf-8").read().split("\n")
doc = Document()
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(11)

def inline(p, text):
    text = re.sub(r"\\\((.*?)\\\)", r"\1", text)          # inline math 去标记
    parts = re.split(r"(\*\*[^*]+\*\*)", text)
    for part in parts:
        if part.startswith("**") and part.endswith("**"):
            r = p.add_run(part[2:-2]); r.bold = True
        else:
            p.add_run(part)

def split_cells(line):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [c.strip() for c in line.split("|")]

def is_sep(line):
    return bool(re.fullmatch(r"\|?[\s:\-|]+\|?", line.strip())) and "-" in line

i = 0
while i < len(lines):
    s = lines[i].strip()
    if not s:
        i += 1; continue

    # 表格
    if s.startswith("|") and i + 1 < len(lines) and is_sep(lines[i + 1]):
        header = split_cells(s)
        i += 2
        rows = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            rows.append(split_cells(lines[i].strip())); i += 1
        tbl = doc.add_table(rows=1, cols=len(header))
        tbl.style = "Light Grid Accent 1"
        for j, h in enumerate(header):
            cell = tbl.rows[0].cells[j]
            cell.paragraphs[0].text = ""
            run = cell.paragraphs[0].add_run(h); run.bold = True; run.font.size = Pt(9)
        for row in rows:
            cells = tbl.add_row().cells
            for j in range(len(header)):
                val = row[j] if j < len(row) else ""
                cells[j].paragraphs[0].text = ""
                run = cells[j].paragraphs[0].add_run(val); run.font.size = Pt(9)
        doc.add_paragraph()
        continue

    # 图片（整行）
    m = re.fullmatch(r"!\[(.*?)\]\((.*?)\)", s)
    if m:
        rel = m.group(2)
        img = rel if os.path.isabs(rel) else os.path.normpath(os.path.join(BASE, rel))
        if os.path.exists(img):
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.add_run().add_picture(img, width=Inches(6.2))
        i += 1; continue

    if s.startswith("### "):
        doc.add_heading(s[4:], level=2)
    elif s.startswith("## "):
        doc.add_heading(s[3:], level=1)
    elif s.startswith("# "):
        doc.add_heading(s[2:], level=0)
    elif s.startswith(r"\["):
        buf = [s.replace(r"\[", "")]
        while not s.endswith(r"\]"):
            i += 1; s = lines[i].strip(); buf.append(s.replace(r"\]", ""))
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(" ".join(b.strip() for b in buf if b.strip())); r.italic = True
    elif s.startswith("- "):
        doc.add_paragraph(s[2:], style="List Bullet")
    else:
        p = doc.add_paragraph(); inline(p, s)
    i += 1

os.makedirs(os.path.dirname(OUT), exist_ok=True)
doc.save(OUT)
print("saved:", OUT, "| paragraphs:", len(doc.paragraphs), "| tables:", len(doc.tables))
