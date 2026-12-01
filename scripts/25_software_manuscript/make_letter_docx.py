import os
from pathlib import Path
from docx import Document
from docx.shared import Pt

base = str(Path(__file__).resolve().parents[2] / "manuscript")

# Cover Letter
txt = open(base + r"\Cover_Letter_Highlights_DECIMAP3.md", encoding="utf-8").read()
parts = txt.split("# Highlights")
letter = parts[0].replace("# Cover Letter", "").strip()
highlights = [l.strip()[2:] for l in parts[1].strip().split("\n") if l.strip().startswith("- ")]

d = Document(); d.styles["Normal"].font.name = "Times New Roman"; d.styles["Normal"].font.size = Pt(11)
d.add_heading("Cover Letter", level=1)
for para in letter.split("\n\n"):
    d.add_paragraph(para.replace("\n", " "))
d.save(os.path.join(base, "Cover_Letter_DECIMAP3.docx"))

h = Document(); h.styles["Normal"].font.name = "Times New Roman"; h.styles["Normal"].font.size = Pt(11)
h.add_heading("Highlights", level=1)
for line in highlights:
    h.add_paragraph(line, style="List Bullet")
h.save(os.path.join(base, "Highlights_DECIMAP3.docx"))
print("Cover letter 与 highlights docx 已生成")
