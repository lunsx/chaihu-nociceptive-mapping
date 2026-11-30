from docx import Document
from docx.shared import Pt

base = r"C:\Users\Administrator\Desktop\草药\新选题_醋香附胁痛\计算分析\论文写作"

# Cover Letter
txt = open(base + r"\Cover_Letter_Highlights_DECIMAP3.md", encoding="utf-8").read()
parts = txt.split("# Highlights")
letter = parts[0].replace("# Cover Letter", "").strip()
highlights = [l.strip()[2:] for l in parts[1].strip().split("\n") if l.strip().startswith("- ")]

d = Document(); d.styles["Normal"].font.name = "Times New Roman"; d.styles["Normal"].font.size = Pt(11)
d.add_heading("Cover Letter", level=1)
for para in letter.split("\n\n"):
    d.add_paragraph(para.replace("\n", " "))
d.save(base + r"\Cover_Letter_DECIMAP3.docx")

h = Document(); h.styles["Normal"].font.name = "Times New Roman"; h.styles["Normal"].font.size = Pt(11)
h.add_heading("Highlights", level=1)
for line in highlights:
    h.add_paragraph(line, style="List Bullet")
h.save(base + r"\Highlights_DECIMAP3.docx")
print("Cover letter 与 highlights docx 已生成")
