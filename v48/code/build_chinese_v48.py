# -*- coding: utf-8 -*-
"""Build the v48 Chinese reading version from translated blocks and v44 source files."""
import os, sys
from docx import Document
from docx.shared import Pt, Inches, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

CODE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(CODE)
FIG = os.path.join(ROOT, "figures_main")
EN_DOCX = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v48_strict.docx")
OUT = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v48_中文阅读版.docx")
V40_CN = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v40_high_density\Cervical_Cancer_Macropinocytosis_Biomolecules_v40_中文阅读版.docx"

sys.path.insert(0, CODE)
from v48_cn_part1 import BLOCKS_1
from v48_cn_part2 import BLOCKS_2, TABLE1_CN, TABLE2_CN
from v48_cn_part3 import BLOCKS_3

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.left_margin = sec.right_margin = Cm(2.2)
sec.top_margin = sec.bottom_margin = Cm(2.0)

def set_font(style, name="Times New Roman", east="宋体", size=10.5, bold=False, color=None):
    style.font.name = name
    style.font.size = Pt(size)
    style.font.bold = bold
    if color:
        style.font.color.rgb = color
    rpr = style._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts"); rpr.append(rfonts)
    rfonts.set(qn("w:eastAsia"), east)

normal = doc.styles["Normal"]
set_font(normal, size=10.5)
normal.paragraph_format.line_spacing = 1.32
normal.paragraph_format.space_after = Pt(5)
h1 = doc.styles["Heading 1"]
set_font(h1, name="Arial", east="微软雅黑", size=14, bold=True, color=RGBColor(0x1F, 0x3B, 0x57))
h1.paragraph_format.space_before = Pt(14); h1.paragraph_format.space_after = Pt(6)
h2 = doc.styles["Heading 2"]
set_font(h2, name="Arial", east="微软雅黑", size=12, bold=True, color=RGBColor(0x1F, 0x3B, 0x57))
h2.paragraph_format.space_before = Pt(10); h2.paragraph_format.space_after = Pt(4)

def shade(par, hexcolor):
    pPr = par._p.get_or_add_pPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), hexcolor)
    pPr.append(shd)

def add_par(text, size=10.5, bold=False, color=None, align=None, italic=False, space_after=5):
    p = doc.add_paragraph()
    run = p.add_run(text)
    run.font.size = Pt(size); run.bold = bold; run.italic = italic
    if color:
        run.font.color.rgb = color
    if align is not None:
        p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    return p

def cell_shade(cell, hexcolor):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), hexcolor)
    tcPr.append(shd)

def set_col_widths(table, widths):
    table.autofit = False
    for row in table.rows:
        for idx, w in enumerate(widths):
            row.cells[idx].width = Inches(w)

def repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    tblHeader = OxmlElement("w:tblHeader"); tblHeader.set(qn("w:val"), "true")
    trPr.append(tblHeader)

def add_table(data, widths, font_size=8.0, header_fill="DCE6F1"):
    table = doc.add_table(rows=len(data), cols=len(data[0]))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for r, rowdata in enumerate(data):
        for c, val in enumerate(rowdata):
            cell = table.cell(r, c)
            cell.text = ""
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(1)
            p.paragraph_format.line_spacing = 1.05
            run = p.add_run(str(val))
            run.font.size = Pt(font_size)
            run.font.name = "Times New Roman"
            run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "宋体")
            if r == 0:
                run.bold = True
                cell_shade(cell, header_fill)
    set_col_widths(table, widths)
    repeat_header(table.rows[0])
    return table

def add_figure(fname, caption):
    path = os.path.join(FIG, fname)
    assert os.path.exists(path), path
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6); p.paragraph_format.space_after = Pt(3)
    p.add_run().add_picture(path, width=Inches(6.3))
    cp = add_par(caption, size=9, color=RGBColor(0x33, 0x33, 0x33), space_after=10)
    cp.paragraph_format.line_spacing = 1.15

# abbreviation map from v40 Chinese docx
v40 = Document(V40_CN)
abbr_map = {r.cells[0].text.strip(): (r.cells[0].text.strip(), r.cells[1].text.strip()) for r in v40.tables[2].rows[1:]}
v41 = Document(EN_DOCX)
ABBR = [list(abbr_map.get(r.cells[0].text.strip(), (r.cells[0].text.strip(), r.cells[1].text.strip()))) for r in v41.tables[2].rows[1:]]
REFS = [p.text.strip() for p in v41.paragraphs if p.style.name == "MDPI_8.1_references" and p.text.strip()]

blocks = BLOCKS_1 + BLOCKS_2 + BLOCKS_3
table_no = 0
for b in blocks:
    kind = b[0]
    if kind == "note":
        add_par(b[1], size=9, color=RGBColor(0x66, 0x66, 0x66), align=WD_ALIGN_PARAGRAPH.CENTER, space_after=1)
    elif kind == "article_type":
        add_par(b[1], size=9.5, color=RGBColor(0x66, 0x66, 0x66), space_after=1)
    elif kind == "title":
        p = add_par(b[1], size=18, bold=True, color=RGBColor(0x1F, 0x3B, 0x57), align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8)
    elif kind == "authors":
        add_par(b[1], size=11, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=3)
    elif kind == "affiliation":
        add_par(b[1], size=9, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=1)
    elif kind == "abstract":
        p = add_par(b[1], size=10, space_after=6)
        p.paragraph_format.left_indent = Cm(0.3); p.paragraph_format.right_indent = Cm(0.3)
        shade(p, "F2F5F9")
    elif kind == "keywords":
        add_par(b[1], size=10, bold=False, space_after=10)
    elif kind == "h1":
        doc.add_heading(b[1], level=1)
    elif kind == "h2":
        doc.add_heading(b[1], level=2)
    elif kind == "p":
        add_par(b[1])
    elif kind == "figure":
        add_figure(b[1], b[2])
    elif kind == "table":
        table_no += 1
        cp = add_par(b[1], size=9.5, bold=True, space_after=3)
        cp.paragraph_format.keep_with_next = True
        if table_no == 1:
            add_table(TABLE1_CN, [1.15, 1.75, 1.85, 1.9], font_size=7.8)
        else:
            add_table(TABLE2_CN, [0.95, 1.55, 1.55, 1.45, 1.2], font_size=7.6)
        add_par("", size=2, space_after=2)
    elif kind == "table_note":
        add_par(b[1], size=8, color=RGBColor(0x44, 0x44, 0x44), space_after=10)

# abbreviations table
add_table([["缩写", "全称"]] + ABBR, [1.1, 5.2], font_size=8.5)
add_par("", size=2, space_after=4)

doc.add_heading("参考文献", level=1)
for ref in REFS:
    add_par(ref, size=8.5, space_after=2)

doc.save(OUT)
print("saved", OUT)
print("paras", len([p for p in doc.paragraphs if p.text.strip()]), "tables", len(doc.tables), "inline", len(doc.inline_shapes), "refs", len(REFS))