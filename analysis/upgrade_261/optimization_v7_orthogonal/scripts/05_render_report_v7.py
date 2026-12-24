# Render v7 Markdown report to styled HTML and PDF (PyMuPDF Story)
import os, re, html
import pymupdf

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal\06_integration"
md_path = os.path.join(root, "宫颈癌巨胞饮课题_261升级版_v7_蛋白与空间正交验证报告.md")
pdf_path = os.path.join(root, "宫颈癌巨胞饮课题_261升级版_v7_蛋白与空间正交验证报告.pdf")
html_path = os.path.join(root, "宫颈癌巨胞饮课题_261升级版_v7_蛋白与空间正交验证报告.html")
raw_pdf = pdf_path + ".raw.pdf"

lines = open(md_path, encoding="utf-8").read().splitlines()
out = []
i = 0

def inline(t):
    t = html.escape(t)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", t)
    return t

while i < len(lines):
    line = lines[i].rstrip()
    if not line.strip():
        i += 1
        continue
    if line.strip() == "<!-- pagebreak -->":
        out.append('<div style="page-break-before: always;"></div>')
        i += 1
        continue
    m = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line.strip())
    if m:
        src = m.group(2)
        i += 1
        while i < len(lines) and not lines[i].strip():
            i += 1
        cap = []
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#{1,4}\s|!\[|\||>)", lines[i].strip()):
            cap.append(lines[i].strip())
            i += 1
        block = f'<div class="figblock"><div class="figure"><img src="{src}"/></div>'
        if cap:
            block += f'<p class="figcap">{inline(" ".join(cap))}</p>'
        block += '</div>'
        out.append(block)
        continue
    if line.strip().startswith("|") and i + 1 < len(lines) and re.match(r"^\s*\|?[\s:|-]+\|?\s*$", lines[i + 1]):
        rows = []
        header = [c.strip() for c in line.strip().strip("|").split("|")]
        i += 2
        while i < len(lines) and lines[i].strip().startswith("|"):
            rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
        t = ["<table><thead><tr>"] + [f"<th>{inline(h)}</th>" for h in header] + ["</tr></thead><tbody>"]
        for r in rows:
            t.append("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>")
        t.append("</tbody></table>")
        out.append("".join(t))
        continue
    m = re.match(r"^(#{1,4})\s+(.*)$", line)
    if m:
        lvl = len(m.group(1))
        txt = inline(m.group(2))
        cls = "cover-title" if lvl == 1 else ""
        out.append(f'<h{lvl} class="{cls}">{txt}</h{lvl}>')
        i += 1
        continue
    if re.match(r"^\s*---+\s*$", line):
        out.append("<hr/>")
        i += 1
        continue
    if line.startswith(">"):
        q = []
        while i < len(lines) and lines[i].startswith(">"):
            q.append(inline(lines[i].lstrip("> ").rstrip()))
            i += 1
        out.append("<blockquote>" + "<br/>".join(q) + "</blockquote>")
        continue
    if re.match(r"^\s*[-*]\s+", line):
        items = []
        while i < len(lines) and re.match(r"^\s*[-*]\s+", lines[i]):
            items.append(inline(re.sub(r"^\s*[-*]\s+", "", lines[i]).rstrip()))
            i += 1
        out.append("<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>")
        continue
    if re.match(r"^\s*\d+\.\s+", line):
        items = []
        while i < len(lines) and re.match(r"^\s*\d+\.\s+", lines[i]):
            items.append(inline(re.sub(r"^\s*\d+\.\s+", "", lines[i]).rstrip()))
            i += 1
        out.append("<ol>" + "".join(f"<li>{x}</li>" for x in items) + "</ol>")
        continue
    para = [line.strip()]
    i += 1
    while i < len(lines) and lines[i].strip() and not re.match(r"^(#{1,4}\s|!\[|\||>|\s*[-*]\s+|\s*\d+\.\s+|---)", lines[i]) and not lines[i].strip().startswith("`"):
        para.append(lines[i].strip())
        i += 1
    out.append("<p>" + inline(" ".join(para)) + "</p>")

css = """
body { font-family: sans-serif; font-size: 9.1pt; line-height: 1.52; color: #1a1a1a; }
h1.cover-title { font-size: 15.4pt; color: #1F3864; margin-bottom: 4pt; line-height: 1.25; }
h2 { font-size: 12.4pt; color: #1F3864; margin-top: 13pt; margin-bottom: 6pt; border-bottom: 1px solid #ddd; padding-bottom: 2pt; page-break-after: avoid; }
h3 { font-size: 10.5pt; color: #2F5597; margin-top: 9pt; margin-bottom: 4pt; page-break-after: avoid; }
p { margin: 4pt 0; text-align: justify; }
ul, ol { margin: 4pt 0 4pt 17pt; }
li { margin: 2pt 0; text-align: left; }
table { border-collapse: collapse; width: 100%; margin: 5pt 0; font-size: 6.5pt; page-break-inside: avoid; }
tr { page-break-inside: avoid; }
th, td { border: 0.5pt solid #9a9a9a; padding: 2.5pt 3.5pt; vertical-align: top; }
th { font-weight: bold; background: #f2f5f9; }
blockquote { margin: 5pt 0; padding: 4pt 8pt; border-left: 3pt solid #999; background: #f7f7f7; font-size: 8.8pt; page-break-inside: avoid; }
code { font-family: monospace; font-size: 7.7pt; word-break: break-all; overflow-wrap: anywhere; }
td, th { overflow-wrap: anywhere; word-break: break-word; }
.figblock { page-break-inside: avoid; margin-bottom: 6pt; }
.figure { text-align: center; margin: 6pt 0 3pt 0; }
.figure img { width: 84%; }
.figcap { font-size: 8.4pt; margin: 2pt 0 4pt 0; text-align: justify; }
hr { border: none; border-top: 0.5pt solid #bbb; margin: 9pt 0; }
"""

body = "\n".join(out)
doc_html = f"<html><head><meta charset='utf-8'><style>{css}</style></head><body>{body}</body></html>"
standalone = f"""<!DOCTYPE html>
<html><head><meta charset='utf-8'><title>宫颈癌巨胞饮课题 v7 蛋白与空间正交验证报告</title><style>{css}</style></head><body>{body}</body></html>"""
open(html_path, "w", encoding="utf-8").write(standalone)

archive = pymupdf.Archive(root)
story = pymupdf.Story(html=doc_html, user_css="", archive=archive)
page_w, page_h = 595, 842
margin_l, margin_r, margin_t, margin_b = 38, 38, 38, 44
rect = pymupdf.Rect(margin_l, margin_t, page_w - margin_r, page_h - margin_b)
writer = pymupdf.DocumentWriter(raw_pdf)
more = 1
n_pages = 0
while more:
    dev = writer.begin_page(pymupdf.Rect(0, 0, page_w, page_h))
    more, _ = story.place(rect)
    story.draw(dev)
    writer.end_page()
    n_pages += 1
writer.close()

doc = pymupdf.open(raw_pdf)
n = doc.page_count
for idx, page in enumerate(doc):
    txt = f"{idx+1} / {n}   |   Cervical cancer macropinocytosis - v7 protein & spatial validation   |   2026-12-24"
    page.insert_text((margin_l, page_h - 23), txt, fontsize=6.8, color=(0.45, 0.45, 0.45))
del page
tmp = pdf_path + ".tmp"
doc.save(tmp, garbage=4, deflate=True)
doc.close()
del doc
try:
    os.replace(tmp, pdf_path)
    if os.path.exists(raw_pdf):
        os.remove(raw_pdf)
except PermissionError:
    print("PermissionError on replace; tmp saved at", tmp)
print("pages:", n, "size MB:", round(os.path.getsize(pdf_path if os.path.exists(pdf_path) else tmp) / 1024 / 1024, 2))