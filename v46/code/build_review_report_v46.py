# -*- coding: utf-8 -*-
"""Build Review_Report_v45_to_v46.docx (internal adversarial audit record)."""
import os
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v46_high_density"
OUT = os.path.join(ROOT, "Review_Report_v45_to_v46.docx")

doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
for attr in ("left_margin", "right_margin"):
    setattr(sec, attr, Cm(1.6))
sec.top_margin = Cm(1.5); sec.bottom_margin = Cm(1.5)

style = doc.styles["Normal"]
style.font.name = "Microsoft YaHei"
style.font.size = Pt(9.5)
style._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")

def shade(cell, hexcolor):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd"); shd.set(qn("w:fill"), hexcolor); tcPr.append(shd)

def para(text, bold=False, size=9.5, color=None, space_after=4, align=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after)
    if align is not None:
        p.alignment = align
    r = p.add_run(text)
    r.bold = bold; r.font.size = Pt(size)
    r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    if color: r.font.color.rgb = RGBColor.from_string(color)
    return p

def heading(text, size=13, color="1F4E79", space_before=10):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(5)
    r = p.add_run(text); r.bold = True; r.font.size = Pt(size)
    r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    r.font.color.rgb = RGBColor.from_string(color)

# Title block
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Review Report — v45 → v46"); r.bold = True; r.font.size = Pt(18); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei"); r.font.color.rgb = RGBColor.from_string("1F4E79")
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Adversarial internal audit record — not for journal submission"); r.italic = True; r.font.size = Pt(10); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Date: 2026-12-27  |  Manuscript: An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"); r.font.size = Pt(9); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")

heading("总体结论", size=13)
para("本轮以“学术死敌、必须拒稿”的视角重新核查 v45 英文主稿、中文阅读版、补充工作簿、README 与关键脚本。审计发现 1 项足以单独导致拒稿的统计口径错误，以及 8 项方法透明度、表内一致性、样本量叙述和可复现性包装问题。全部问题已在本轮修稿中直接修复并同步至英文主稿、中文阅读版、S34、工作簿 README、README、打包清单与代码。核心证据分级结论（0/9 同时满足标准 i–iii；ACTR2 为反面示例；标准 iv 不可检验）不变；由于随机集合特异性不再成立，空间通路评分的正面表述被进一步收回，结论更保守而非更弱。")
para("统计口径错误的性质：v45 把一项随机集合零分布称为 96 基因集合，但旧脚本实际抽取的是 99 个基因；其抽样池并非全转录组，而是 1,253 基因导出矩阵中的 833 个非 MP、表达≥5% 基因，导致 z = 7.72、经验 P = 0.002 的“随机集合特异性”被面板选择人为放大。按独立切片全转录组 13,805 个非巨胞饮表达基因（>5% spot 检出）重算 500 个唯一 99 基因集后，深度加权 MPscore（+0.270）不优于按平均表达十分位匹配的随机集合（零分布均值 +0.194，SD 0.183，z = 0.42，上尾经验 P = 0.37）；未匹配零分布为 +0.022（SD 0.172，z = 1.44，P = 0.078）。因此旧结论必须撤回，不能保留为“支持性特异性证据”。")

heading("逐项审计与修稿记录", size=13)
rows = [
("1（重大）", "随机集合零分布误标为 96 基因且抽样池受限，特异性被高估",
 "旧脚本 calc_mp_random_null.py 第 53 行以 size=len(mp_ix)=99 抽样，却在输出字段与正文写 random96/96-gene sets；抽样池来自 1,253 基因导出矩阵（833 个非 MP 且 >5% 检出），不是 55,099 或 13,895 个全转录组基因。旧值 z = 7.72、P = 0.0020 是面板选择放大后的结果。审稿人可据此认定核心特异性分析不可复现，构成拒稿理由。",
 "按全切片 55,099×7,535 counts 重算：13,895 个 >5% 检出基因；MPscore 99 个基因中 90 个 >5% 检出；非巨胞饮随机池 13,805 个。500 个唯一 99 基因集，seed 20261225，未匹配与平均表达十分位匹配两套零分布。观察 +0.270；匹配均值 +0.194（SD 0.183，z = 0.42，P = 0.365）；未匹配均值 +0.022（SD 0.172，z = 1.44，P = 0.078）。撤回随机集合特异性声称；重写英文 P44、P64、P66、P69、P81 及中文 P48、P69、P71、P74、P86；重建 S34；新增 compute_v46_transcriptome_random_null.R、compute_v46_overlap_weights.py、v46_mp_distribution_stats.csv、v46_transcriptome_random99_summary.csv、v46_spot_weights.csv。"),
("2", "Table 1 TCGA-CESC 样本量口径不完整",
 "正文写 303 primary tumours for expression/CNV/TME、301 for miRNA，未区分 CNV n = 290、promoter methylation n = 302，读者会把 303 误读为所有组学层的可用样本量。",
 "英文与中文 Table 1 改为 303 for expression and TME, 290 for copy-number and 302 for promoter methylation; 301 for miRNA，并保留 CSCC/ADC/other 与随访/删失说明。"),
("3", "Figure 2D 图注删失算术表述自相矛盾",
 "“n = 217 informative ... 227 with follow-up and 10 zero-time censored records excluded” 把排除后与排除前混写；ADC 同样写 43 with follow-up and 2 excluded 却标 n = 41。",
 "英文与中文图注改为：227 with follow-up; 10 zero-time censored records excluded, leaving 217 informative；ADC 改为 43 with follow-up; 2 excluded, leaving 41 informative。"),
("4", "SLC38A7 生存模型措辞与 P 值不符",
 "v45 写 borderline in both models，但 Model B P = 0.0495 已名义低于 0.05；Model A P = 0.0501 才是 borderline。",
 "英文改为 borderline in Model A (P = 0.0501) and nominally below 0.05 in Model B (P = 0.0495)；中文同步为“模型 A 中处于临界……模型 B 中名义低于 0.05”。"),
("5", "OLS 估计归属不清，易与 Figure 6C/Table S6 冲突",
 "v45 仅写 the depth-adjusted decile-fixed-effect OLS estimate was +0.339，未说明是 restricted deciles 2–8；未并列 all-spot OLS +0.262 与 all-spot WLS epithelial −0.188。",
 "英文与中文改为明确 restricted deciles 2–8 OLS +0.339、restricted WLS +0.239，同时补 all-spot decile-FE OLS +0.262（95% CI 0.190–0.333）与 all-spot depth-overlap WLS with linear epithelial adjustment −0.188（SE 0.031）。"),
("6", "Table 2 注引用错误的补充表",
 "Table 2 注写 ADC extended k was gene-specific (1–3; Tables S42 and S43)，其中 S42 是 bulk platform sensitivity，不是 ADC 扩展 k。",
 "英文与中文 Table 2 注改为 Table S43。"),
("7", "CODE_MANIFEST 功能描述与实际文件不符",
 "Data/Code Availability 声称 CODE_MANIFEST “mapping each figure panel and table to its script”，实际列只有 relative_path、bytes、sha256，没有任何 panel/table→script 映射。",
 "英文与中文 Data/Code Availability 改为 “listing packaged files with byte sizes and SHA-256 checksums”；保留 Zenodo concept DOI 与 GitHub 地址。"),
("8", "重叠权重估计未披露 L2 正则化",
 "Methods 只写 logistic model of malignancy on standardized log nCount, log nFeature, their squares and their interaction，实际 sklearn LogisticRegression(C=1.0, solver='lbfgs') 使用 L2 正则化，影响重叠权重可复现性。",
 "英文 Methods 与中文 P86 补 “L2-regularized logistic model (C = 1.0)”；新增 compute_v46_overlap_weights.py 与 v46_spot_weights.csv；README 记录权重生成。"),
("9", "v46 代码包残留旧版正文模块与旧随机零分布输出",
 "直接复制 v45 code 会把 v39–v45 content 模块、旧审稿报告 builder、旧 panel random96 代码与统计（z = 7.72）带入 v46 包；审稿人若浏览代码会看到与稿件冲突的旧输出。",
 "从 v46 包移除已被取代的旧 draft/review/package/verify 脚本；compute_v41_key_fixes.py 中旧的 panel random96 块删除并指向新脚本；旧 v41_mp_distribution_stats.csv 从 source_tables 移除；工作簿 README 与中文阅读版版本说明更新至 v46。"),
]
table = doc.add_table(rows=1, cols=4)
table.alignment = WD_TABLE_ALIGNMENT.CENTER
table.style = "Table Grid"
hdr = table.rows[0].cells
for c, txt in zip(hdr, ["#", "问题", "审计发现与拒稿风险", "修稿动作与证据/位置"]):
    c.text = ""
    p = c.paragraphs[0]; r = p.add_run(txt); r.bold = True; r.font.size = Pt(9); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei"); r.font.color.rgb = RGBColor.from_string("FFFFFF")
    shade(c, "1F4E79")
widths = [Cm(1.3), Cm(4.2), Cm(9.0), Cm(12.0)]
for i, (a, b, c, d) in enumerate(rows, 1):
    cells = table.add_row().cells
    for j, val in enumerate([a, b, c, d]):
        cells[j].text = ""
        p = cells[j].paragraphs[0]
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run(val); r.font.size = Pt(8.5); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
        if j == 0: r.bold = True
    if i % 2 == 0:
        for cc in cells: shade(cc, "EDF3F8")
for row in table.rows:
    for j, w in enumerate(widths):
        row.cells[j].width = w

heading("复核与残余风险", size=13)
para("复核：重建英文主稿、中文阅读版与补充工作簿后运行 verify_v46.py，检查摘要 196 词、0/9 结论、Table 1 样本量、图 2D 删失算术、SLC38A7 措辞、restricted/all-spot OLS/WLS 数值、S34 新零分布、S42/S43 引用、CODE_MANIFEST 描述、中文同步、所有 Python 脚本可编译、清单哈希与 zip 完整性。")
para("残余风险是真实的科学限制而非文字问题：独立切片只有一张、无供体重复；随机集合零分布转负意味着深度加权 MPscore 不能作为通路特异性证据；未加权全基因百分位仅作描述；所有数据观察性且未开展湿实验。任何审稿人若再要求“证明 MPscore 的 pathway-specific 活性”，本稿件只能回答现有数据不支持；这正是本稿作为阴性证据分级审计的结论边界。")
para("审计结论：按拒稿标准挑出的可修问题已全部关闭；剩余限制已在正文、中文阅读版与补充材料中如实披露。建议以 v46 作为下一轮对外版本。", bold=True)

doc.save(OUT)
print("saved", OUT)