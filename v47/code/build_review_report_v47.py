# -*- coding: utf-8 -*-
"""Build Review_Report_v46_to_v47.docx (internal adversarial audit record)."""
import os
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v47_high_density"
OUT = os.path.join(ROOT, "Review_Report_v46_to_v47.docx")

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
r = p.add_run("Review Report — v46 → v47"); r.bold = True; r.font.size = Pt(18); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei"); r.font.color.rgb = RGBColor.from_string("1F4E79")
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Adversarial internal audit record — not for journal submission"); r.italic = True; r.font.size = Pt(10); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Date: 2026-12-27  |  Manuscript: An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"); r.font.size = Pt(9); r.font.name = "Microsoft YaHei"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")

heading("总体结论", size=13)
para("本轮以“学术死敌、必须拒稿”的视角重新核查 v46 英文主稿、中文阅读版、补充工作簿、图件、README 与源代码。审计发现 8 项可被审稿人直接用来质疑统计口径、模型定义或图表一致性的实质问题；全部问题已在本轮修稿中直接修复，并同步至英文主稿、中文阅读版、Table 1/2、Figures 4/5/6 图注、S1/S31/S37/S49、工作簿 README、综合 README、审稿报告与代码包。核心证据分级结论不变：0/9 基因同时满足标准（i）–（iii），ACTR2 为反面示例，标准（iv）不可检验；PARD6B 仍仅通过标准（iii），GSK3B 与 ARPC5 仍满足（i）与名义（ii）。")
para("最重要的两项修正：(1) Figure 5C 的全转录组排序统计量实际是“每基因均值差除以全部 spot 标准差”的未加权标准化差，而不是原始均值差；复算得全基因均值 −0.01370、SD 0.16232，MPscore 标准化差 +0.560 → z = 3.534、第 98.87 百分位；>5% 检出基因 z = 1.792、第 95.53 百分位，与稿件数值一致，因此是标签/定义错误而非结果错误，正文、图注与 Methods 已改为 standardized difference 并给出定义。(2) GSE44001 的 14 例记录直径 0 患者（5 IA2、9 IB1）全部无 DFS 事件删失，0 很可能是缺失值编码；v46 把其保留在主模型（n = 300）中，现改为完整病例主模型（n = 286，直径 > 0），将 n = 300 的直径 0 纳入模型与仅分期模型降为敏感性分析；PARD6B 完整病例校正 HR 1.549790（95% CI 1.194695–2.010428，P = 0.0009676），与 n = 300 敏感性结果（1.552116，P = 0.000981）一致，ARPC1B 完整病例校正 P = 0.167345 仍不显著。Figure 4D 旧图中 ITGB1 单变量 HR 1.111 来自 v8 旧表而不是 v47 源表，重绘为 v47 的 1.013954，并同步 3 个核心基因的 n = 286 校正点。")

heading("逐项审计与修稿记录", size=13)
rows = [
("1（重大）", "Figure 5C 与 Methods 将全基因排序统计量写成“unweighted malignant-minus-normal difference”，实际是标准化差",
 "排序用表 v41_ind_all_gene_malignant_normal_summary.csv 的 standardized_diff 为每基因均值差除以其全部 spot 标准差；v46 正文与 Methods 仅称 unweighted mean difference，未说明标准化。若审稿人复算原始均值差，会得到不同的 z 与百分位，构成统计定义不可复现的拒稿点。",
 "独立复算：55,099 基因 standardized_diff 均值 −0.01370、SD 0.16232；MPscore standardized_diff +0.560 → z = 3.534，percentile 98.87；13,895 个 >5% 检出基因 z = 1.792，percentile 95.53（与正文 98.9 / 95.5 一致）。MPscore 已按 spot 标准化（SD 1.00007），故原始差与标准化差同为 +0.560。英文与中文 Methods、结果段、Figure 5C 图注统一改为“unweighted standardized difference（各基因均值差除以其全部 spot 标准差）”；Figure 5C 轴标签已是 Unweighted standardized difference，无须重绘。"),
("2（重大）", "“epithelial-adjusted”被误用于 harmonic within-decile 估计",
 "v46 将受限十分位 2–8 的调和加权估计笼统称为 epithelial-adjusted estimate，但该估计只做上皮分层与加权，不做线性上皮回归；只有全切片 WLS 才含上皮协变量。方法学审稿人会要求区分 estimand。",
 "英文与中文统一改称：harmonic 估计 = “epithelial-stratified restricted-support descriptive estimand”；WLS 模型 = “linear epithelial adjustment / 线性上皮校正”。同步修改 Abstract、Results、Discussion、Methods、Figure 5D/6C 图注、Table 2 注与综述段落；不改变任何数值。"),
("3", "BH q 值分母写成 110 基因，实际为 95 个可评估基因",
 "v46 Methods、Table 2 注与 README 写 q across the 110-gene set，但 v39_MP110_CSCC_bulk_screen.csv 的 q110_random 是按 95 个可评估基因计算。PARD6B P = 1.1867e-9；m = 95 时 q = 1.1274e-7，m = 110 时会变成 1.3054e-7。",
 "英文与中文 Methods、Table 2 注、工作簿 README 与 S26 说明统一改为“BH q computed across the 95 evaluable genes of the 110-gene set / 在 110 基因家族的 95 个可评估基因中计算”。重算确认 q110_random 与 m = 95 的 BH 完全一致；筛选阳性基因集合及阈值结论不变。"),
("4", "SCC marker 相关性检验家族误写为 90 项，实际为 81 + 9 两套独立 BH 家族",
 "v46 Methods 写 10-gene × 9-compartment SCC marker panel 共 90 tests。实际源表是 v41_tcga_9genes_scc_marker_correlations.csv（9 个筛选阳性基因 × 9 区室 = 81 tests）与 v41_tcga_actr2_scc_marker_correlations.csv（ACTR2 × 9 区室 = 9 tests），两表分别做 BH；例如 ARPC1B macrophage p = 3.0048e-8，FDR = 1.216959e-6 = p × 81/2；ACTR2 neutrophil p = 2.6252e-5，FDR = 2.36e-4 = p × 9。",
 "英文与中文 Methods、工作簿 README S39 改为两个 family（81 tests 与 9 tests），各自家族内 BH。已核对现有 S39 与源表 FDR 一致，未改变任何显著性判定或分类。"),
("5（重大）", "GSE44001 主模型纳入 14 例直径 0 且全部无事件删失患者，主/敏感性模型主次颠倒",
 "v46 将 14 例记录直径 0（5 IA2、9 IB1；均无 DFS 事件删失，0 很可能是缺失值）保留在主校正模型（n = 300），把完整病例 n = 286 作为敏感性。审稿人会质疑把疑似缺失值编码放进主模型，且主模型 PARD6B 1.552 / P = 0.00098 的表述与“直径 0 为缺失编码”自相矛盾。",
 "改用完整病例主模型（直径 > 0；n = 286，38 events）：PARD6B HR 1.549790（95% CI 1.194695–2.010428，P = 0.0009676）；ARPC1B 1.306120（0.894026–1.908165，P = 0.167345）；CTNNB1 1.242574（P = 0.164911）；ITGB1 1.019157（P = 0.905580）；GSK3B 1.067224（P = 0.716032）；ACTR2 0.932695（P = 0.691099）。n = 300 直径 0 纳入为敏感性（PARD6B 1.552116，P = 0.000981；ARPC1B 1.314943，P = 0.155642），stage-only n = 300 保留为敏感性（PARD6B P = 0.000631；ARPC1B P = 0.047221）。同步修改英文/中文 Results、Table 1/2、Discussion、Methods、S1/S31/S37/S49、README 与 Figure 4D（重绘为 n = 286；同时修正旧图 ITGB1 单变量 1.111 → 1.013954）。"),
("6", "上皮含量差只写 +0.721，未区分深度重叠加权与未加权",
 "v46 写 epithelial content mean difference +0.721，但实际无权重差为 +0.770；审稿人若用原始 spot 均值复算会得 +0.770，认为报告选择性取数。",
 "独立复算 source_tables/v47_epithelial_content_difference.csv：深度重叠加权差 +0.720553，未加权差 +0.770397。英文与中文正文、Figure 6B 图注改为“depth-overlap-weighted +0.721; unweighted +0.770”，并在工作簿 README 记录源表。"),
("7", "Table 2 中 spot 水平 WLS/OLS 的 P 值可能被误读为标准判定输入",
 "Table 2 列出描述性空间 P 值，虽然 Methods 已说明不是 criterion inputs，但表内与注中未就近提示，拒稿审稿人可据此指控单切片 spot 推断。",
 "英文与中文 Table 2 注明确“spot-level WLS/OLS P values are descriptive spatial model summaries and were not criterion inputs / spot 水平 WLS/OLS P 值仅作描述性空间模型汇总，不是标准判定输入”；正文相应段同步。"),
("8", "Discussion 对 GSE44001 直径 0 的表述含糊（“仅作为敏感性事项保留”）",
 "v46 写“由于 0 很可能是缺失值编码，这一编码仅作为敏感性事项保留”，读者无法判断主模型到底是否包含这 14 例；与 n = 300 主模型表述叠加后形成内部矛盾。",
 "改为：14 例直径 0 患者被排除于主校正模型（n = 286）之外，另以敏感性模型保留（n = 300；表 S49）。同步中文 Discussion、Methods 与 Table 1。"),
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
para("复核：重建英文主稿、中文阅读版、Figure 4 与补充工作簿后运行 verify_v47.py，检查 8 项修稿的英文/中文措辞与新数值、Figure 4D 源表、S1/S31/S37/S49 数值、q 95 evaluable 与 81+9 SCC 家族描述、Table 2 注、所有正文 Table S 号存在性、所有 Python 脚本可编译、清单哈希与 zip 完整性。已确认 S4 的 “Leave-one-out 96-gene MPscore” 为 99 基因剔除 ITGB1/ARPC1B/ACTR2 后的正确结果，不是旧版残留。")
para("残余风险是真实的科学限制而非文字问题：独立切片只有一张、无供体重复；GSE44001 主模型样本量从 300 降至 286，虽 PARD6B 完整病例结果与敏感性一致，但事件数仍仅 38；PARD6B 无 ADC 发现集探针、未通过 bulk 平台敏感性；GSK3B 与 ARPC5 缺少独立生存与持续空间支持；所有数据观察性且未开展湿实验。任何审稿人若要求“证明 PARD6B 是已验证靶点”，本稿件只能回答现有公开数据不支持；这一边界已写入 Abstract、Discussion 与 Results。")
para("审计结论：按拒稿标准挑出的 8 项可修问题均已关闭并同步全部材料；剩余限制已在正文、中文阅读版与补充材料中如实披露。建议以 v47 作为下一轮对外版本。", bold=True)

doc.save(OUT)
print("saved", OUT)