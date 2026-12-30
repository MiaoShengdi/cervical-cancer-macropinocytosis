# -*- coding: utf-8 -*-
"""Build Review_Report_v47_to_v48.docx (figure-style revision record)."""
import os
from docx import Document
from docx.shared import Pt, RGBColor
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v48_high_density"
OUT = os.path.join(ROOT, "Review_Report_v47_to_v48.docx")

doc = Document()
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Pt(50)
sec.top_margin = sec.bottom_margin = Pt(45)


def heading(text, size=12):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold = True
    r.font.size = Pt(size)
    r.font.name = "Microsoft YaHei"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    r.font.color.rgb = RGBColor.from_string("1F4E79")
    return p


def para(text, bold=False):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.size = Pt(9.5)
    r.font.name = "Microsoft YaHei"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    r.bold = bold
    p.paragraph_format.space_after = Pt(4)
    return p


def bullet(text):
    p = doc.add_paragraph(style="List Bullet")
    r = p.add_run(text)
    r.font.size = Pt(9.5)
    r.font.name = "Microsoft YaHei"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    p.paragraph_format.space_after = Pt(3)
    return p


p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.LEFT
r = p.add_run("Review Report — v47 → v48（图 5、图 6 视觉风格统一）")
r.bold = True
r.font.size = Pt(18)
r.font.name = "Microsoft YaHei"
r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
r.font.color.rgb = RGBColor.from_string("1F4E79")

para("性质：本轮为纯呈现层修改（图件视觉风格统一），不涉及任何数据、模型、统计量、阈值、结论或正文科学表述的改变。")

heading("一、视觉审稿指出的问题")
bullet("图 5 与图 6 与主图 1–4、7 的视觉语言不一致：图 5 使用低饱和灰蓝/珊瑚色（#A9BDCB、#D98C6E 等）、6.4 pt 基础字号和 12 pt 面板字母；主图统一采用 7.2 in 宽画布、7.0/6.2/5.8 pt 字号层级和蓝 #2F6B8A / 橙 #C45A3C / 青 #2A9D8F / 紫 #7B4FA0 色板。")
bullet("图 6 的面板 A 散点 alpha 仅 0.18、面板 B 小提琴图填充 alpha 0.32，整体偏淡；图 6C 的 WLS 标签仍写 “WLS + epithelial (all spots)”，图 5D 图例仍写 “Epithelial-adjusted WLS”，与 v47 正文统一后的 “linear epithelial adjustment / 线性上皮校正” 术语不完全一致。")
bullet("图 5A 中 ITGB1 的箱线图因 Normal 79.1%、Malignant 75.8% 的 spot 恰好位于 z 分数地板（−0.4748），四分位距为 0，箱体压缩成一条横线，视觉上容易被误读为数据缺失。")
bullet("图 5 的面板字母采用相对坐标偏移（12 pt），图 6 采用固定列坐标（11 pt），两者与图 1–4、7 的面板字母位置/字号不统一。")

heading("二、修稿措施")
bullet("新增 build_fig5_v48.py 与 build_fig6_v48.py，直接从与 v47 相同的源表/外部数据重绘 Figure 5 和 Figure 6；画布宽度统一为 7.2 in，采用与主图一致的字号层级、0.6 pt 轴线、去顶右脊线、11 pt 固定列面板字母和统一色板（#2F6B8A、#C45A3C、#2A9D8F、#7B4FA0、#8D99AE、#D9A441）。")
bullet("Figure 5A 保留全部箱线图统计量，不改变数据或分位数；仅在 ITGB1 下方加注 “76–79% at floor”（精确值：Normal 79.09%，Malignant 75.78%），说明箱体压平是 z 分数地板所致，不是缺失。")
bullet("Figure 5B/D 与 Figure 6C/D 的点位、区间、模型数值全部逐一沿用 v47 源值与硬编码常数；仅将标记、填充透明度、线宽、字号与颜色映射调整为主图风格。Figure 6A 散点 alpha 0.18 → 0.30、点径 2.2 → 2.0；Figure 6B 小提琴填充 alpha 0.32 → 0.30 并增加同色 0.6 pt 边线。")
bullet("统一图内术语：Figure 5D 图例改为 “Linear epithelial-adjusted WLS”，Figure 6C 的对应标签改为 “WLS + linear epithelial adj. (all spots)”，与 v47 正文 “linear epithelial adjustment / 线性上皮校正” 一致。")
bullet("Figure 5 画布由 7.2 × 6.35 in 调整为 7.2 × 6.15 in，与 Figure 3、Figure 6 高度一致；Figure 6 保持 7.2 × 6.05 in。")

heading("三、不变性与核验")
bullet("Figure 1–4、Figure 7 与全部补充图未重绘；Figure 5 与 Figure 6 的所有数值、点估计、95% CI、样本量、模型排序与图注数字与 v47 完全一致。")
bullet("正文、中文阅读版、补充工作簿、源表与结论不变；仅图内图例/注释、中文阅读版版本注与 README/报告/清单/投稿包版本标识同步到 v48。")
bullet("重建英文主稿、中文阅读版与投稿包后运行 verify_v48.py，检查 Figure 5/6 的 PNG/PDF 已更新且与 docx 内嵌图片逐字节一致、其余 5 张主图未变、图 5 与图 6 风格参数与源值一致、正文 200 词摘要与 28 条参考文献、中文 131 段/3 表/7 图/28 文献、工作簿 47 个工作表、清单哈希与 zip 完整性。")

para("结论：图 5 与图 6 已统一到与主图 1–4、7 相同的表现风格；本轮未改动任何科学数值或论证，v48 可作为呈现层清理后的对外版本。", bold=True)

doc.save(OUT)
print("saved", OUT)
