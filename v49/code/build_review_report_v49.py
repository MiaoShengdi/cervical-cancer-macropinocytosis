# -*- coding: utf-8 -*-
"""Build Review_Report_v48_to_v49.docx (Figure 1 layout revision record)."""
import os
from docx import Document
from docx.shared import Pt, RGBColor
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v49_high_density"
OUT = os.path.join(ROOT, "Review_Report_v48_to_v49.docx")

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
r = p.add_run("Review Report — v48 → v49（Figure 1 版式重排）")
r.bold = True
r.font.size = Pt(18)
r.font.name = "Microsoft YaHei"
r._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
r.font.color.rgb = RGBColor.from_string("1F4E79")

para("性质：本轮为纯呈现层的版式调整，仅重排 Figure 1 的面板几何位置与画布高度，不涉及任何数据、模型、统计量、阈值、结论或正文科学表述的改变。")

heading("一、版式审稿指出的问题")
bullet("面板 A：原工作流示意图只使用 0.190–0.975 的分析区宽度，四个圆角框各宽 1.75 个坐标单位（约 0.99 in），框内第二行说明文字（如 “CSCC screen + sensitivity”“single Stereo-seq section”）宽度接近或超过框宽，文字显得拥挤。")
bullet("面板 C 与 D：原 C 宽 0.355、D 宽 0.285（图幅归一化坐标），两者不等宽，D 面板比 C 窄约 20%。")
bullet("面板 E：三个散点图虽然等宽，但整体从 0.190 才开始、到 0.975 结束，相对整张画布的重心偏右（左侧留白 0.190、右侧仅 0.025），与 A 面板左右两端不齐；每个子图仅 1.66 in 宽。")
bullet("行间距：A–B、B–C/D、C/D–E 三段垂直间隙均约 0.397 in；B 的横轴标题与 C/D 面板字母之间、C/D 的横轴刻度与 E 面板字母之间留白不足，视觉上三行图挤在一起。")

heading("二、修稿措施")
bullet("新增 build_fig1_v49.py，从与 v48 完全相同的四个 CSV 源表（candidate_recovery_meta.csv、candidate_recovery_per_cohort.csv、table_GSE63514_target_stage.csv、table_GSE63514_vs_TCGA_pathway_cor.csv）重新绘制 Figure 1；所有数值、相关系数 r、坐标范围与配色均未改。")
bullet("画布宽度保持 7.2 in；高度由 7.9 in 增至 8.75 in，仅用于拉开行间距，不放大或缩小任何数据面板的字号与统计量。")
bullet("面板 A：绘图区扩展为整幅画布的 0.012–0.975；四个框各宽 2.06 个坐标单位（约 1.43 in），相邻框间距 0.55 个单位，箭头居中；框内标题 8.0 pt、说明 5.6 pt 保持不变，两行说明文字均完整落在圆角框内。")
bullet("面板 C 与 D：改为严格等宽，各占 0.330 图幅宽度（约 2.38 in）；C 位于 0.190–0.520，D 位于 0.645–0.975；色条置于两图之间（0.5245–0.536），原 “log2FC” 色条标签移到色条上方，避免与 D 的纵轴标题 “Mean (normal SD units)” 重叠。")
bullet("面板 E：三个散点图扩展为 0.055–0.975 的整行宽度，每个子图宽 0.265 图幅（约 1.91 in，v48 为 1.66 in），子图间距 0.060；第一幅纵轴标题完整保留，整行左右两端与画布边框对齐并与面板 A 的左右外沿呼应。")
bullet("垂直间距：A–B、B–C/D、C/D–E 的轴间净空分别约为 0.49、0.68、0.68 in（v48 均约 0.40 in）；B、C/D、E 面板轴高分别约 2.00、1.64、1.58 in，与 v48 的 1.98、1.63、1.55 in 基本一致，仅增加留白。")
bullet("面板字母 A–E 仍为 11 pt 粗体、固定在列坐标 0.012（D 为 0.611），与主图风格一致；未改动字体、轴线粗细、刻度、图例或颜色。")

heading("三、不变性与核验")
bullet("Figure 2–7 与全部补充图未重绘，PNG 与 v48 逐字节一致；Figure 1 的 PNG/PDF 已更新并逐字节嵌入 v49 英文主稿与中文阅读版。")
bullet("正文、摘要、28 条参考文献、3 张主表、中文阅读版正文、补充工作簿（47 个工作表）及全部源表与 v48 完全一致；仅版本注、README、报告、清单与压缩包标识同步到 v49。")
bullet("verify_v49.py 检查：英文主稿与中文阅读版均含 7 张主图且图像与 figures_main 逐字节一致；Figure 1 与 v48 的 md5 不同，Figure 2–7 与 v48 相同；源脚本包含等宽 C/D、扩展 A/E、增大的行间距等版式参数；清单哈希、zip 完整性与目录清洁检查全部通过。")

para("结论：Figure 1 已完成版式重排——A 面板框宽足以容纳全部文字，C 与 D 等宽，E 面板三图等宽并两端对齐，B–E 行间距明显拉开；本轮未改动任何科学数值、图注文字或论证，v49 可作为呈现层清理后的对外版本。", bold=True)

doc.save(OUT)
print("saved", OUT)
