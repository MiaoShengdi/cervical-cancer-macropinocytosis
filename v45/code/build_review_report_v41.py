# -*- coding: utf-8 -*-
"""Build Review_Report_v40_to_v41.docx: response to the 17-page revision guide."""
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density"
OUT = os.path.join(ROOT, "Review_Report_v40_to_v41.docx")
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v41.xlsx")

doc = Document()
for s in doc.sections:
    s.top_margin = Cm(1.9); s.bottom_margin = Cm(1.9); s.left_margin = Cm(2.0); s.right_margin = Cm(2.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(10.0)
st._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
st.paragraph_format.space_after = Pt(3); st.paragraph_format.line_spacing = 1.18

def title(t):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(t); r.bold = True; r.font.size = Pt(15); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
def h(t):
    p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(9); p.paragraph_format.space_after = Pt(2)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(11.5); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
def para(t, prefix=None):
    p = doc.add_paragraph()
    if prefix and t.startswith(prefix):
        r = p.add_run(prefix); r.bold = True; p.add_run(t[len(prefix):])
    else:
        p.add_run(t)
    return p
def table(headers, rows, widths, font_size=8.2):
    tbl = doc.add_table(rows=1, cols=len(headers)); tbl.style = "Table Grid"; tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, htxt in enumerate(headers):
        c = tbl.rows[0].cells[i]; c.text = ""
        r = c.paragraphs[0].add_run(htxt); r.bold = True; r.font.size = Pt(font_size); r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    for row in rows:
        cells = tbl.add_row().cells
        for i, val in enumerate(row):
            cells[i].text = ""; rr = cells[i].paragraphs[0].add_run(str(val)); rr.font.size = Pt(font_size)
    for row in tbl.rows:
        for i, w in enumerate(widths): row.cells[i].width = Cm(w)
    return tbl

md = Document(MAIN)
ps = [p.text.strip() for p in md.paragraphs]
abs_words = len(next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:", "").strip().split())
wb = load_workbook(XLSX, read_only=True, data_only=True)
nsheet = len(wb.sheetnames)
ncode = len([f for f in os.listdir(os.path.join(ROOT, "code")) if f.endswith((".py", ".R"))])
nst = len([f for f in os.listdir(os.path.join(ROOT, "source_tables")) if f.endswith((".csv", ".gz", ".txt"))])
import re
_ri = ps.index("References")
nref = len([x for x in ps[_ri + 1:] if re.match(r"^\d+\.\s", x)])

title("v40 → v41 拒稿级审稿与修稿说明")
para("审稿对象：v40 主稿与 Supplementary_Tables_v40.xlsx（31 个工作表）；审稿依据：Manuscript_Revision_Guide_v40_to_v41.pdf（17 页，Major revision and re-review）；修稿交付：v41_high_density；日期：2026-12-25。立场：站在想阻止本文发表的学术死敌立场，按指南 §1–§4 逐条找拒稿理由，再逐条修掉；只在确实需要作者账号/外部注册的动作上如实标注，不编造 DOI、IRB 或数据。")

h("一、总体结论")
para("v40 的问题不是计算错误，而是 framing、选择性引用、两处内部矛盾和一处不可检验推断。v41 已按指南默认路径 Option A 重做：把文章从“三个遗留基因的阴性描述”改为“对 110 基因 CSCC 筛选全部九个 screen-positive 基因的证据分级审计”，把四个判据改写为可判定、可区分“tested and failed”与“not testable”的规则；撤下伦理未覆盖的四阶段 in-house 单细胞参考层及其 S8/S10/S14/S24/S27 与 Supplementary Figure S1；重算平台替换（不是叠加）、leave-one-out、限制上皮 deciles 2–8 的共同支撑估计、全基因分布与 SpotType 深度、27 项 matched-control 的全部原始 P 与 BH/Holm；补做九基因 TCGA 多组学/OS、GSE44001 DFS、独立切片空间与 250 SCC marker 表；重绘 Fig1、Fig2、Fig5、Fig6 并新增 Supplementary Figure S2。")
para("结论比 v40 更不利，但内部一致：九个基因没有任何一个通过预设判据；三个 focal 基因与 99 基因 MPscore 的全部空间、生存、平台、上皮调整敏感性均按范围报告；99 基因 score 的全切片估计因 positivity violation 不再作为上皮校正效应引用，主估计改为 deciles 2–8 的 +0.1765（95% CI 0.0966–0.2558），并同时报告全十层未加权均值 −0.0059。全部 27 项 matched-control 检验的五项 raw P = 0.039 全部列出，BH 后全部 q = 0.212；Holm 后最小 P = 1.000。")

h("二、修订指南逐条对照（§1–§4）")
rows = [
["1.1 判据与数据不匹配", "四个判据中功能可操作性(IV)无数据可测；Table 2 把“失败”与“不可测”混写；结论像同义反复", "Table 2 新增“Testable with available data?”列；逐格区分 tested and failed / not testable；Results 2.6、Table 2 note、Conclusions 均写明 criterion (iv) 无公开数据可测；主张改为“public evidence base is insufficient to validate any candidate”，不再说候选被证伪", "Table 2 第 5 列；§2.6；§4；Abstract", "已关闭"],
["1.2 Abstract 只报最有利权重", "Abstract 对三个候选只报 depth-weighted；MPscore 只报 +0.270，忽略其他权重", "Abstract 改为四方案范围：ITGB1 −0.240 to −0.185、ARPC1B −0.468 to −0.073、ACTR2 −0.285 to −0.000、MPscore +0.072 to +0.560；Table 2 Independent 行同步给出四方案范围；删去“weighting schemes agreed”类表述", "Abstract；§2.5；Table 2；Table S2", "已关闭"],
["1.3 上皮调整无共同支撑", "把 −0.188 到 +0.262 描述为 model-dependent；未指出 positivity violation", "全文改为 positivity violation / lack of common support；报告 deciles 0–9 的 malignant/normal spot 数与层内差；主上皮调整估计改为 deciles 2–8 harmonic +0.1765 (0.0966–0.2558)，同时报告全十层未加权均值 −0.0059 与全切片 +0.270 不可作上皮独立效应；Fig6 重绘", "§2.5；Fig6；Table S6；Table S36；Methods 5.5", "已关闭"],
["1.4 平台敏感性把 GSE39001 计两次", "ARPC1B k=5 把 GPL201 与 GPL6244 当两项独立研究；样本量 29/12 vs 18/5 未说明；ITGB1 驱动值仅 5 个 normal", "重算为 replacement：ARPC1B k 不变，0.824（P=0.0013，I²=81.1%）；ITGB1 0.283（P=0.118，I²=62.3%）；ACTR2 −0.231（P=0.027，I²=0%）；正文注明 29/12→18/5；ITGB1 因 GPL201 无 probe 才允许 addition，Fig1 图注与 Table 2 同步", "§2.1；Table 1；Table 2；Fig1 图注；Table S7；Table S41", "已关闭"],
["1.5 Module F 前后矛盾", "Simple Summary/Abstract 说无模块残留，Results/Discussion 说仅 F +0.077", "删 Simple Summary（Biomolecules 不需要）；Abstract 不再写与该结果冲突的句子；Results/Discussion 保留 only module F +0.077 (SE 0.032)，并写明 A–E −0.274 到 −0.017", "Abstract；§2.5；§3；Table S29", "已关闭"],
["1.6 ITGB1 fibroblast niche 与 matched-control 框架矛盾", "Table 2/§2.7 用零参考判“no positive fibroblast niche”，但 matched-control 框架下 ITGB1 高于 control 范围", "统一为相对 matched controls 的表述：ITGB1-high 相对 fibroblast/CAF-enriched（NNLS one-sided P=0.039；CAF marker-module raw two-sided P=0.039），但 BH q27=0.21 不显著、绝对差仍小或负；不再用零参考下“无 niche”判决", "§2.5；Table 2；Fig7 图注；Table S16；Table S40", "已关闭"],
["1.7 伦理与代码 DOI", "四个 in-house 单细胞参考不在伦理声明；代码无 DOI", "伦理：整层撤下，主稿删 2.5 四阶段内容、删 Suppl Fig S1、删 S8/S10/S14/S24/S27，并清掉 S28 四阶段行与 S30 相关行；代码：补 requirements_freeze.txt、sessionInfo.txt、CODE_MANIFEST 与完整复现包。DOI 未编造：稿中写“repository 建立后补 DOI”，需作者用自己账号上传 Zenodo 后填入（见第四节）", "IRB 声明；Data/Code Availability；§5.7；Supplementary Materials；README", "伦理已关闭；DOI 待作者账号执行"],
["2.1 只审计三个 focal，未审九基因", "screen 有 9 个阳性，正文只审 3 个，其中仅 2 个 screen-positive", "Option A：把审计扩到九基因；补做 TCGA 303 primary 的 CNV/甲基化/miRNA/TME/4-block R²、TCGA-CSCC/ADC OS、GSE44001 外部 DFS、独立切片九基因深度加权/WLS；单细胞与蛋白未重抽，明确标注 not assessed，不冒充已做", "§2.1–2.6；Fig2；Table 2；Table S31–S35、S37–S39、S41；Suppl Fig S2", "已关闭（单细胞/蛋白范围限制已明示）"],
["2.2 LOO P 范围写错", "正文/Table 2 写 0.021–0.040，漏掉 0.0001 与 0.0046；0.0001 还是截断值", "重算并全文改为 2.1 × 10⁻¹⁵ to 0.040；Table S7 给出去掉 GSE6473 的 1.0863，P≈2×10⁻¹⁵；不再有 0.0001 截断值", "§2.1；Table 2；Table S7", "已关闭"],
["2.3 ITGB1 从未过 |log2FC|>0.585", "Methods 设阈值但 ITGB1 主效应 0.478、最高 0.581，不一致", "Methods 5.2 明写不把绝对 log2FC 阈值作为 candidate-level pass/fail，理由正是 ITGB1 从未达到；阈值只作描述；Table 2 明写 Never met |log2FC|>0.585", "§2.1；§5.2；Table 2", "已关闭"],
["2.4 ACTR2 写成 null", "I²=90.1% 是强异质性，不是无信号；未给分队列值", "§2.1 补分队列：GSE39001 GPL201 +1.137 (adj.P=0.0018)，GSE9750 −0.403，GSE7803 −0.201；改称 irreconcilably heterogeneous across cohorts, not null；结论仍不支持 ACTR2", "§2.1；Table 2；§4", "已关闭"],
["2.5 随机零分布均值 −1.05/−1.21 像尺度错误", "零分布不居中，读者无法把 +0.270 与 −1.2 对齐", "主特异性统计改为 MPscore 在全 55,099 基因分布的位置：98.9th percentile，z=3.53；表达匹配 random 96 sets z=7.72，P=0.0020；新增 SpotType 深度表（malignant nCount 17,982 vs normal 7,581；nFeature 4,241 vs 2,903）；Fig5C 显示全基因分布并标 MPscore；保留并解释负均值是 transcriptome-wide shift，不是零中心 null", "§2.5；Fig5C；Table S33–S35", "已关闭"],
["2.6 去卷积可靠性选择性报告", "只报 aggregate r=0.63–0.90；只强调 macrophage 好；tissue SpotMap 与 NNLS 一致性差", "正文写全：macrophage r=0.904/bias +0.007/rho 0.726；epithelial 0.654/bias −0.043/rho 0.435；SMC 0.626；TVD 0.316；明确 simulation 用同一 reference 是 circular，不授权 tissue-level compartment 推断；Discussion 不再把 +0.047 macrophage 当阳性 niche", "§2.5；§3；Fig7；Table S25", "已关闭"],
["2.7 27 项 matched-control 只报 1 项", "5 项 raw P=0.039 只讨论 ARPC1B/macrophage；T-cell 在 SpotMap rho=0.006 未提", "§2.5 列出全部五项：ARPC1B–Mac +0.047、ARPC1B–T +0.0049、ACTR2–T +0.0045、ITGB1–CAF marker-module −0.0099、ARPC1B–Mac marker-module +0.1265；全部 raw two-sided P=0.039，BH q27 全部 0.212；Table S16 给全 27 项，S40 单列五项，S28 仅保留 27-test 家族 BH/Holm", "§2.5；Table 2 note；Fig7 图注；Table S16、S28、S40", "已关闭"],
["2.8 “Attribution” 过度", "TCGA 4-block 是横断面相关，不是因果归因", "§2.2 标题改 Associations；全文写 variance co-explained / not causal attribution；Fig2 图注与 Table 2 同步；保留 non-additive、未解释方差 49.1–85.4%", "§2.2；Fig2 图注；Table 2；Table S31", "已关闭"],
["2.9 TCGA 样本数 303/259/227/43 未对账", "259 个 SCC marker 样本、227 CSCC survival、43 ADC 等口径不明", "§5.4 对账：308 列 = 303 primary (-01) + 3 normal (-11) + 2 metastatic (-06)；组织学 SCC 250/ADC 47/other 6；survival 270 = 227 CSCC + 43 ADC，33 无随访 = 23 SCC + 4 ADC + 6 other；旧 259 来自 sample12 笛卡尔积重复 aliquot，已改回 250 并重算", "§5.4；Table 1；Fig2E；Table S39", "已关闭"],
["2.10 660 NNLS marker 选择规则未写", "只说 top 120 per dataset，未说明 9×100→660 的规则", "§5.5 写明：9 个 compartment 各取 public external reference top 100 positive markers（900 candidates），去核糖体/线粒体，要求该 compartment ≥10% 表达且相对其余 compartment 为正；过滤后 660（215 在 export matrix + 445 在 separate external marker matrix）；simulation 同 reference 仍声明 circular", "§5.5；Table S25；Table S30", "已关闭"],
["2.11 数据集引用错误", "GSE208654 错引 Rao2021/Ståhl2016；GSE168652/GSE171894/GSE44001 无 primary publication", "删除两错引；新增并核实四篇原始文献：Guo 2023 Clin Transl Med (GSE208654)、Li 2021 Mol Ther Nucleic Acids (GSE168652)、Lin 2024 Front Immunol (GSE171894)、Lee 2013 Gynecol Oncol (GSE44001)；Acknowledgments 致谢数据产生者", "§5.1；References；Abstract/Data Availability", "已关闭"],
["3.1 Abstract 245 词，Simple Summary 不适用", "超过 Biomolecules ~200 词；Simple Summary 是 Cancer/Biology 体裁", "Abstract 重写为 180 词、单段、无小标题；删 Simple Summary；内容并入 Abstract 与 Discussion", "Abstract；全文", "已关闭"],
["3.2 §2.6 小写起句与重复句", "一句话小写开头；两处 27 检验 BH 句重复", "v41 §2.5/2.6 已重写，无小写起句；27-test 只保留一处完整句并指向 Tables S16/S40", "§2.5；§2.6", "已关闭"],
["3.3 GenAI 声明位置", "独立 Use of Generative AI 节不符合 Biomolecules 要求", "删独立节；内容写入 Methods 5.7 与 Acknowledgments（Doubao 用于语言、表格、图版、代码重构；未生成数据或推断结论，作者核对全部输出），措辞保持具体", "§5.7；Acknowledgments", "已关闭"],
["3.4 题名过长", "14+ 词，叠 post hoc/reproducibility audit/evidence-grading framework", "题名改为 “An evidence-grading audit of macropinocytosis-related candidates in cervical cancer”", "Title", "已关闭"],
["3.5 Received placeholders", "页眉 Received: 25 December 2026 是占位", "删除 Received 占位；只保留 Article 与作者信息", "首页", "已关闭"],
["3.6 Fig4C 与 Fig3 重复", "Fig4C 复用同一 GSE168652，占一个 panel", "保留但明确标注为同一数据集、非独立验证层（Fig4 图注与 §2.4 均写明）；释放 panel 用于 restricted-overlap 已通过重绘 Fig6C/D 实现，不牺牲蛋白/外生存面板完整性", "Fig4 图注；§2.4；Fig6", "已说明"],
["3.7 Table 1 ADC 口径", "把 34 samples 写 k=3 extended，与 18/16 矛盾", "Table 1 分列 discovery 18 tumour/16 normal (k=2) 与 extended 22 tumour/20 normal (k=3)；§2.1/§5.2 同步", "Table 1；§2.1；§5.2", "已关闭"],
]
table(["指南条款", "学术死敌攻击点", "v41 实际修稿", "核验位置", "状态"], rows, [2.0, 4.1, 7.6, 2.7, 1.6], font_size=7.2)

h("三、关键数字与内部一致性核对")
para("1) 九基因 screen（S26）：GSK3B +0.685（q110 2.6×10⁻⁷，I² 4.6）、ARPC1B +0.898（1.3×10⁻³，79.1）、PIK3CA +0.644（4.8×10⁻³，62.9）、ITGB1 +0.478（8.2×10⁻³，0）、SLC38A7 +0.305（1.9×10⁻²，0）、ARPC5 +0.615（3.9×10⁻²，78.5）上调；PARD6B −0.988（1.1×10⁻⁷）、CTNNB1 −0.352（1.9×10⁻²）、DHODH −0.321（4.3×10⁻²）下调；ACTR2 q110=0.923 保留为异质阴性例。")
para("2) 平台替换/S7：ITGB1 0.2827（P=0.118，I² 62.3%）；ARPC1B 0.8235（P=0.0013，I² 81.1%）；ACTR2 −0.2307（P=0.027，I² 0%）。ARPC1B LOO 2.14×10⁻¹⁵–0.0399；ITGB1 LOO 0.0762、8.67×10⁻⁴、8.77×10⁻⁴。")
para("3) 空间权重范围/S2：ITGB1 −0.240 to −0.185；ARPC1B −0.468 to −0.073；ACTR2 −0.285 to −0.000；MPscore +0.072 to +0.560。全切片 depth-only MPscore +0.270；restricted deciles 2–8 harmonic +0.1765（0.0966–0.2558）；restricted unweighted +0.2233；restricted OLS +0.3393（P=1.4×10⁻¹⁷）；全十层 unweighted −0.0059；restricted 与 all-spot 关系写清。")
para("4) 全基因特异性/S33–S35：55,099 genes；MPscore 98.87th percentile（z=3.53）；13,895 expressed 中 95.53rd（z=1.79）；expression-matched 96-gene null mean −1.0537 SD 0.1715 z=7.718 P=0.001996；unmatched mean −1.2104 z=11.419 P=0.001996；SpotType depth malignant mean 17,982 vs normal 7,581。")
para("5) 27 项 matched-control/S16、S28、S40：5/27 raw two-sided P=0.039216，BH q=0.211766（全部 27 项），Holm 最小 P=1.000；四项非零点：ARPC1B–Mac NNLS +0.047、ARPC1B–T NNLS +0.0049、ACTR2–T NNLS +0.0045、ITGB1–CAF marker-module −0.0099、ARPC1B–Mac marker-module +0.1265。")
para("6) 九基因 TCGA 多组学/S31：ITGB1 甲基化 −0.461、CAF 0.323、CNV 0.197、miR-378a-5p −0.417（FDR 9.1×10⁻¹¹）、4-block R² 30.7%；ARPC1B Mac 0.335、CNV 0.299、甲基化 −0.304、miR-23b-3p −0.333（FDR 2.2×10⁻⁶）、R² 29.7%；ACTR2 CNV 0.308、miR-20b-3p −0.282（FDR 2.9×10⁻⁴）、R² 11.2%。SCC marker n=250：ARPC1B neutrophil 0.398、Mac 0.342；ITGB1 neutrophil 0.183（FDR 0.025）、Mac −0.099（FDR 0.255）；ACTR2 neutrophil 0.263。")
para("7) 生存/S31、S37：TCGA-CSCC（227，54 OS）：ITGB1 HR 1.606（P=0.0010）、SLC38A7 1.417（P=0.048）、ACTR2 1.332（P=0.059）、ARPC1B 1.167（P=0.25）、CTNNB1 1.233（P=0.15）；TCGA-ADC（43，10 OS）：ACTR2 1.864（P=0.034）、ARPC1B 2.157（P=0.067）、ITGB1 1.490（P=0.108）；GSE44001（300，38 DFS）：ITGB1 1.014（P=0.93）、ARPC1B uni 1.477（P=0.036）adj 1.315（P=0.156）、PARD6B 1.447（P=0.0036）adj 1.552（P=0.00098）。")
para("8) 独立切片九基因/S32：GSK3B +0.163（0.095–0.231）、WLS +0.119；PARD6B +0.175（0.098–0.243）、WLS +0.165；ARPC1B −0.468、ITGB1 −0.188、ACTR2 −0.285 为负；PIK3CA、ARPC5、DHODH 为正但 CI 跨 0；CTNNB1 −0.083、SLC38A7 −0.003 近零或负。")

h("四、唯一需要作者账号完成的行政动作")
para("代码 DOI：本轮已补 requirements_freeze.txt、sessionInfo.txt 与 CODE_MANIFEST_v41.csv，且主稿 Code Availability 明写“code included in submission package, with CODE_MANIFEST; Zenodo DOI will be inserted after public repository is created; no DOI fabricated”。公开仓库与 Zenodo 归档必须使用通信作者/第一作者本人账号，无法由本地脚本代替，也不能编造。操作只有两步：(1) 在 GitHub 建仓库并上传 v41_high_density_package.zip 或 code/ 与 source_tables/；(2) 在 Zenodo 连接 GitHub 仓库发一个 release，复制 DOI 填进 Code Availability 与 Data Availability 的预留句。这是提交前的行政步骤，不改变任何科学结论与数字。")

h("五、v41 交付与核验摘要")
para("主稿：%d 个段落（%d 个非空）；%d 个表；%d 个内嵌主图；Abstract %d 词；%d 条顺序编号参考文献。主稿已改题名、删 Simple Summary、删 Received 占位、删独立 GenAI 节、删四阶段 in-house 层及 Suppl Fig S1 引用；Table 2 与正文中已无 “no positive fibroblast niche” 类零参考判决；Fig5 已重绘为四面板（A spot z-score、B 四权重方案、C 全基因分布、D 模块分解），与图注一致；Fig6 含 restricted deciles 2–8；Fig1/Fig2 已按九基因与 n=250 重绘。" % (
    len(ps), sum(1 for x in ps if x), len(md.tables), len(md.inline_shapes), abs_words, nref))
para("补充工作簿：%d 个工作表（README + S1–S41 中的保留与新增表；S8/S10/S14/S24/S27 已撤下；S28 只剩 27-test 家族；S30 删除 GSE208654 四阶段行）。目录含 %d 个源表/数据文件、%d 个代码文件；requirements_freeze.txt 与 sessionInfo.txt 已生成；全部交付物与校验和列入 CODE_MANIFEST_v41.csv 与 v41_high_density_package.zip。" % (nsheet, nst, ncode))

doc.save(OUT)
print("saved", OUT, "paras", len(ps), "tables", len(md.tables), "images", len(md.inline_shapes), "abs", abs_words, "sheets", nsheet, "code", ncode, "st", nst, "ref", nref)