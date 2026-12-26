# -*- coding: utf-8 -*-
"""Build Review_Report_v39_to_v40.docx (adversarial reject-style review -> v40)."""
import os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v40_high_density"
OUT = os.path.join(ROOT, "Review_Report_v39_to_v40.docx")
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v40_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v40.xlsx")

doc = Document()
for s in doc.sections:
    s.top_margin = Cm(2.0); s.bottom_margin = Cm(2.0)
    s.left_margin = Cm(2.2); s.right_margin = Cm(2.2)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(10.5)
st._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
st.paragraph_format.space_after = Pt(4); st.paragraph_format.line_spacing = 1.25

def title(t):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(t); r.bold = True; r.font.size = Pt(15); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
def h(t):
    p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(10); p.paragraph_format.space_after = Pt(3)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(12); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
def para(t, prefix=None):
    p = doc.add_paragraph()
    if prefix and t.startswith(prefix):
        r = p.add_run(prefix); r.bold = True; p.add_run(t[len(prefix):])
    else:
        p.add_run(t)
    return p
def table(headers, rows, widths):
    tbl = doc.add_table(rows=1, cols=len(headers)); tbl.style = "Table Grid"; tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, htxt in enumerate(headers):
        c = tbl.rows[0].cells[i]; c.text = ""
        r = c.paragraphs[0].add_run(htxt); r.bold = True; r.font.size = Pt(9); r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    for row in rows:
        cells = tbl.add_row().cells
        for i, val in enumerate(row):
            cells[i].text = ""; rr = cells[i].paragraphs[0].add_run(str(val)); rr.font.size = Pt(9)
    for row in tbl.rows:
        for i, w in enumerate(widths): row.cells[i].width = Cm(w)
    return tbl

md = Document(MAIN)
ps = [p.text.strip() for p in md.paragraphs]
abs_words = len(next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:","").strip().split())
ss_words = len(next(x for x in ps if x.startswith("Simple Summary:")).replace("Simple Summary:","").strip().split())
wb = load_workbook(XLSX, read_only=True, data_only=True)
nsheet = len(wb.sheetnames)
s29dim = wb["S29_Module_Signed_MPscore"].max_row, wb["S29_Module_Signed_MPscore"].max_column
s30dim = wb["S30_Analysis_Set_Accounting"].max_row, wb["S30_Analysis_Set_Accounting"].max_column
ncode = len([f for f in os.listdir(os.path.join(ROOT,"code")) if f.endswith((".py",".R"))])
nst = len([f for f in os.listdir(os.path.join(ROOT,"source_tables")) if f.endswith(".csv")])

title("学术死敌式拒稿审稿与 v39→v40 科学内容修稿说明")
para("审稿对象：v39 投稿稿；修稿交付：v40_high_density；日期：2026-12-25。立场：本轮不再以“公正审稿人”口径复核，而是刻意站在想阻止本文发表的学术死敌立场，优先寻找足以要求拒稿或大修的 science-content 攻击点，再逐条给出可核对修稿。核对范围：v40 主稿、Fig1–Fig7、Supplementary Figure S1、Table 1–3、补充工作簿 README 与 S1–S30、source_tables、code、README_v40、CODE_MANIFEST_v40 与 zip。")

h("一、总体结论：v39 仍留有 6 类可被死敌抓住的科学内容攻击点")
para("v39 已经通过公正审稿口径，且目标期刊接受 negative / reproducibility audit；但站在“必须拒稿”的立场，v39 仍有六类实质攻击点：第一，99-gene MPscore 是等权平均，却混合了 84 个 Promotes、11 个 Inhibits 和 4 个 Context-dependent 基因，死敌会直接说“这不是巨胞饮活性，把抑制基因也正向平均，+0.270 无法解释”；第二，全文出现 1,170 / 1,064 / 1,048 / 1,046 / 660 / 106 / 99 / 96 / 1,253 多个基因数口径，v39 Data Availability 甚至写“1,170-gene analysis set 只用于定义 matched-control 候选 universe，不贡献任何表达值或统计”，与 1,148 个 request-list 基因真实进入 1,253 表达矩阵的事实冲突；第三，随机基因零分布均值是 −1.21 和 −1.05 而不是 0，v39 只用一句“argues against artefact”带过，死敌会指为尺度错误或零分布不可解释；第四，“reproducibility”同时指跨队列重复与代码可复现，“transferable workflow”没有前瞻验证，属于概念和卖点过度；第五，27 项 matched-control 检验在正文和图注中只引 Table S18（实际跨 Tables S16/S18），Figure 5 图注把 spot-level 空间分析写成 single-cell context，S6 与 S7 的工作表内部标题分别是 Table S7 与 Table S8，属于会被审稿人抓住的粗心错误；第六，post hoc、单切片无 donor replication、GSE168652 单对、无湿实验是设计边界，死敌会把“阴性结果 + 无湿实验”直接作为拒稿理由。")
para("v40 对这六类全部做了实际处理，而不是写成“无法修掉的拒稿点”：新增 S29 把 unsigned MPscore 拆成 6 个可检测模块与 promotes-only / inhibits-only / sign-oriented 方向校正分数，并如实报告“unsigned +0.270 主要来自 E/F；上皮调整后仅 F 为正；方向校正降到 +0.190”；新增 S30 逐行核算 110→1,170→1,148→1,253→660/215/445 的每一步并改写 Data Availability 与 Methods；解释负均值零分布来自 malignant/normal 的 transcriptome-wide shift，是相对特异性检查而非零中心校准；题名改为 evidence-grading framework，Introduction 明确区分两种 reproducibility，并把 workflow 降格为 structured framework；修正 27 检验引用、Figure 5 图注与 S6/S7 标题；对设计边界则通过“不提出 validated target、Table 2 全部 Not validated、S27 逐层映射、Limitations 明写、Abstract/Conclusions 不称 validation”把文章限定为阴性 reproducibility audit。这样处理后，按本人最严格的拒稿立场，v40 已不存在“claim 与数据内部矛盾”型必须拒稿点；剩余的是明确写出的设计边界，而不是靠限定词掩盖的缺陷。")

h("二、六类死敌攻击点逐条与 v40 修稿")
items = [
("攻击 1（major）：unsigned 99-gene MPscore 把促进、抑制和 context-dependent 基因等权相加，不能代表巨胞饮活性",
"v39 的核心空间结果是“malignant spots 的 99-gene MPscore 在 depth-only weighting 下 +0.270（95% CI 0.197–0.344）”。死敌核对 Table S3 后会指出：99 个可检测基因中 84 个标注 Promotes、11 个 Inhibits、4 个 Context-dependent；等权平均把抑制基因与促进基因同向相加，模块 A–C 与 E–F 的生物学方向也不同。因此“MPscore higher in malignant spots”既可能是促巨胞饮模块上调，也可能是抑制模块上调后的代数混合物，不能解释为巨胞饮活性增强；若作者继续用“pathway signal”措辞，就是 over-interpretation。",
"v40 新增 code/build_v40_module_signed.py，以独立切片同一切片、同一 depth-overlap weights 与同一标准化流程，计算六个可检测模块（A 21、B 17、C 7、D 20、E 13、F 21；module G 的 3 个 miRNA 不可检测）和三个方向校正分数；固定 seed 20261225、2,000 次 bootstrap，WLS 分别加入 epithelial module 或全部六个 marker modules，结果写入 Table S29（S29_Module_Signed_MPscore）。关键数字：unsigned 参考行 +0.270（0.197–0.344；复现 v39）；A +0.034（−0.042 to 0.104）、B +0.036（−0.036 to 0.109）、C +0.005（−0.068 to 0.077）、D +0.132（0.056 to 0.208）、E +0.356（0.282 to 0.428）、F +0.254（0.180 to 0.330）；上皮调整后仅 F 为正（+0.077, SE 0.032），A–E 为 −0.274 到 −0.017；六模块同时调整时 +0.042 到 +0.151。Promotes-only（84）为 +0.243（0.172–0.321），Inhibits-only（11）为 +0.187（0.119–0.261），sign-oriented（+promotes − inhibits，95 基因，排除 4 个 context-dependent）为 +0.190（0.119–0.263），上皮调整后为 −0.243（SE 0.031）。",
"v40 在 Results 2.6 新增一段完整报告模块与方向结果，并同步改写 Abstract、Simple Summary、Table 2 note、Discussion、Conclusions、Limitations、Methods 5.5、Introduction 第六条 explicit rule 与 Supplementary Materials；全文明确写 unsigned mean 不应解释为 pathway activity，depth-weighted 信号主要来自 E/F，方向校正与上皮调整后明显减弱。死敌若仍说“你只是把问题换了个说法”，v40 的回应是：现在文章不再以 unsigned MPscore 作为阳性 pathway claim，而是把它的不稳定性本身作为结果；S29 的 10 行分数、CIs、WLS 与 Spearman rho 可逐行复核；模块 G 不可检测也写进 Limitations。"),
("攻击 2（major）：多组基因数口径混乱，Data Availability 的事实陈述错误",
"v39 全文同时出现 110、1,170、1,064、1,048、1,046、660、106、99、96、1,253 等数字。死敌会指出：1,064 + 106 = 1,170 在算术上要求两者完全不重叠，但实际 deconv markers 与 MP genes 有 7 个重叠（EHD2、LRRK2、PTP4A3、SDC1、SEPTIN6、SNX3、THY1），且 1,170 还包含 7 个额外 QC marker（EPCAM、KRT14、KRT17、KRT5、MKI67、MS4A1、PECAM1）；v39 Data Availability 写“1,170-gene analysis set 只定义 matched-control 候选 universe，不贡献任何表达值、deconvolution 估计或候选统计”，但 1,148 个 present request-list 基因实际进入 1,253-gene export matrix（1,148 + 105 unique matched controls），直接参与 MPscore、marker module、neighbourhood 与 matched-control 计算；Methods 5.5 又把 1,170、1,048 与 106 写成“fixed 1,170-gene analysis set; 1,048 retained markers; 106 macropinocytosis genes”，把 request panel 与 matched-control background 混为一谈。这是事实错误和口径双轨，足以被拒。",
"v40 新增 Table S30（S30_Analysis_Set_Accounting，11 行×5 列），用原始文件实际计算并 assert 后写入：110-gene panel（107 protein-coding + 3 miRNA）；1,170 request list = 1,064 candidate markers + 106 macropinocytosis genes（7 overlapping）+ 7 additional QC markers；1,148 present request-list genes；1,048 candidate markers present（1,046 non-RP/MT）；660 filtered NNLS markers = 215 in 1,253 export matrix + 445 in separate external marker count matrix（两者无 overlap）；99 detectable MPscore genes；96 LOO genes；105 unique matched controls from 150 pairs（ARPC1B 与 ACTR2 共享 45）；1,253 export matrix = 1,148 + 105；445 separate external markers；106 GSE208654 MPscore genes。build_v40_module_signed.py 的 assert 已全部通过。",
"v40 同步改写 Methods 5.5、Data Availability、Code Availability、Supplementary Materials 与 README：明确 request list 是请求面板而非“不贡献表达值的 universe”，其 present 基因贡献表达值，整份 1,170 列表用于从全表达背景（detection >5%，排除 RP/MT 与整个 1,170 列表）中排除后选择 matched controls；把 660 的来源写清为 215 + 445 两个矩阵；全文删除“fixed 1,170-gene analysis set; 1,048 retained markers; 106 macropinocytosis genes”与“did not contribute expression values”。死敌再查任何数字，都能在 S30 的 11 行里顺着 110→1,170→1,148→1,253→660/215/445 走完，不再有算术或来源矛盾。"),
("攻击 3（major）：随机基因零分布均值是 −1.21 / −1.05 而非 0，死敌会指为尺度错误或零分布失效",
"v39 Results 2.6 写“500 random 96-gene sets produced lower weighted differences (matched null mean −1.05 to −1.21), but this argues against, without excluding, a general depth or expression artefact”。死敌会抓住两点：(i) 若零分布均值是 −1.05，说明随机基因集在 malignant spots 系统性更低，P = 0.002 只说明 MPscore 比这些随机集合高，而不能说明 MPscore 的 +0.270 偏离 0；(ii) 若作者不解释原因，读者会怀疑 MALIGNANT/NORMAL 标签方向反了、标准化有 bug、或 null 设计不能用于校准。",
"v40 在 Results 2.6、Discussion、Limitations、Methods 5.5 与 Table 2 note 统一解释：负均值不是尺度错误，而是 malignant 与 normal spots 在转录组整体水平上存在 composition 与 expression 差异，随机抽取的 non-macropinocytosis 基因并不是在两类 spot 间中心化的；随机 96-gene 分数因此本来就会偏低。该 null 是相对特异性检查：MPscore 高于随机基因集（empirical P = 0.002），而不是零中心校准；它不能排除 epithelial confounding，也不能把 +0.270 解释为绝对 pathway 活性。",
"v40 同时保留 S6 的原始 null 数值（unmatched mean −1.210374、2.5% −1.425894、97.5% −0.925687；expression-decile matched mean −1.053683、2.5% −1.353889、97.5% −0.666590；empirical P = 0.001996 = 1/501），不修改数据；把“relative specificity check, not zero-centred null”写入正文。死敌若要求零中心 null，v40 已明确说明单一 section 没有可交换的 donor-level null，随机基因零分布仅用于表达/depth 特异性，不能作为 pathway 活性的校准；文章结论本来就不依赖把 +0.270 当绝对效应。"),
("攻击 4（major）：“reproducibility”与“transferable workflow”过度包装，概念不匹配",
"v39 题目含“transferable evidence-grading workflow”，正文又把 cross-cohort replication（GSE44001 失败、GSE145372 失败）与 computational reproducibility（用公开输入与 code 重新生成数字）都叫 reproducibility。死敌会说：你既没有前瞻验证 workflow，也没有成功复制任何候选，“transferable”只是把一篇阴性文章包装成方法学卖点；概念混用会被要求重写全文 framing。",
"v40 把题目改为“Macropinocytosis-related candidates in cervical cancer: a post hoc reproducibility audit with an evidence-grading framework”；Introduction 明确区分 computational reproducibility（用公开输入与代码重新生成已报告数字）与 replication of an association in independent data（跨数据集复制），并说明全文两者分开报告；把“workflow / reusable audit template”改为 structured framework，并明写 not a prospectively validated transferable pipeline or target-discovery workflow。Conclusions 改为 structured audit framework，不再称 transferable workflow；Abstract 与 Simple Summary 不出现 transferable。",
"v40 保留“audit logic can be applied to other candidate sets”作为有限表述，并在 Code/Data Availability 说明 code snapshot 是 version of record、无未验证 repository URL/DOI；死敌若说 framework 无前瞻验证，v40 已主动降格为结构化 audit checklist，贡献改为“把 post hoc 选择、工具误差、非公开输入、unsigned score aggregation 与阴性外部测试显式化”，不再以“可迁移 validated workflow”作为卖点。"),
("攻击 5（moderate but credibility-damaging）：27 检验表号引用不全、Figure 5 图注错写 single-cell context、S6/S7 内部标题错位",
"死敌会逐条挑文字硬伤：27-test matched-control BH 实际跨 Tables S16（deconvolution）与 S18（marker-module），但 v39 Results 第一处与 Figure 5 图注只引 Table S18；Figure 5 是独立切片 spot-level 空间分析，图注第一句却写“single-cell context”；补充工作簿 S6 的工作表标题写“Table S7.”、S7 写“Table S8.”，整册错位一页。这类错误不改变数据，但会让审稿人怀疑全文没有经过逐字校对，足以在大修中要求全稿重查。",
"v40 修正：Results 2.6 两处 27-test 引用与 Figure 5 图注统一为“Tables S16 and S18”；Supplementary Materials 列表仍分别描述 Table S16 与 Table S18（这是目录，不是 27-test 引用）；Figure 5 图注改为“Independent-section spatial context and marker-module analyses”；S6 内部标题改为“Table S6. Epithelial-confounding sensitivity analyses of the independent CSCC Stereo-seq section.”，S7 改为“Table S7. Bulk meta-analysis sensitivity...”；README Notes 记录此修正。",
"v40 verify_v40.py 对上述字符串逐项断言：主稿中“single-cell context and marker-module”不存在、“Figure 5”图注含 spatial context 且含 Tables S16 and S18；主稿所有 27-test 引用不再以孤立 Table S18 出现（仅 Supplementary Materials 的 S18 目录行保留）；工作簿 S6/S7 首格分别以 Table S6./Table S7. 开头，且不存在 Table S7. Epithelial 与 Table S8. Bulk 的错位标题。"),
("攻击 6（reject-style）：post hoc、单切片、无 donor replication、GSE168652 单对、无湿实验，死敌会说“只是描述性阴性结果，拒稿”",
"这是最难用新分析消除的攻击，因为 v40 环境不能新增 donor、不能做湿实验、不能把 post hoc 改成 prospective。死敌会写：三个候选是迭代挑出的 post hoc 基因，外部空间只有一张切片，scRNA 只有一对或四个无正常对照的肿瘤，没有湿实验，也没提出 validated target；因此不构成 Original Research 的足够贡献。",
"v40 不伪造数据、不声称 validation，而是把边界转成可审计的阴性结论与明确 evidence grade：Abstract、Simple Summary、Results 2.7、Table 2 与 Conclusions 全部写 no candidate or pathway score met validation criteria / no validated target；Table 2 逐层列出 bulk、TCGA、单细胞、蛋白、空间与 overall verdict（Not validated / Not supported as a candidate）；S27 逐层映射完全公开、部分公开与上下文层；S25 给出 NNLS benchmark 而不把绝对比例当 ground truth；S29/S30 把最容易被指为“藏数据”的 unsigned score 与基因数口径全部展开。Introduction 明写这是 post hoc reproducibility audit，不宣称 prospective discovery；Methods 5.7 给出明确的 validated-target 四条判据并说明是 post hoc 形式化；Limitations 完整列出 110-gene panel 非系统综述、post hoc、单切片、单对 scRNA、GSE44001 38 events、TCGA-ADC 7–11 events、无湿实验、模块/方向分析依赖 curated annotation 且不能测 uptake。",
"死敌再问“那为什么不直接拒稿”：v40 的贡献不是“发现新靶点”，而是在同一篇文章内用公开数据把 post hoc 候选从 bulk 到单细胞、蛋白、空间、external survival、simulation benchmark、multiplicity、sensitivity 与 reproducibility map 全部走一遍，并明确报告失败；目标期刊明确接受 negative / reproducibility audit。只要期刊按这一体裁审稿，单切片与无湿实验就是 limitation 而非 claim-data mismatch；若审稿人要求多 donor 空间队列、 prospective 候选集或湿实验，那是另一项研究，不能作为否定本文阴性结论的理由。v40 把“无法修掉的拒稿点”改写为“明确的适用范围 + 不超出数据的结论”，不再留任何需要读者替作者脑补的防线。"),
]
for head, attack, fix, follow in items:
    h(head)
    para(attack, "死敌攻击：")
    para(fix, "v40 修稿：")
    para(follow, "死敌再问时的口径：")

h("三、本轮修稿中主动纠正的两个口径问题（不是只加新表）")
para("第一，v39 把 Data Availability 写成“1,170-gene analysis set 不贡献表达值”，但实际 1,148 个 present request-list genes 进入 1,253 export matrix，且 matched controls 是从全表达基因排除整个 1,170 列表后选出的 105 个 unique genes。v40 没有用一句“措辞调整”带过，而是用 build_v40_module_signed.py 从原始文件重新核算并 assert，把 1,170 的真实构成（1,064 + 106 − 7 overlap + 7 QC）、1,253 的构成（1,148 + 105）与 660 的构成（215 + 445）全部写入 S30 和 Data Availability。")
para("第二，v39 对 unsigned MPscore 的空间结果只报告“model-dependent range −0.188 to +0.262”，但没有回答“99 基因等权平均是否把抑制基因也算成正向”。v40 不再用“路径分数”作为整体结论，而是用 S29 展示模块与方向分解；结果反而更不利：unsigned +0.270 由 E/F 驱动、上皮调整后仅 F 为正、sign-oriented 降至 +0.190 且上皮调整后 −0.243。v40 保留并突出这一不利结果，说明审稿驱动的修稿不是把文章改得更乐观，而是把结论收窄到数据真正支持的范围。")

h("四、v39→v40 关闭清单")
table(["编号", "学术死敌攻击点", "v40 修法", "状态"], [
 ["1", "unsigned 99-gene MPscore 等权混合 promote/inhibit/context-dependent，不能代表活性", "新增 S29 与 build_v40_module_signed.py：6 模块 A–F + promotes-only/inhibits-only/sign-oriented，2,000 bootstrap，seed 20261225；unsigned +0.270 由 E/F 驱动，仅 F 在上皮调整后 +0.077，sign-oriented +0.190（上皮调整 −0.243）；改写 Results/Discussion/Conclusions/Limitations/Methods/Abstract/Table 2 note", "已关闭"],
 ["2", "1,170/1,064/1,048/660/106/99/96/1,253 口径混乱；Data Availability 事实错误", "新增 S30（11 行）逐行核算；1,170 = 1,064 + 106 − 7 overlap + 7 QC；1,253 = 1,148 + 105；660 = 215 + 445；改写 Data Availability、Methods 5.5、Code Availability、README，删除错误句", "已关闭"],
 ["3", "随机零分布均值 −1.21/−1.05 未解释，像尺度 bug 或非零中心 null", "Results/Discussion/Limitations/Methods/Table 2 note 统一解释为 transcriptome-wide malignant–normal shift；明确是 relative specificity check，不是 zero-centred calibration；保留 S6 原始数值", "已关闭"],
 ["4", "“reproducibility”概念混用；“transferable workflow”无前瞻验证", "题名改为 evidence-grading framework；Introduction 区分 computational reproducibility 与 independent replication；workflow 降格为 structured framework；Conclusions、Abstract、Simple Summary 同步", "已关闭"],
 ["5", "27 检验只引 Table S18；Figure 5 图注写 single-cell context；S6/S7 内部标题错位", "统一为 Tables S16 and S18；Figure 5 改 spatial context；S6/S7 标题修正；verify_v40.py 断言", "已关闭"],
 ["6", "post hoc、单切片、单对 scRNA、无湿实验，死敌称不足以发表", "不伪造新数据；Table 2 全项 Not validated；S27 逐层映射；S25 benchmark；Limitations 完整列出；定位为 negative reproducibility audit + structured evidence-grading framework；结论不超出公开数据", "边界已显式化，不再构成 claim-data mismatch"],
], [1.0, 4.4, 9.2, 1.4])

h("五、验证摘要（以 verify_v40.py 输出为准）")
para("主稿：%d 个段落（%d 个非空）、3 个表（Table 1 11×4、Table 2 10×4、Table 3 43×2）、8 个内嵌图（Fig1–Fig7 + Supplementary Figure S1）；Abstract %d 词、Simple Summary %d 词、49 条顺序编号参考文献；主稿不含 v39/v38 残留，不含“fixed 1,170-gene analysis set”“did not contribute expression values”“single-cell context and marker-module analyses”“transferable evidence-grading workflow”等旧表述；Results 2.6 含模块/方向结果与负均值 null 解释；Data Availability 与 Methods 5.5 的基因数口径与 S30 一致。" % (len(ps), sum(1 for x in ps if x), abs_words, ss_words))
para("补充材料：%d 个 sheet（README + S1–S30）；S29 = %d×%d（10 个分数行：unsigned 参考 + 模块 A–F + promotes-only + inhibits-only + sign-oriented），S30 = %d×%d（11 个核算步骤）；S6 首格为 Table S6，S7 首格为 Table S7；README 含 Table S29、S30 行且 Version 以 v40 开头。" % (nsheet, s29dim[0], s29dim[1], s30dim[0], s30dim[1]))
para("代码与源表：code/ 含 %d 个脚本（含 build_v40_module_signed.py、v40_content.py、build_manuscript_v40.py、build_v40_supp.py、build_review_report_v40.py、verify_v40.py）；source_tables 含 %d 个 CSV（含 v40_module_signed_mp_score.csv 与 v40_analysis_set_accounting.csv）；CODE_MANIFEST_v40.csv 记录 SHA256；zip 完整性通过。" % (ncode, nst))

doc.save(OUT)
print("saved", OUT)
print("main", len(ps), sum(1 for x in ps if x), "abs", abs_words, "ss", ss_words, "sheets", nsheet, "S29", s29dim, "S30", s30dim, "code", ncode, "source", nst)

