# -*- coding: utf-8 -*-
import os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from openpyxl import load_workbook
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v45_high_density"
OUT = os.path.join(ROOT, "Review_Report_v44_to_v45.docx")
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v45_strict.docx")
CN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v45_中文阅读版.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v45.xlsx")

doc = Document()
for s in doc.sections:
    s.top_margin = Cm(1.8); s.bottom_margin = Cm(1.8); s.left_margin = Cm(2.0); s.right_margin = Cm(2.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(9.6)
st._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
st.paragraph_format.space_after = Pt(3); st.paragraph_format.line_spacing = 1.14

def title(t):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(t); r.bold = True; r.font.size = Pt(15); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")

def h(t):
    p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(8); p.paragraph_format.space_after = Pt(2)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(11.0); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")

def para(t):
    p = doc.add_paragraph(); p.add_run(t); return p

def table(headers, rows, widths, font_size=7.0):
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
ps = [p.text.strip() for p in md.paragraphs if p.text.strip()]
full = "\n".join(ps)
abs_words = len(next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:", "").strip().split())
wb = load_workbook(XLSX, read_only=True, data_only=True)
nsheet = len(wb.sheetnames)
ncode = len([f for f in os.listdir(os.path.join(ROOT, "code")) if f.endswith((".py", ".R"))])
nst = len([f for f in os.listdir(os.path.join(ROOT, "source_tables")) if f.endswith((".csv", ".gz", ".txt"))])
_ri = ps.index("References")
nref = len([x for x in ps[_ri + 1:] if re.match(r"^\d+\.\s", x)])
d51 = pd.read_excel(XLSX, sheet_name="S51_TCGA_Adjusted_OS")

title("v44 → v45 拒稿级审稿与修稿说明")
para("审稿对象：v44 主稿、Supplementary_Tables_v44.xlsx、v44 源表与代码包。立场：继续以“必须拒稿”的学术死敌标准逐字检查统计可识别性、单细胞事实、随机化语言、方法可复现性、表内旧值、审稿人可见措辞与中文同步。日期：2026-12-27。交付：v45_high_density。")

h("一、总体结论")
para("v44 已关闭 miRNA 缺失值、TCGA 零时间删失、GSE44001 调整模型未做敏感性、legacy 源表冲突、匹配对照经验 P 值下限未披露和 Methods 5.5 公式缺失六类问题。但按同等敌意逐句复核后，v45 仍发现十二类可被审稿人写进拒稿信的实质问题：第一，全切片上皮校正对比被写成“non-identifiable/or no overlap”，但十个十分位均同时含恶性和正常 spot，固定效应 OLS 数学上可识别，正确的问题是极端十分位重叠稀疏、全切片估计依赖外推；第二，GSE171894 中 ACTR2 在巨噬细胞“最高”不成立；第三，“permutation floor”误称，50 个表达/检测匹配对照的秩比较不是随机置换；第四，Methods 未交代两套随机种子、500 个随机基因集仅匹配 mean-expression decile 且未匹配 detection、BH 家族与事后设计矛盾、90 项 marker panel 与每基因 908 个 miRNA 的可检验数；第五，S2 的 ACTR2 range_text 仍为旧值 −0.285 to −0.000；第六，S31 缺少最负相关 miRNA 的名称与非缺失 n；第七，P23 将 GSK3B 弱正相关写成“negative”；第八，审稿人可见文本残留 corrected、positivity 等措辞；第九，缺少 TCGA-CSCC 年龄/分期/分级校正的总生存敏感性分析；第十，GSE44001 的 14 例直径 0 患者未说明全部无 DFS 事件；第十一，Table 2 ACTR2 总体行仍写“fails all criteria”，但 criterion (iv) 不可检验；第十二，中文阅读版仍滞后于英文 v44（227/43、无零时间删失、无 GSE44001 调整敏感性）。")
para("v45 的动作：先重算或核对源表，再同步英文主稿、图注、表注、中文阅读版、工作簿、README 与审稿报告。(1) 新增 compute_v45_tcga_adjusted_os.R，用 complete-case Cox 模型计算 TCGA-CSCC 校正年龄+分期（n = 205，53 事件）及年龄+分期+分级（n = 184，43 事件）的 OS，新增 S51 与源表；(2) 加入 S6/S36 十分位重叠诊断，改写空间不可识别/重叠表述；(3) 将 ACTR2 细胞类型描述改为相近而非最高；(4) 将 P 值下限改称 empirical matched-control floor，对照范围改称 central 95% matched-control range；(5) Methods 5.4/5.5/5.7 补齐两套 seed、random 96-gene set 的 decile-only 匹配与 ≥5% spot 表达 pool、defined analytical families、10×9=90 marker tests 与每基因最多 908 eligible miRNAs；(6) 修复 S2 ACTR2 range_text 为 −0.285 to −0.0002，并重生成工作簿；(7) S31 增加 top_negative_mirna_name 与 top_negative_mirna_n；(8) 改 P23 甲基化方向措辞为 weakly positive for GSK3B；(9) 删除审稿人可见的 corrected 与 positivity；(10) 正文与表注写明 14 例直径 0 患者全部删失且无 DFS 事件、0 很可能是缺失编码；(11) Table 2 ACTR2 总体行改为 fails all testable criteria (negative worked example)；(12) 中文阅读版整段重写生存分析，补齐 217/41、零时间删失、校正 OS、GSE44001 敏感性、S51。")

h("二、v44 的十二类硬伤与 v45 修稿")
rows = [
["1", "空间可识别性过度表述：v44 写成 all-spot epithelial-adjusted contrast non-identifiable / no overlap（violates positivity）。实际上十个十分位均同时含恶性与正常 spot（0–9 恶性/正常计数 15/739、41/712、255/499、482/271、607/147、648/105、686/67、715/39、727/26、738/16），十层固定效应 OLS 数学上可识别；真正的问题是极端层重叠稀疏，全切片估计依赖模型外推。", "撤掉 non-identifiable/positivity 说法，正文、Fig6 图注、S6/S36、中文版统一改为极端十分位重叠稀疏、全切片估计依赖稀疏层与模型外推；主描述估计仍为 deciles 2–8 harmonic（+0.1765，95% CI 0.0966–0.2558），其余权重与 decile-FE OLS 并列展示且不用于 criterion。", "Abstract；§2.5；Fig6 图注；S6/S36；中文版", "已关闭"],
["2", "GSE171894 事实错误：v44 称 ACTR2 在巨噬细胞中最高（macrophage 0.519），但 donor-averaged cell-type mean 为 Mast 0.5204 > Macrophage 0.5191 > SMC 0.5158 > T cell 0.5156，macrophage 范围 0.473–0.594，差值仅 0.0013；该句属于可被直接查表的错误。", "改为 ACTR2 在 mast cell、macrophage、SMC 与 T cell 间相近（0.516–0.520），不声称巨噬细胞最高；Fig3C 热图两位小数均为 0.52，无需重绘。", "§2.3；S44–S46；中文版", "已关闭"],
["3", "随机化语言错误：v44 把 50 个对照的最小双侧 P = 2/51 = 0.0392 称为 permutation floor，但这 50 个对照是表达/检测匹配的基因集秩比较，不是随机置换；同时 control range 被写成 permutation range。", "Methods 5.5、Results 2.5、Fig7 图注、S16/S40 与 README 改称 empirical matched-control floor（smallest attainable empirical two-sided P = 2/(50+1) = 0.0392）与 central 95% matched-control range；明确不是随机置换检验，五项名义 P 均达到该下限、BH q = 0.212。", "§2.5；§5.5；Fig7 图注；S16/S40；README", "已关闭"],
["4", "Methods 可复现性不足与口径矛盾：只写 seed 20261225，但独立切片 niche permutation/matched-control 实际用 20261224；未写 500 个随机 96 基因集只按 mean-expression decile 匹配且 pool 限定 ≥5% spot 表达、未匹配 detection；称 BH families prespecified 与事后 96 基因集/90 marker tests 设计冲突；未写 marker panel 是 10 基因 × 9 区室 = 90 tests，miRNA 是每基因最多 908 个 eligible miRNAs。", "§5.4/5.5/5.7 补齐：bootstrap/random-gene-set/NNLS simulation seed 20261225，独立切片 niche permutation/matched-control seed 20261224；random 500×96 基因集仅按 mean-expression decile 匹配、pool 为 ≥5% spot 表达、未匹配 detection；BH 家族改称 defined analytical families；marker panel 明确 10 genes（9 screen-positive + ACTR2）× 9 compartments = 90 tests，miRNA 每基因最多 908 eligible；S51 的无进展生存模型说明 complete-case 口径。", "§5.4；§5.5；§5.7；S16/S36/S39；中文版", "已关闭"],
["5", "S2 旧值残留：v41_weighting_scheme_ranges.csv 的 ACTR2 range_text 仍写 −0.285 to −0.000，与 min −0.2849/max −0.0002 及正文冲突。", "源表 range_text 改为 −0.285 to −0.0002，重建 S2；正文 Abstract、§2.5 与中文版一致。", "S2；Abstract；§2.5；中文版", "已关闭"],
["6", "S31 可追溯性不足：只有最负相关 miRNA 的 rho/FDR，没有 miRNA 名称与非缺失 n；审稿人无法把 ITGB1 的 FDR 2.1×10⁻¹¹ 对应到 hsa-miR-378a-5p 和样本量 301，也无法看到 ACTR2 n = 287。", "S31 增加 top_negative_mirna_name 与 top_negative_mirna_n：ITGB1 hsa-miR-378a-5p n = 301；ARPC1B hsa-miR-23b-3p n = 301；ACTR2 hsa-miR-20b-3p n = 287；无名称时不伪造注释并以 NaN 保留。", "S31；source_tables/v42_nine_gene_audit.csv；README", "已关闭"],
["7", "甲基化方向措辞错误：GSK3B promoter methylation rho 0.1136、P = 0.0485 是弱正相关，v44 写 negative for GSK3B。", "§2.2 改为 weakly positive for GSK3B (rho = 0.114, P = 0.049), and not significant for ARPC5 (0.010) or SLC38A7 (−0.090)；中文版同步。", "§2.2；中文版", "已关闭"],
["8", "审稿人可见文本残留修订措辞：P81 写 corrected per-feature unweighted decile mean，S36 描述写 positivity，README S6 也写 positivity/corrected；属于把内部修稿语言带入投稿文件。", "P81 改 restricted per-feature unweighted decile mean；S36 与 README S6 改 epithelial decile overlap diagnostics；全文扫描 corrected/positivity/non-identifiable/permutation floor 均无残留。", "§5.5；S6/S36；README", "已关闭"],
["9", "缺少 TCGA-CSCC 校正总生存分析：主稿只报单变量 OS；审稿人可问肿瘤分期、年龄、分级是否解释 ITGB1/ACTR2 的 OS 关联。放疗字段缺失 26 例且编码混杂（Yes/No/Yes|No/No|Yes），无法可靠校正。", "新增 S51 与 compute_v45_tcga_adjusted_os.R：模型 A 年龄+分期（I–II vs III–IV）complete-case n = 205、53 事件；模型 B 再加 grade_high（G1–G2 vs G3–G4）n = 184、43 事件；表达在全部 250 CSCC 中 z-scale。ITGB1 A HR 1.761（1.320–2.349），P = 1.18×10⁻⁴；B 1.613（1.179–2.206），P = 0.0028，cox.zph global P = 0.36。ACTR2 A 1.387（1.025–1.877），P = 0.034；B 1.427（1.024–1.989），P = 0.036。SLC38A7 边界（A P = 0.0501；B P = 0.0495）。其余七个 screen-positive 校正 P 均 > 0.10。正文明确放疗未校正及其缺失/编码原因。", "§2.2；§2.6；§5.4；S1；S51；中文版；README", "已关闭"],
["10", "GSE44001 直径 0 透明度：14 例记录最大肿瘤直径为 0（5 IA2、9 IB1），v44 只用 diameter>0 敏感性带过，未说明这些患者均无 DFS 事件，0 很可能是缺失值编码。", "正文 §2.2、Table 1 注、S49、中文版与 README 写明：14 例 diameter=0 全部 censored without a DFS event（随访 21.57–75.07 月），zero likely missing-value code；主模型保留 n = 300，complete-case diameter>0 敏感性 n = 286、38 事件仍报告且 PARD6B 稳健（HR 1.550，P = 0.00097），不重定义 criterion。", "§2.2；Table 1 注；S49；中文版；README", "已关闭"],
["11", "Table 2 ACTR2 总体行过度：v44 写 fails all criteria，但 criterion (iv) 是 Not testable；应说明只对可检验标准失败。", "Table 2 与 S31 总体行改 fails all testable criteria (negative worked example)；中文 TABLE2_CN 改“所有可检验标准均失败（反面示例）”。", "Table 2；S31；中文版", "已关闭"],
["12", "中文阅读版滞后：v44 中文 §2.2 仍写 n = 227/43、无零时间删失、无 GSE44001 调整敏感性、无校正 OS；中文 Table 2 Overall 也未同步。", "重写中文 §2.2/§2.6/§5.4/§5.5/§5.7，补 217/41、10/2 零时间删失、S49/S50/S51、ITGB1 校正 OS、直径 0 说明、两套 seed、defined analytical families 与 Table 2 中文行；中文与英文逐段核对。", "中文阅读版全文；Table 2 中文", "已关闭"],
]
table(["#", "学术死敌攻击点（为什么 v44 仍可能被拒）", "v45 实际修稿", "核验位置", "状态"], rows, [0.65, 5.2, 7.9, 2.4, 1.3], font_size=6.45)

h("三、v45 关键数值与源表逐格核对")
para("表 A：独立切片十分位恶性/正常 spot 重叠（S36；总 7,535 spot = 4,914 恶性 + 2,621 正常）。最低两层的正常 spot 仅 16–41 个，而第 2–8 层保留了主体共同支撑，这是主描述估计限定 deciles 2–8 的理由，不是因为全切片 OLS 不可识别。")
table(["Decile", "0", "1", "2", "3", "4", "5", "6", "7", "8", "9"], [
["Malignant", "15", "41", "255", "482", "607", "648", "686", "715", "727", "738"],
["Normal", "739", "712", "499", "271", "147", "105", "67", "39", "26", "16"],
], [1.8, 1.55, 1.55, 1.55, 1.55, 1.55, 1.55, 1.55, 1.55, 1.55, 1.55], font_size=7.0)
para("表 B：TCGA-CSCC 校正总生存（S51；complete-case Cox；表达在全部 250 CSCC 中 z-scale）。模型 A = age + stage_advanced（I–II vs III–IV），n = 205、53 事件；模型 B = age + stage_advanced + grade_high（G1–G2 vs G3–G4），n = 184、43 事件。")
rowsb = []
for _, r in d51.iterrows():
    rowsb.append([r["gene"], "%.3f (%.3f–%.3f), P=%.4g" % (r["HR_age_stage"], r["CI_low_age_stage"], r["CI_high_age_stage"], r["P_age_stage"]), "%.3f (%.3f–%.3f), P=%.4g" % (r["HR_age_stage_grade"], r["CI_low_age_stage_grade"], r["CI_high_age_stage_grade"], r["P_age_stage_grade"])])
table(["Gene", "Model A HR (95% CI), P", "Model B HR (95% CI), P"], rowsb, [1.8, 7.1, 7.1], font_size=6.9)
para("表 C：GSE44001 直径 0 与敏感性。14 例 recorded diameter 0（5 IA2、9 IB1）全部无 DFS 事件（均删失，21.57–75.07 月）；主模型 n = 300、38 事件，diameter>0 敏感性 n = 286、38 事件。PARD6B 三模型（primary / stage-only / diameter>0）HR 1.552 / 1.567 / 1.550，P 0.00098 / 0.00063 / 0.00097；ARPC1B 仅 stage-only 名义显著（P = 0.047），primary P = 0.156、diameter>0 P = 0.167。")
para("表 D：ACTR2 在 GSE171894 的 donor-averaged cell-type mean（S46）：Mast 0.5204、Macrophage 0.5191（范围 0.473110–0.593733）、SMC 0.5158、T cell 0.5156；差异仅 0.0013，正文改“相近”而非“最高”。")
para("表 E：S2 ACTR2 range_text 为 −0.285 to −0.0002（min −0.2849，max −0.0002）；S31 三行关键 miRNA 注释：ITGB1 hsa-miR-378a-5p n = 301、FDR 2.15×10⁻¹¹；ARPC1B hsa-miR-23b-3p n = 301、FDR 6.94×10⁻⁷；ACTR2 hsa-miR-20b-3p n = 287、FDR 2.90×10⁻⁴。")

h("四、“无法修掉的拒稿点”在 v45 的处理")
para("第一，没有阳性候选这一主结论保持不变：0/9 同时满足 (i)–(iii)，ACTR2 仅作 negative worked example，criterion (iv) 仍为 Not testable；新增的校正 OS 不用于重定义 criteria，也不制造新阳性。第二，ACTR2 的校正 OS 关联（A P = 0.034，B P = 0.036）与 ITGB1 的校正 OS 关联（A P = 1.18×10⁻⁴，B P = 0.0028）均在正文明确报告为探索性总生存敏感性，不改变证据分级，且 ITGB1 未通过 criterion (i) 的平台/LOO 一致性，说明不能把单一人群 OS 关联写成 validated candidate。第三，放疗未校正的局限已明写（缺失 26 例、编码混杂），不伪造多重插补结果。第四，单切片、单对单细胞、小 ADC 队列与无湿实验仍是 scope limits；criterion (iv) 仍无法用公开数据检验。第五，代码与存档：GitHub 仓库作者为 Jinxin Wu、Shengdi Miao、Yang Liu；主稿 Data/Code Availability 使用 Zenodo concept DOI https://doi.org/10.5281/zenodo.25665980，v45 包作为同一概念 DOI 下的新版本上传。")

h("五、v45 交付与核验摘要")
para("主稿：%d 个非空段落；%d 个表（Table 1 = 11×4；Table 2 = 6×5；缩写表 36×2）；%d 个内嵌主图；Abstract %d 词；%d 条顺序编号参考文献。主稿扫描无 v44 内部版本号、withdrawn、four-stage、During revision、corrected、positivity、non-identifiable、permutation floor 等修订过程/错误措辞；含 Zenodo concept DOI 与 GitHub URL。" % (
    len(ps), len(md.tables), len(md.inline_shapes), abs_words, nref))
para("补充工作簿：%d 个工作表（README 置首 + 46 个数据表）；S1 为 67 行数据（20 行 TCGA 单变量 + 10 行 GSE44001 单变量 + 10 行 GSE44001 校正 + 7 行 ITGB1 TME 敏感性 + 10 行 TCGA age+stage + 10 行 TCGA age+stage+grade）；S31 为 10 行 × 58 列（含 top_negative_mirna_name/n）；S51 为 10 行 × 13 列；S36 含十分位重叠诊断；source_tables 含 %d 个源表文件，code 含 %d 个脚本文件。" % (nsheet, nst, ncode))
para("中文阅读版：131 段、3 表、7 图、28 refs，已同步 v45 全部科学修改（ACTR2 相近而非最高、empirical matched-control floor、−0.0002、217/41、零时间删失、校正 OS、GSE44001 直径 0、S49–S51、两套 seed 与 defined analytical families）。")

h("六、v45 冻结前最终一致性复核")
rows4 = [
["1", "是否撤掉 non-identifiable/positivity 并改为重叠稀疏/模型外推？", "是；主稿、Fig6 图注、S6/S36、中文版一致；S36 提供 10 个 decile 的恶性/正常 spot 计数。"],
["2", "ACTR2 是否不再写 macrophage highest？", "是；改为 mast/macrophage/SMC/T 相近（0.516–0.520），与 S46 donor mean 一致；Fig3C 无需改动。"],
["3", "匹配对照是否改称 empirical matched-control 且不再称 permutation？", "是；Results、Methods、Fig7 图注、S16/S40、README 与中文版一致；2/51 下限披露保留。"],
["4", "两套 seed、random gene set 匹配、defined analytical families、90 marker tests、908 miRNA 是否全部写明？", "是；§5.4/5.5/5.7 与中文版同步，S16/S36/S39 表注/README 一致。"],
["5", "S2 ACTR2 range_text 与 S31 miRNA 名称/n 是否已写入工作簿？", "是；S2 range_text = −0.285 to −0.0002；S31 的 ITGB1/ARPC1B/ACTR2 top name 与 n = 301/301/287 可查。"],
["6", "S51 校正 OS 数值是否与源表、正文、中文、README 一致？", "是；ITGB1 A 1.761 (1.320–2.349) P=1.18e−4、B 1.613 (1.179–2.206) P=0.0028；ACTR2 A 1.387 (1.025–1.877) P=0.034、B 1.427 (1.024–1.989) P=0.036；n=205/53 与 184/43。"],
["7", "GSE44001 直径 0 是否在正文、表注、S49、中文、README 写明且主模型不变？", "是；14 例全部 censored without DFS event，0 likely missing-value code；primary n=300，diameter>0 n=286、38 事件。"],
["8", "Table 2 ACTR2 与中文 Table 2 Overall 是否改 all testable criteria？", "是；英文 Table 2 与 S31、中文 TABLE2_CN 一致；0/9 主结论不变。"],
["9", "中文阅读版是否无 v44 滞后与旧值？", "是；已扫 227/43、old n、positivity、non-identifiable、old miRNA、−0.000 等均无残留。"],
["10", "工作簿 sheet 数与 README、主稿 S1–S51 是否一致？", "是；README + 46 数据表 = 47 sheets；主稿 Supplementary Materials 与 S1/S2/S6/S31/S36/S49/S50/S51 引用齐全。"],
]
table(["#", "最终核对项", "v45 核验结果"], rows4, [0.65, 7.3, 9.5], font_size=6.85)
para("复核后，英文主稿、中文阅读版、Supplementary_Tables_v45.xlsx、S1/S2/S6/S31/S36/S49/S50/S51、README_v45.md、Fig6 图注与源表在空间重叠诊断、ACTR2 细胞类型表述、matched-control 语言、Methods 可复现性、校正 OS、GSE44001 直径 0 与 Table 2 上完全同口径。最终由 verify_v45.py 做程序化强断言。")

doc.save(OUT)
print("saved", OUT, "paras", len(ps), "tables", len(md.tables), "images", len(md.inline_shapes), "abs", abs_words, "sheets", nsheet, "code", ncode, "st", nst, "ref", nref)