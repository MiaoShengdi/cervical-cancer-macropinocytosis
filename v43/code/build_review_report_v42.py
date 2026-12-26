# -*- coding: utf-8 -*-
"""Build Review_Report_v41_to_v42.docx: hostile review and v42 fixes."""
import os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v42_high_density"
OUT = os.path.join(ROOT, "Review_Report_v41_to_v42.docx")
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v42_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v42.xlsx")

doc = Document()
for s in doc.sections:
    s.top_margin = Cm(1.8); s.bottom_margin = Cm(1.8); s.left_margin = Cm(2.0); s.right_margin = Cm(2.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(9.8)
st._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
st.paragraph_format.space_after = Pt(3); st.paragraph_format.line_spacing = 1.16

def title(t):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(t); r.bold = True; r.font.size = Pt(15); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")

def h(t):
    p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(9); p.paragraph_format.space_after = Pt(2)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(11.2); r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")

def para(t):
    p = doc.add_paragraph(); p.add_run(t); return p

def table(headers, rows, widths, font_size=7.4):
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

title("v41 → v42 拒稿级审稿与修稿说明")
para("审稿对象：v41 主稿、Supplementary_Tables_v41.xlsx 与 GitHub release v41.0.0。立场：假想一名想阻止本文发表的学术死敌，以“内部不一致、选择性报告、过度声称、事实错误、修订痕迹外泄”五类拒稿理由逐条攻击，然后逐条修掉。日期：2026-12-27。交付：v42_high_density。")

h("一、总体结论")
para("v41 已经解决了“只审三个 focal 基因”和“没有九基因证据矩阵”的主要反对意见，但仍留下四类足以被拒稿的攻击面。第一，九基因扩展只做到 TCGA、GSE44001 和全切片深度加权，bulk 平台/留一法、ADC、单细胞、受限上皮空间四层仍停在三个基因，审稿人可指为选择性扩展。第二，Table 2 和摘要存在四处可被逐字抓住的内部不一致：把 27 项检验写成“全部 q = 0.212”；把 PARD6B 写成“唯一 restricted 为正”（ARPC5 受限区也为正）；criterion (ii) 对 k = 1 的处理未定义；把 PIK3CA、DHODH 写成“uncertain”却同时列 Fail。第三，ACTR2 在正文被引用多组学结果，S31 却没有对应行；GSE171894 的 ACTR2 4/4 一致结果未写；ITGB1–巨噬细胞 FDR = 0.255 被写成 inverse association。第四，主稿、补充材料与工作簿 README 仍大量保留“本次修稿撤下四阶段层”“上一版本保留的表”“此前 n = 259 计数错误”“release v41.0.0 / Zenodo 未铸造”等修订过程语言；Fig1A 还把 k = 3 / k = 2 写死在流程框里。这些不是科学边界，而是会被审稿人直接用来质疑“稿件是否干净、是否严谨、是否在回复信和正文之间混用版本”的硬伤。")
para("v42 用三项动作处理：(1) 把九基因扩展到 bulk 平台/留一法、ADC 发现与扩展、公开单细胞、独立切片受限上皮空间四层，形成 S42–S47 与 S31 十行矩阵（九基因 + ACTR2 阴性示例）；(2) 逐一修正上述口径、表格和数字表述，并把“失败 ≠ 无生物学效应、ADC 小样本低估效能”写入局限性；(3) 从英文主稿、中文阅读版、补充工作簿 README 和 S28 中清除全部修订痕迹、内部版本号、不可用的 DOI 声明与“已撤下/已替换/计数错误”叙述，Fig1A 重绘为不绑定 k 的流程描述。")
para("关于“没有阳性候选是否意味着必拒”：这不是可以用措辞修掉的矛盾，而是本研究的数据结论。v42 不再试图把任何基因写成 validated target，而是把论文明确定位为预设四标准的负向证据分级审计：九个基因中 0/9 同时满足 (i)–(iii)，criterion (iv) 统一声明为公开数据不可检验。这样审稿人无法以“过度声称”“把相关当因果”“把阴性写成阳性”为由拒稿。若审稿人仍以“必须有阳性靶点”拒稿，那属于期刊 scope 选择，不应通过编造阳性结果来迎合；本文在 Biomolecules 的 negative/reproducibility audit 范围内成立。")

h("二、假想学术死敌的逐条攻击与 v42 修稿")
rows = [
["1", "110 基因筛出 9 个 screen-positive，正文只深入审计 3 个，另 7 个只完成 TCGA 和生存；bulk 平台/LOO、ADC、单细胞、受限空间仍停在 focal three。这是选择性报告。", "九基因全部补算：S42 bulk CSCC 平台敏感性与留一法；S43 ADC 发现与扩展（每基因 k）；S44–S46 公开单细胞描述；S47 受限上皮十分位 2–8 空间；S31 九基因 + ACTR2 十行证据矩阵。正文 §2.1–2.6、Table 1/2 与图注同步注明七基因未进入蛋白、去卷积和通路层。", "§2.1–2.6；Table 2；S31、S42–S47；Fig1 图注", "已关闭"],
["2", "把 PARD6B 写成“唯一 restricted harmonic + restricted OLS 为正”，但 ARPC5 受限区也是正（+0.143）。这是可被源表直接证伪的陈述。", "改为“PARD6B 是唯一在全切片上皮校正 WLS、受限 harmonic、受限 OLS 三项必需分析均为正的基因”。ARPC5 另句写明 restricted 正但 full-section WLS 为负（−0.068，P = 0.038），故 schema-dependent。Table 2 criterion (iii) 仅 PARD6B 记 Pass。", "§2.5；Table 2；S47", "已关闭"],
["3", "“27 项 matched-control 全部 BH q = 0.212”写错；BH q 随 P 变化，只有五项名义检验各自 q = 0.212。", "全文改为“None of 27 survived BH correction (minimum q = 0.212)”；正文五项 nominal tests 各 q = 0.212；Table 2 note 与 Fig7 图注同义。", "Abstract；§2.5；Table 2 note；Fig7 图注", "已关闭"],
["4", "criterion (ii) 对 ADC 发现集 k = 1 的基因直接记 Fail，等于把“无法检验”当“已证伪”；PARD6B k = 0 却记 Not testable，规则不自洽。", "Table 2 note 明写：discovery k = 1 的基因评 Fail，因为不能在两个发现队列同时评估且至少一个集合 nominal P ≥ 0.05；PARD6B（discovery k = 0）为 Not testable。局限性补一句：未达标准表示公开证据不足，不是无生物学效应；ADC 发现队列 18/16 例，若干 criterion (ii) 失败是效能不足而非保护性。", "Table 2 note；§3 局限性", "已关闭"],
["5", "Table 2 把 PIK3CA、DHODH 写成“uncertain”，却在 Fail 列同时列出，属于含糊其辞。", "改为具体：PIK3CA restricted OLS 为正（+0.121，P = 0.0086）但 harmonic CI 跨零；DHODH 为零；其余 GSE44001 阴性。", "Table 2 (iii)", "已关闭"],
["6", "Table 2 Overall 只写“ITGB1、ARPC1B、SLC38A7、DHODH：(i) fail”，读者会误以为它们仅失败 (i) 而未评 (ii)/(iii)。", "Overall 改为“failed (i), including criteria (ii)–(iii)”；ACTR2 单列 fails all criteria。", "Table 2 Overall", "已关闭"],
["7", "正文 §2.2 引用 ACTR2 多组学相关，但 S31 仅有九个 screen-positive 基因，ACTR2 无行可查。", "S31 追加 ACTR2 阴性示例行，使用同一字段并逐项判 Fail / not a screen-positive；S31 现为十行（九基因 + ACTR2）、56 列。", "S31；§2.2 引用句", "已关闭"],
["8", "GSE171894 段只写五个基因不一致，却漏掉 ACTR2 在 4/4 供体一致的结果，属选择性引用。", "§2.3 补入 ACTR2（4/4，negative worked example），并保留 GSK3B、PIK3CA、SLC38A7、PARD6B、DHODH 不一致的表述。", "§2.3；S44、S46", "已关闭"],
["9", "ITGB1 与巨噬细胞 rho = −0.099、FDR = 0.255，被写成 inverse association，等于把非显著负值当结论。", "改为“weak inverse association that was not significant after FDR correction (−0.099, FDR = 0.255)”。", "§2.2", "已关闭"],
["10", "Table 1 平台顺序写反/含糊：GPL201 为 29/12，GPL6244 为 18/5；应说明谁替换谁。", "Table 1 写为“GPL6244 replaces GPL201 (18/5 in place of 29/12) where a GPL201 probe exists and is added as a fourth cohort for ITGB1, SLC38A7, PARD6B and DHODH”。中英文同步。", "Table 1；§2.1；§5.2", "已关闭"],
["11", "Table 1 蛋白行写“Three antibodies”，但 HPA 对 ITGB1、ARPC1B、ACTR2 各两个抗体，共六个。", "改为“Three proteins (six antibodies); 51 paired proteomes”。", "Table 1 蛋白行", "已关闭"],
["12", "Fig1A 工作流把“CSCC k = 3 / ADC k = 2”写死；实际每基因 k 随探针可用性变化（CSCC 2–4；ADC extended 1–3）。", "重绘 Fig1A：流程框改为“CSCC screen + sensitivity / ADC discovery + extension”；k 仅在 Fig1B 按基因标注，图注解释 k 为贡献队列数。", "Fig1A/B；Fig1 图注", "已关闭"],
["13", "主稿保留了“During revision”“the four-stage layer was withdrawn”“earlier exploratory analysis”“accounting error has been corrected”“previously reported 34 samples”等修订过程语言；审稿人读到的是回复信，不是干净稿件。", "从英文主稿、中文阅读版、Fig1 图注、Methods、Supplementary Materials、Ethics、Acknowledgments 中全部删除被撤层、旧 n = 259 计数错误、此前报告值、修稿期间等表述；Methods 只保留当前数据与当前口径。", "全文；Fig1 图注；§5.1–5.7", "已关闭"],
["14", "Code Availability 写“release v41.0.0”“Zenodo DOI not yet minted”“no DOI fabricated”，把内部版本与未完成行政动作暴露给审稿人。", "主稿删除 release 号、内部脚本名与未完成 DOI 状态；在 Code Availability 与 Data Availability 写入已发布的 Zenodo DOI（https://doi.org/10.5281/zenodo.25665980）和公开 GitHub 仓库 URL，仓库作者 Jinxin Wu、Shengdi Miao、Yang Liu。", "Data/Code Availability；§5.7", "已关闭"],
["15", "Supplementary Materials 正文与工作簿 README 写“上一版本保留的表”“S8/S10/S14/S24/S27 已撤下”“S31 replaced”“Stale v41 text removed”“NOT yet minted”；S28 备注还写“four-stage rows removed with the withdrawn layer”。", "Supplementary Materials 改为直接索引现有 S1–S47；工作簿 README 重写，删除全部版本号、替换/撤下/陈旧文本说明，并写入真实 Zenodo DOI 与 GitHub 仓库地址；S28 备注改为“BH and Holm across all 27 matched-control tests”。全簿扫描无 v41/v42/withdraw/four-stage/revision/stale。", "Supplementary Materials；README sheet；S28", "已关闭"],
["16", "中文阅读版仍残留“本次修稿”“撤下”“上一版本”等表述，与英文版不一致。", "中文阅读版同步重写并重建（131 段、3 表、7 图、28 refs）；扫描无“本次修稿/撤下/早期版本/上一版本/修稿期间/四阶段”。", "中文阅读版全文", "已关闭"],
["17", "论文没有阳性候选，审稿人会说“nothing novel, reject”。", "不制造阳性。定位为负向证据分级审计：贡献是统一四标准 + 110 基因筛选背景 + 九基因全层证据矩阵 + 可复现源表；结论为“public data do not validate any candidate”，并给出 GSK3B/ARPC5/PARD6B 三个分层假设供后续验证。", "Title；Abstract；§1；§4", "已转换为可辩护主张"],
["18", "候选基因是 post hoc 选出，110 基因集合人工整理，无预注册；所有 P 值都被选择历史污染。", "§1、§3、§5.6 明写：探索性流程、非系统整理、无预注册、P 值未按选择历史校正；同时说明外部失败判定依赖方向、CI 与独立数据集，不依赖发现 P 值。", "§1；§3；§5.6", "已披露边界"],
["19", "一张 CSCC 切片、GSE168652 一对患者、GSE171894 四例无正常、TCGA-ADC 仅 10 个 OS 事件；无法做供体水平验证。", "全部写成 scope limits：spot 水平 P 仅用于审计；不作 donor-level 推断；不声称外部验证；PARD6B 的 (iii) 通过不改变 overall “not validated (hypothesis only)”。", "§2.3–2.5；§3；Table 2", "已披露边界"],
["20", "criterion (iv) 没有任何功能/药理数据，Table 2 却把它当“未通过”。", "Table 2 criterion (iv) 全列 Not testable；note 与 §2.6、Conclusions 均声明 criterion (iv) 在本研究公开数据中不可检验；overall 只按 (i)–(iii) 判定 0/9。", "Table 2；§2.6；§4", "已关闭"],
["21", "没有湿实验，却使用“validated/functional”类词。", "全文未声称湿实验；阳性措辞仅用 association/hypothesis；所有候选结论为 “not validated”；criterion (iv) 未检验；§4 明写全部结果为 in silico。", "Abstract；§4；§5", "已关闭"],
["22", "Table 2 四条标准是否又一次 post hoc 拼凑？", "Methods §5.6 明写四条标准为本审计形式化并统一应用，因审计为 post hoc，它们是 grading rules 而非 preregistered validation criteria。", "§5.6", "已披露边界"],
]
table(["#", "学术死敌攻击点（为什么足以拒稿）", "v42 实际修稿", "核验位置", "状态"], rows, [0.7, 5.0, 8.2, 2.6, 1.7], font_size=7.0)

h("三、九基因证据分级结果（与 v42_nine_gene_audit.csv / S31 逐格一致）")
rows2 = [
["GSK3B", "Pass：+0.685（P = 5.6 × 10⁻⁹，k = 4）；platform +0.600（P = 7.2 × 10⁻⁹）；LOO max P = 2.6 × 10⁻⁵", "Pass (nominal)：discovery +0.346（P = 0.026）；extended +0.223（P = 0.037）", "Fail：restricted harmonic −0.052（CI −0.135–0.030）；OLS +0.046（P = 0.34）；GSE44001 adj HR 1.065（P = 0.727）", "Not validated"],
["ARPC1B", "Fail：+0.898（P = 4.1 × 10⁻⁵，k = 4），但 GSE6473 方向相反", "Fail：extended +0.495（P = 0.099）", "Fail：GSE44001 adj HR 1.315（P = 0.156）；空间负", "Not validated"],
["PIK3CA", "Pass：+0.644（P = 2.0 × 10⁻⁴）；platform +0.374（P = 0.028）；LOO max P = 0.030", "Fail：extended +0.289（P = 0.073）", "Fail：restricted OLS +0.121（P = 0.0086）但 harmonic +0.046（CI −0.028–0.119）跨零", "Not validated"],
["ITGB1", "Fail：primary +0.478（P = 4.3 × 10⁻⁴），加入 GPL6244 后 +0.283（P = 0.118），LOO max P = 0.076", "Fail：extended +0.688（P = 0.132）", "Fail：restricted harmonic −0.166（CI −0.247 to −0.088）；GSE44001 null", "Not validated"],
["SLC38A7", "Fail：+0.305（P = 0.0014），LOO max P = 0.170", "Fail：extended −0.060（P = 0.563）", "Fail：restricted harmonic −0.108（CI −0.196 to −0.022）；OLS −0.037（P = 0.475）", "Not validated"],
["ARPC5", "Pass：+0.615（P = 0.0033）；platform +0.456（P = 8.3 × 10⁻⁹）；LOO max P = 0.033", "Pass (nominal)：discovery +0.823（P = 0.0017）；extended +0.668（P = 0.0055）", "Fail：full-section WLS −0.068（P = 0.038）尽管 restricted harmonic +0.143（CI 0.063–0.220）、OLS +0.131（P = 0.0066）", "Not validated"],
["PARD6B", "Fail：−0.988（P = 1.2 × 10⁻⁹，k = 2）；platform −0.553（P = 0.216）", "Not testable：discovery k = 0；extended k = 1 +1.144（P = 2.2 × 10⁻⁶）", "Pass：GSE44001 adj HR 1.552（P = 0.00098）；full WLS +0.165（P = 1.8 × 10⁻⁷）；restricted harmonic +0.114（CI 0.034–0.198）；OLS +0.198（P = 1.2 × 10⁻⁴）", "Not validated (hypothesis only)"],
["CTNNB1", "Pass：−0.352（P = 0.0012）；platform −0.321（P = 0.0040）；LOO max P = 0.036", "Fail：extended −0.135（P = 0.329）", "Fail：GSE44001 adj HR 1.246（P = 0.160）；restricted harmonic −0.175（CI −0.257 to −0.098）", "Not validated"],
["DHODH", "Fail：−0.321（P = 0.0041），LOO max P = 0.051", "Fail：extended −0.296（P = 0.088）", "Fail：restricted harmonic +0.049（CI −0.033–0.136）；OLS −0.008（P = 0.873）", "Not validated"],
["ACTR2", "Fail：primary +0.156（P = 0.709，I² = 90.1%）；platform −0.231（P = 0.027）；LOO 0.049–0.642", "Fail：discovery k = 1 +0.865（P = 0.014）；extended k = 2 +0.479（P = 0.149）", "Fail：GSE44001 null；full WLS negative；restricted harmonic −0.040（CI −0.121–0.040）", "Negative worked example"],
]
table(["基因", "Criterion (i) bulk CSCC 平台/LOO", "Criterion (ii) ADC 发现+扩展", "Criterion (iii) 外部 DFS 或稳健空间", "Overall"], rows2, [1.4, 4.3, 3.4, 5.5, 2.1], font_size=6.8)
para("Table 2 的汇总为：criterion (i) Pass = GSK3B、PIK3CA、ARPC5、CTNNB1（4/9）；criterion (ii) Pass = GSK3B、ARPC5（nominal，2/9），PARD6B Not testable；criterion (iii) Pass = PARD6B（1/9）；criterion (iv) 全部 Not testable；Overall 0/9 同时满足 (i)–(iii)。")

h("四、所谓“无法修掉的拒稿点”：v42 的处理方式")
para("第一类，没有阳性候选。这不是数据计算错误，也不能通过换统计模型“修出”阳性；v42 的处理是停止把它包装成发现研究，把 negative evidence-grading audit 作为论文主张。Abstract、§1、§4 的每一句都只声称“现有公开数据不足以验证任何候选”，不声称任何基因生物学无效。审稿人若要求“必须给出一个 validated target”，这是要求改变研究结论，不是要求修稿；本文不以编造阳性作为回应。")
para("第二类，单切片、单对单细胞、小 ADC 队列、无湿实验。这些是公开数据设计边界，不能在本环境修复。v42 不再把它们写成“limitations that could be fixed”或“无法修掉”，而是统一写成 scope limits，并切断其对结论的承重：spot 水平 P 只用于审计；不作 donor-level 推断；PARD6B 的 (iii) 通过不改变 overall “not validated (hypothesis only)”；蛋白、去卷积、通路只到 focal three，并在 Table 2 与 S31 明示七基因未评估。")
para("第三类，criterion (iv) 无可检验数据。v42 把“不可检验”单独列，不与 Fail 混写，并在 Table 2 note、§2.6、§4 重复同一口径。这样审稿人不能再说“把没有做的实验当作失败”。")
para("第四类，代码存档。GitHub 仓库 https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis 已按代码作者 Jinxin Wu、Shengdi Miao、Yang Liu 更新（README/LICENSE/CITATION/.zenodo.json/AUTHORS）；Zenodo 记录 v42 已发布，概念 DOI 为 https://doi.org/10.5281/zenodo.25665980（始终解析至最新 v42 版本）；主稿 Code Availability 与 Data Availability 已写入该 Zenodo DOI 及 GitHub 仓库地址，补充工作簿 README、README_v42 与 §5.7 同步。")
para("综上，v42 已把“结论过度声称、内部数字矛盾、选择性报告、修订痕迹外泄、表格事实错误”这五类可导致拒稿的问题逐条关闭；留下的只有明确披露的研究边界。以假想学术死敌的标准，v42 的目标不是“让审稿人喜欢”，而是让审稿人找不到一个可以写进拒稿信的内部矛盾点。")

h("五、v42 交付与核验摘要")
para("主稿：%d 个非空段落；%d 个表（Table 1 = 11×4；Table 2 = 6×5；缩写表 36×2）；%d 个内嵌主图；Abstract %d 词；%d 条顺序编号参考文献。主稿全文扫描无 v40/v41/v42、withdrawn、four-stage、in-house、During revision、has been corrected、no DOI、previously reported、earlier version 等修订过程字样，并含 Zenodo DOI https://doi.org/10.5281/zenodo.25665980。Fig1 已重绘并内嵌，Fig2–Fig7 沿用并与 v42 图注一致。" % (
    len(ps), len(md.tables), len(md.inline_shapes), abs_words, nref))
para("补充工作簿：%d 个工作表（README 置首 + 42 个数据表）；S31 = 10 行 × 56 列（九基因 + ACTR2）；S42/S43/S44/S47 均 10 行（九基因 + ACTR2），S45/GSE168652 与 S46/GSE171894 为九基因单细胞明细；README 已清除内部版本与修订文字，并写入 Zenodo DOI 与 GitHub 地址。补充材料目录含 %d 个源表文件、%d 个代码文件，requirements_freeze.txt 与 sessionInfo.txt 齐备。" % (nsheet, nst, ncode))
para("中文阅读版：131 段、3 表、7 图、28 refs，已同步 v42 英文稿的全部科学修改与去修订痕迹处理（仅页眉保留 v42 阅读版标识，不作为投稿文件）。")

h("六、v42 交付前最终一致性复核：再次发现并关闭的 7 项内部冲突")
para("在 v42 冻结前，按同等敌意逐段对照主稿、中文阅读版与源表，又发现 7 处可被审稿人逐字抓住的内部不一致；均已写入英文主稿、中文阅读版、补充工作簿与源表，并纳入 verify_v42.py 强断言：")
rows3 = [
["1", "TME 相关上界写成 |rho| ≤ 0.307（这只是 PARD6B–巨噬细胞的绝对值）；源表最大值为 ARPC1B–巨噬细胞 0.335。", "改为 |rho| ≤ 0.335，并写明最大相关为 ARPC1B 与巨噬细胞（0.335），保留 PARD6B −0.307、CTNNB1 −0.290。", "§2.2；Fig2 图注；中文版", "已关闭"],
["2", "模块分解把上皮校正 WLS 范围（−0.274 至 −0.017）误写成深度加权 A–D 范围；源表 depth-weighted A–D 实为 +0.005 至 +0.132，WLS A–E 为 −0.274 至 −0.016。", "英文与中文 Results/Discussion 同步改为：深度加权 A–D +0.005 至 +0.132，仅 F 在上皮校正后为正，WLS A–E −0.274 至 −0.016。", "§2.5；§3；Table S29", "已关闭"],
["3", "把 sign-oriented 分数说成对 99 个基因定向；源表实际只纳入 95 个有明确促进/抑制注释的基因（84 + 11），排除 4 个 context-dependent 基因。", "改为 95 个有注释的促进或抑制基因（84 促进 + 11 抑制，排除 4 个背景依赖基因）；99 基因仅保留指可检出的 unsigned MPscore。", "§2.5；§3；Table S29", "已关闭"],
["4", "局限性写“complete-case 模型未插补并排除 227 例 CSCC 中的 43 例”；现行 TCGA-CSCC 生存为 227/250，因缺随访排除 23 例，43 是旧多变量模型的残留数字。", "改为“TCGA-CSCC 生存纳入 250 例中的 227 例（23 例因缺随访排除），未插补”；与 Table 1、§5.4 和 S1 对齐。", "§3；Table 1；§5.4", "已关闭"],
["5", "正文与 Methods 仍称“the virtual perturbation analyses below remain restricted…”并列入分析范围，但 v42 已无虚拟扰动结果，属悬空引用。", "删除 Results、Discussion、Methods 中全部 virtual-perturbation 提法；范围限制改为蛋白、去卷积与通路分析，不留不存在的结果引用。", "§2.3；§3；§5.6", "已关闭"],
["6", "中文阅读版 Fig2 图注残留“此前的 n = 259 面板计入了重复 aliquot，现已替换”这一修订过程句；英文版已删。", "删除中文图注该句，确保中文版图注与英文版及 250 例 SCC 口径一致。", "中文版 Fig2 图注", "已关闭"],
["7", "S1_Survival 仍为旧 v8 生存稳健性表：ITGB1 单变量 OS HR 1.7107 与现行 Figure 2 的 1.606 冲突，GSE44001 ITGB1 1.1114/ARPC1B 1.3056 也与现行 1.014/1.315 冲突，且保留未在 Methods 描述的 Firth/DSS/complete-case 行。", "S1 以现行源表重建：TCGA-CSCC/ADC 九基因+ACTR2 单变量 OS、GSE44001 单变量与直径+分期校正 DFS、TCGA-CSCC ITGB1 的 7 个 TME 敏感性模型；用当前表达/临床/TME 表重算，单变量 HR 1.606 与 Fig2 一致，TME 校正 HR 1.486–1.684（均 P ≤ 0.0061），删除过期旧行并更新 README。", "S1；§2.4；§3；§5.4；§5.6", "已关闭"],
]
table(["#", "最终一致性复核发现的问题", "实际修复", "位置", "状态"], rows3, [0.7, 5.0, 8.0, 2.1, 1.7], font_size=7.0)
para("复核后，主稿、中文阅读版、S1/S29/S31、README 与源表在 TME 相关、模块分解、基因计数、样本量、TME 校正生存与虚拟扰动范围上完全同口径；最终 zip 重新打包，verify_v42.py 全量断言通过。")

doc.save(OUT)
print("saved", OUT, "paras", len(ps), "tables", len(md.tables), "images", len(md.inline_shapes), "abs", abs_words, "sheets", nsheet, "code", ncode, "st", nst, "ref", nref)