# -*- coding: utf-8 -*-
import os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v44_high_density"
OUT = os.path.join(ROOT, "Review_Report_v43_to_v44.docx")
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v44_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v44.xlsx")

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

title("v43 → v44 拒稿级审稿与修稿说明")
para("审稿对象：v43 主稿、Supplementary_Tables_v43.xlsx、v43 源表与公开代码包。立场：假想一名要在投稿前把本文驳回的学术死敌，以“miRNA 相关计算把缺失值当均值、生存风险集含零时间删失记录、GSE44001 校正模型未做敏感性分析、源表版本互相冲突、匹配对照 P 值下限未披露、方法公式不完整”六类硬伤逐条攻击，然后逐条修掉。日期：2026-12-27。交付：v44_high_density。")

h("一、总体结论")
para("v43 已关闭受限空间估计量、criterion (iii) 唯一化、PARD6B 队列计数、探针数、S6 错误和窗口敏感性等问题。但按同等敌意检查代码和源表后，v44 仍发现六类可被审稿人直接写进拒稿信的实质问题。第一，v41 遗留的 TCGA miRNA 相关脚本先对 miRNA 秩矩阵执行 np.nan_to_num（把缺失值置 0，即均值），再按全部 301 例计算 Spearman；只在部分肿瘤中有观测的 miRNA 因此被系统性稀释。原稿 ITGB1 hsa-miR-378a-5p FDR 9.1×10⁻¹¹、ARPC1B hsa-miR-23b-3p FDR 2.2×10⁻⁶ 受此影响。第二，TCGA-CSCC 227 例有随访者中 10 例、ADC 43 例中 2 例为 OS_time = 0 且 OS_event = 0 的零时间删失记录；它们不进入任何风险集，有效样本应为 217 例 CSCC（54 事件）和 41 例 ADC（10 事件）。第三，GSE44001 主校正模型包含 14 例最大肿瘤直径为 0 的患者（5 例 IA2、9 例 IB1），未报告去掉直径或去掉这 14 例后的敏感性；第四，v44 源表目录中仍保留与当前九基因口径冲突的 legacy 表（table_target_multiomics_summary.csv、table_TME_target_cor.csv、table_multiomics_variance_decomposition.csv、table_survival_robustness_v8.csv、tcga_multivariable_cox_summary.csv），若随包提交，审稿人会发现同一 ACTR2 的 CNV/甲基化/TME 数值在两处不同。第五，S16/S40 五项名义显著匹配对照检验的 raw two-sided P 全部等于 0.039216 = 2/51，这是 50 个对照可达到的经验下限，原稿只写“P = 0.039”而未说明下限，读者会误以为五项独立达到 p≈0.04。第六，Methods 5.5 只写 harmonic bootstrap 和 overlap weighting 名称，没有给出权重公式、bootstrap 分层方式和 OLS 协变量，方法不可复现。")
para("v44 的动作：先重算源表，再同步正文、图注、表注、中文阅读版、工作簿、README 与审稿报告。(1) 新写 compute_v44_mirna_pairwise.py：每个 miRNA 在非缺失样本中 pairwise-complete 计算 Spearman，要求 n≥100（每基因 908 个可检验 miRNA），BH 在每基因 908 个可检验 miRNA 内进行，全部九个基因重新计算并覆盖 S31；(2) 新写 compute_v44_survival_sensitivity.R：排除零时间删失记录，重算 TCGA 与 ITGB1 TME 敏感性模型，并输出保留与排除的 HR/P 最大差异；(3) 新写 GSE44001 调整敏感性脚本，输出 primary_adjusted、stage_only、diameter_gt0_adjusted 三个模型共 30 行（S49）；(4) 删除五个冲突 legacy 源表，用新脚本重算 ACTR2 的 CNV、10 个启动子探针甲基化、TME、四区组 R²、SCC marker 与 miRNA，生成 v44_tcga_actr2_* 五个新表，S31 的 ACTR2 行改由新表构造；(5) 在 Results 2.5、Methods 5.5、Table S50 与 README 写明 2/(50+1)=0.0392 的经验 P 下限，并写清五项名义检验均达到该下限；(6) Methods 5.5 补齐 harmonic 权重 n_m,d × n_n,d/(n_m,d + n_n,d)、overlap 权重 logistic 模型及分层 bootstrap、decile-FE OLS 的 log nCount/log nFeature/decile 指示变量与 HC3 标准误。")

h("二、v43 的六类硬伤与 v44 修稿")
rows = [
["1", "miRNA 缺失值处理 BUG：compute_v41_tcga_9genes.py 对 2200 个 miRNA 的秩矩阵做 np.nan_to_num(R) 后按全部 301 例计算相关，相当于把缺失观测当作均值 0，稀释了仅在 105/129/287 例有观测的 miRNA 相关。原稿 ITGB1 FDR 9.1×10⁻¹¹、ARPC1B FDR 2.2×10⁻⁶ 均来自该错误矩阵。", "新写 compute_v44_mirna_pairwise.py：逐 miRNA 在非缺失样本中 pairwise-complete Spearman，要求 n≥100（每基因 908 个 eligible miRNA），BH 在每基因 908 个可检验 miRNA 内校正，按最小 P 选择最负相关 miRNA；九基因全部重算并更新 v42_nine_gene_audit.csv、v41_nine_gene_audit.csv、S31；删除错误旧表。ITGB1 hsa-miR-378a-5p rho −0.4173，FDR 2.1×10⁻¹¹；ARPC1B hsa-miR-23b-3p rho −0.3333，FDR 6.9×10⁻⁷；ACTR2 hsa-miR-20b-3p rho −0.2817，n = 287，FDR 2.9×10⁻⁴。", "§2.2；Table S31；Methods 5.4；中文版；README", "已关闭"],
["2", "TCGA 零时间删失记录：CSCC 227 例有随访者中 10 例、ADC 43 例中 2 例为 time 0 且 event 0，不进入风险集；原稿所有生存表写 n = 227/43。", "排除后有效风险集为 CSCC 217 例（54 OS 事件）、ADC 41 例（10 OS 事件）；保留与排除的 HR/P 最大绝对差异 < 10⁻¹⁵（CSCC max |ΔHR| 4.4×10⁻¹⁶、max |ΔP| 4.4×10⁻¹⁶；ADC 4.4×10⁻¹⁶ 与 8.0×10⁻¹⁶），结论不变。Table 1、Results 2.2、Methods 5.4、Figure 2 图注、Limitations、S1、S31、S50 与中文版全部改为 217/41，并保留 227/43 随访数说明。ITGB1 TME 敏感性模型同批按 217 例重算：HR 1.488–1.687，combined 1.623，均 P ≤ 0.0061。", "Table 1；§2.2；§3；§5.4；Fig2 图注；S1/S31/S50；中文版", "已关闭"],
["3", "GSE44001 校正模型未做敏感性：主模型同时校正肿瘤直径与分期（IB2/IIA vs IA2/IB1），其中 14 例最大直径记录为 0（5 IA2、9 IB1）；若审稿人要求去掉直径或排除这 14 例，原稿没有结果。", "新增 S49（30 行 = 10 genes × 3 models）：primary_adjusted、stage_only、diameter_gt0_adjusted（n = 286，38 事件）。PARD6B 稳健：primary HR 1.552 P = 0.00098；stage-only 1.567 P = 0.00063；diameter>0 1.550 P = 0.00097。ARPC1B 仅在省略直径时名义显著（stage-only 1.442 P = 0.047），primary P = 0.156，diameter>0 P = 0.167。正文 §2.2、Table 2 note、Methods 5.4/5.6、中文版与 README 均写明敏感性结果且不用于重定义 criterion (iii)。", "§2.2；Table 2 note；§5.4/5.6；S49；中文版", "已关闭"],
["4", "源表版本冲突：v44 源表目录仍保留五个 legacy 文件，其 ACTR2 multiomics/TME/variance 与九基因新口径不一致；若随包提交，审稿人可发现同一指标两套数值。", "删除 table_target_multiomics_summary.csv、table_TME_target_cor.csv、table_multiomics_variance_decomposition.csv、table_survival_robustness_v8.csv、tcga_multivariable_cox_summary.csv；新写 compute_v44_actr2_tcga.py 与甲基化提取脚本，重算 ACTR2：CNV 0.3084（n = 290）、promoter methylation −0.0138（10 个 promoter probes，n = 302）、macrophage 0.0740、CAF 0.0798、endothelial −0.0051、T cell −0.0069、cytotoxic −0.0177、4-block R² 0.1124（adj 0.1000）；生成 v44_tcga_actr2_* 五个新表，S31 的 ACTR2 行改由新表构造。", "source_tables；S31；README；CODE_MANIFEST", "已关闭"],
["5", "匹配对照经验 P 值下限未披露：每个候选 50 个对照，双侧经验 P 最小只能是 2/(50+1) = 0.039216；S16/S40 五项名义显著的 raw P 全部等于该值，原稿只写 0.039，读者会误以为独立达到常规显著性。", "Methods 5.5、Results 2.5、Figure 7 图注、Table S16/S40 说明与 README 明确写“smallest attainable empirical two-sided P = 2/(50+1) = 0.0392（one-sided 1/51 = 0.0196）；five nominal two-sided tests all attained this floor”，并将 q = 0.212 表述为 27 项家族最小 q，不改变“未通过 BH 校正”的结论。", "§2.5；§5.5；Fig7 图注；S16/S40；README", "已关闭"],
["6", "Methods 5.5 公式与实现细节缺失：未给 harmonic 权重定义、bootstrap 分层方式、overlap 权重模型、decile-FE OLS 协变量；审稿人无法复现估计量。", "补齐：harmonic 权重 n_m,d × n_n,d/(n_m,d + n_n,d)（即 1/n_m,d + 1/n_n,d 的倒数），2,000 次分层 percentile bootstrap；overlap 权重由恶性指示变量对标准化 log nCount、log nFeature、平方项及交互项的 logistic 模型估计，恶性/正常组内分别 bootstrap 且权重固定；decile-FE OLS 校正 log nCount、log nFeature 与 decile 指示变量，HC3 标准误；英文与中文 Methods 5.5 同步。", "§5.5；中文版", "已关闭"],
["7", "数值精度与文本残留：Abstract/§2.5 把 ACTR2 空间范围写成 −0.000（应为 −0.0002）；ARPC1B 细胞类型范围写 +0.83（应为 +0.834）；ITGB1 TME 敏感性 HR 仍写 1.486–1.684；§2.2 ITGB1/ACTR2 校正后 P 未给出。", "全部修正：ACTR2 −0.285 to −0.0002；ARPC1B +0.17 to +0.834；ITGB1 TME HR 1.488–1.687（combined 1.623）；§2.2 增补 ITGB1 adjusted HR 1.013（P = 0.93）与 ACTR2 adjusted P = 0.76；中文阅读版同步。", "Abstract；§2.2；§2.3；§3；中文版", "已关闭"],
["8", "补充材料编号停在 S48，新分析无表可查；README 未说明零时间删失、直径=0 与配对 miRNA 口径。", "新增 S49（GSE44001 调整敏感性，30 行 × 10 列）与 S50（TCGA 零时间删失审计 2 行 + 逐基因敏感性 20 行）；主稿 Supplementary Materials 改为 S1–S50；工作簿现 46 个工作表（README + 45 个数据表）；README 增加 Survival analysis sets、Matched-control tests 与 S49/S50 条目。", "Supplementary Materials；README；工作簿；中文版", "已关闭"],
]
table(["#", "学术死敌攻击点（为什么 v43 仍可能被拒）", "v44 实际修稿", "核验位置", "状态"], rows, [0.65, 5.2, 7.9, 2.4, 1.3], font_size=6.65)

h("三、v44 关键数值与源表逐格核对")
para("表 A：TCGA miRNA 最负相关结果（pairwise-complete Spearman，n≥100，每基因 908 个可检验 miRNA 内 BH）。")
table(["Gene", "miRNA", "rho", "n", "FDR", "v43 旧 FDR"], [
["ITGB1", "hsa-miR-378a-5p", "−0.4173", "287", "2.1×10⁻¹¹", "9.1×10⁻¹¹"],
["ARPC1B", "hsa-miR-23b-3p", "−0.3333", "301", "6.9×10⁻⁷", "2.2×10⁻⁶"],
["ACTR2", "hsa-miR-20b-3p", "−0.2817", "287", "2.9×10⁻⁴", "2.9×10⁻⁴（未变）"],
], [1.8, 4.2, 2.0, 1.6, 2.4, 4.0], font_size=7.1)
para("表 B：TCGA 零时间删失审计（S50 与 v44_tcga_zero_time_audit.csv）。")
table(["Cohort", "Non-missing follow-up", "Zero-time censored", "Informative n", "OS events", "max |ΔHR|", "max |ΔP|"], [
["TCGA-CSCC", "227", "10", "217", "54", "4.4×10⁻¹⁶", "4.4×10⁻¹⁶"],
["TCGA-ADC", "43", "2", "41", "10", "4.4×10⁻¹⁶", "8.0×10⁻¹⁶"],
], [2.4, 3.0, 2.7, 2.2, 2.0, 2.6, 2.6], font_size=7.1)
para("表 C：GSE44001 调整模型敏感性（S49；n = 300 或 diameter>0 子集 n = 286，38 个 DFS 事件）。")
table(["Gene", "Primary adjusted HR (P)", "Stage-only HR (P)", "Diameter>0 adjusted HR (P)"], [
["PARD6B", "1.552 (0.00098)", "1.567 (0.00063)", "1.550 (0.00097)"],
["ARPC1B", "1.315 (0.156)", "1.442 (0.0472)", "1.306 (0.167)"],
["ITGB1", "1.013 (0.935)", "1.000 (0.998)", "1.019 (0.906)"],
["GSK3B", "1.065 (0.727)", "1.142 (0.458)", "1.067 (0.716)"],
], [1.8, 4.6, 4.4, 5.0], font_size=7.1)
para("表 D：ACTR2 以新脚本重算的 TCGA 多组学（替换已删除 legacy 表；S31 同步）。CNV rho 0.3084（n = 290）；promoter methylation −0.0138（10 个 promoter probes，n = 302）；TME macrophage 0.0740、CAF 0.0798、endothelial −0.0051、T cell −0.0069、cytotoxic −0.0177；四区组 R² 0.1124、adj R² 0.1000；最负相关 miRNA hsa-miR-20b-3p（rho −0.2817，n = 287，FDR 2.9×10⁻⁴）。")
para("表 E：匹配对照五项名义检验（S16/S40）。五项 raw two-sided P 均为 0.039216 = 2/51（双侧下限 2/(50+1) = 0.0392），单侧下限 1/51 = 0.0196；BH q 均 0.212。原文与中文版已明确“均达到该下限”，不改变未通过 BH 校正的结论。")

h("四、所谓“无法修掉的拒稿点”：v44 的处理方式")
para("第一，没有阳性候选。v44 继续不制造阳性：0/9 同时满足 (i)–(iii)，PARD6B 仅保留为 criterion (iii) 通过、需要外部复现的假设；新增敏感性分析不改变任何 Pass/Fail。")
para("第二，零时间删失与直径=0 属于数据质量与模型规范问题，已经修掉：HR/P 不变，但分析集明确为 217/41、GSE44001 主模型 300 例与 diameter>0 286 例，审稿人无法再说风险集或模型口径不清。")
para("第三，单切片、单对单细胞、小 ADC 队列、无湿实验仍是 scope limits；v44 不新增湿实验声明。第四，criterion (iv) 仍为 Not testable；第五，配对 miRNA 重算属于方法学修复，不改变九个基因“无候选通过”的主结论，但使分子层数值可复现。")
para("第五，代码与存档。GitHub 仓库 https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis 作者为 Jinxin Wu、Shengdi Miao、Yang Liu；Zenodo 概念 DOI 为 https://doi.org/10.5281/zenodo.25665980，v44 包将作为同一概念 DOI 下的新版本上传。主稿 Data/Code Availability、README_v44 与 §5.7 均已写该 concept DOI 与 GitHub 地址。")

h("五、v44 交付与核验摘要")
para("主稿：%d 个非空段落；%d 个表（Table 1 = 11×4；Table 2 = 6×5；缩写表 36×2）；%d 个内嵌主图；Abstract %d 词；%d 条顺序编号参考文献。主稿扫描无 v41/v42/v43 内部版本号、withdrawn、four-stage、During revision、no DOI、previously reported 等修订过程语言；含 Zenodo concept DOI 与 GitHub URL。" % (
    len(ps), len(md.tables), len(md.inline_shapes), abs_words, nref))
para("补充工作簿：%d 个工作表（README 置首 + 45 个数据表）；S1 为 47 行数据（20 行 TCGA + 10 行 GSE44001 单变量 + 10 行 GSE44001 校正 + 7 行 ITGB1 TME 敏感性），TCGA/ITGB1 TME 行均 n = 217；S31 为 10 行（九基因 + ACTR2），miRNA 三列与 ACTR2 多组学列均为 v44 新值；S49 为 30 行 × 10 列；S50 为 22 行数据（2 行队列审计 + 20 行逐基因敏感性）。source_tables 含 %d 个源表文件，code 含 %d 个脚本文件。" % (nsheet, nst, ncode))
para("中文阅读版：131 段、3 表、7 图、28 refs，已同步 v44 全部科学修改（ACTR2 −0.0002、miRNA FDR、217/41 生存、GSE44001 敏感性、S49/S50、P 值下限、Methods 5.4/5.5 公式与 ITGB1 TME 1.488–1.687）。")

h("六、v44 冻结前最终一致性复核")
rows4 = [
["1", "miRNA 是否全部按 pairwise-complete、n≥100、每基因 908 个可检验 miRNA 内 BH 重算？", "是；v44_tcga_10genes_mirna_pairwise_full.csv 每基因 908 行；top 表按最小 P 选择最负相关；S31 九行与正文 ITGB1 2.1×10⁻¹¹、ARPC1B 6.9×10⁻⁷、ACTR2 2.9×10⁻⁴ 一致。"],
["2", "TCGA 生存是否符合 n = 217/41，且保留记录 HR/P 不变？", "是；S50 审计 2 行与 20 行敏感性；S1 20 行 TCGA 模型均为 217/54 或 41/10；最大绝对差异 ≤8.1×10⁻¹⁶。"],
["3", "GSE44001 主模型与敏感性是否同口径？", "是；S1/S37/S49 主模型均 300 例、38 事件；S49 diameter>0 子集 286 例、38 事件；PARD6B 三模型 P 均 <0.001，ARPC1B 仅 stage-only P = 0.047。"],
["4", "legacy 冲突源表是否已删除且构建脚本不再引用？", "是；五个 legacy 表已从 v44 source_tables 删除；S31 的 ACTR2 行改由 v44_tcga_actr2_summary/tme_correlations 与 v44_tcga_10genes_top_negative_mirna 构造；verify_v44.py 断言文件不存在。"],
["5", "匹配对照 P 下限是否在 Results、Methods、Table S16/S40 与 README 四处一致？", "是；均写 2/(50+1)=0.0392（one-sided 1/51=0.0196），五项名义检验均达到该下限，q=0.212。"],
["6", "Methods 5.5 是否给出权重公式与实现细节？", "是；harmonic n_m,d × n_n,d/(n_m,d+n_n,d)、overlap logistic 模型与分层 bootstrap、decile-FE OLS 协变量与 HC3，英文与中文同步。"],
["7", "工作簿 README 与主稿 Supplementary Materials 是否均列 S1–S50，且 sheet 名在 31 字符内？", "是；README 置首 + 45 数据表 = 46 sheets；S49 实际 sheet 名为 S49_GSE44001_Adj_Sensitivity（29 字符），README 与目录一致。"],
["8", "中文阅读版是否残留 v43 或旧数值？", "否；已改“译自 v44 / 与 v44 一致”，并同步 -0.0002、2.1×10⁻¹¹、6.9×10⁻⁷、217/41、S49/S50、P 下限与 1.488–1.687。"],
]
table(["#", "最终核对项", "v44 核验结果"], rows4, [0.65, 7.3, 9.5], font_size=6.95)
para("复核后，英文主稿、中文阅读版、Supplementary_Tables_v44.xlsx、S1/S31/S49/S50、README_v44.md、Fig2 图注与源表在 miRNA FDR、零时间删失、GSE44001 调整敏感性、匹配对照 P 下限与 ACTR2 多组学上完全同口径。最终由 verify_v44.py 做程序化强断言。")

doc.save(OUT)
print("saved", OUT, "paras", len(ps), "tables", len(md.tables), "images", len(md.inline_shapes), "abs", abs_words, "sheets", nsheet, "code", ncode, "st", nst, "ref", nref)

