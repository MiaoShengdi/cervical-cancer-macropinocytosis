# -*- coding: utf-8 -*-
"""Build Review_Report_v38_to_v39.docx (fair-reviewer major revision -> v39)."""
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v39_high_density"
OUT = os.path.join(ROOT, "Review_Report_v38_to_v39.docx")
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
def bullet(t):
    p = doc.add_paragraph(style="List Bullet"); p.paragraph_format.space_after = Pt(2); p.add_run(t)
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

title("公正审稿人六条大修意见与 v38→v39 修稿说明")
para("审稿对象：v38 投稿稿；修稿交付：v39_high_density；日期：2026-12-25；判断口径：不再充当“为拒而拒的学术死敌”，而在期刊接受 negative / reproducibility audit 的前提下，检查 v38 是否达到“大修后可接收”。核对范围：v39 主稿、Fig1–Fig7、Supplementary Figure S1、Table 1–3、补充工作簿 README 与 S1–S28、source_tables、code、README 与 zip。")

h("一、总体结论：v38 的科学立场成立，但按公正审稿标准仍有 6 条必须补证据或改叙事的大修项")
para("v38 已经解决了“内部自相矛盾”型的拒稿问题：独立切片 NNLS 全部使用公开 external reference，spot-level P/q 不再作为推断证据，图内无星号、三角形或 nominal 图例，公开数据边界写得诚实。但从公正审稿人视角，v38 仍有六个实质弱点：第一，三个焦点基因是 post hoc 选择，而完整 110-gene 面板的 CSCC bulk 筛查背景没有给出，读者无法判断这三个基因在 110 个基因里是否具有代表性；第二，自定义 marker-constrained NNLS 的直接表现没有模拟 benchmark，绝对比例的可信度无法评估；第三，四阶段 GSE208654 mapping 依赖两个非公开 in-house 参考，且仍占据主图 Figure 5A,B，与“public reproducibility audit”的核心卖点冲突；第四，空间 matched-control 的 27 项与合并 51 项检验依赖结构由 BH 校正，BH 在任意依赖下只控制 FDR，不能给出 FWER 控制，审稿人会要求 dependence-robust 的 Holm 对照；第五，正文约 1.14 万词，caveat 在 Results、Discussion、Methods 反复出现，稀释了信息密度；第六，上文题目与框架仍像“三个候选基因的阴性故事”，而本文真正可迁移的贡献是“证据审计与分级工作流”，这一定位没有放在标题和全文主线中。")
para("v39 对六条全部给出了可核对的数据与文字，而不是再加限定词：新增 S26 完整 110-gene bulk 筛查、S25 1,000 个模拟 spot 的 NNLS benchmark、S27 逐层公开可复现性映射、S28 BH vs Holm 敏感性；把四阶段 mapping 从主图整体移出为 Supplementary Figure S1，主图 Figure 5 重排为 3 个完全基于公开 external reference 的独立切片面板；压缩重复 caveat；把题目改为 post hoc reproducibility audit and a transferable evidence-grading workflow。完成这些修改后，按公正审稿标准，本文在 Biomolecules 的 negative/reproducibility audit 范围内达到“大修后可接收”；仍存在的是设计边界（单切片、单对 scRNA、post hoc、无湿实验），不再是可被指为内部矛盾的拒稿缺陷。")

h("二、六条大修项逐条审稿与 v39 修稿")
items = [
("1. 110 基因面板背景缺失：三个焦点基因在 110 基因中的位置无法判断（major）",
"v38 只交代三个焦点基因是 post hoc 从 110-gene set 迭代而来，却没有报告全部 110 基因在同一 CSCC bulk 层面的筛查结果。公正审稿人会问三个问题：(i) 110 个基因中有多少在 CSCC 中发生变化？(ii) ITGB1、ARPC1B 与 ACTR2 在这个背景中排第几？(iii) 如果还有别的显著基因，为什么只审这三个？没有这张背景表，post hoc 不能算解释，只能算自白。",
"v39 在 Results 2.1 新增完整 110-gene CSCC bulk meta-analysis 筛查并写入 Abstract、Simple Summary、Table 2 note、Discussion 与 Data Availability；新增 Table S26（Sheet S26_MP110_CSCC_Bulk_Screen，111 行×10 列）。95 个 k ≥ 2 的可评估基因中，6 个 higher（q110 < 0.05；按 q 排序：GSK3B q = 2.64×10⁻⁷、ARPC1B q = 0.00130、PIK3CA q = 0.00480、ITGB1 q = 0.00817、SLC38A7 q = 0.0189、ARPC5 q = 0.0388），3 个 lower（PARD6B q = 1.13×10⁻⁷、CTNNB1 q = 0.0189、DHODH q = 0.0428），86 个不显著，15 个不可评估（k < 2 或缺失）；ACTR2 为 null（q110 = 0.923）。正文明确写只有 ARPC1B（第 2）和 ITGB1（第 4）落在 6 个 higher 基因中，ACTR2 不在其中，另外 4 个 higher 基因（GSK3B、PIK3CA、SLC38A7、ARPC5）与 3 个 lower 基因没有被带入审计。",
"审稿人再问的选择代表性：v39 没有把 6 个 higher 基因全部审计，而是把 110-gene 结果作为“选择空间”报告，诚实地承认 focal candidate 是 post hoc 限制；这不能把 post hoc 变成 prospective，但消除了“隐藏更显著基因”的质疑，并给读者完整的选择背景。"),

("2. 自定义 NNLS 无 benchmark：绝对比例可信度未知（major）",
"v38 的 independent-section NNLS 使用自制 marker-constrained 非负最小二乘与 660 个 filtered markers，并且用 NNLS 绝对比例支撑“epithelial 0.696 vs 0.043”“fibroblast 0.495 vs 0.067”等描述。审稿人没有理由相信这个自定义 solver 能准确恢复 9 个区室的真实比例，尤其 scRNA 参考与 spatial spot 存在平台与测序深度差异。没有 benchmark，NNLS 数值只能算技术输出，不能作为结果呈现。",
"v39 新增独立模拟 benchmark（code/benchmark_nnls_v39.py；Table S25：S25_NNLS_Simulation_Benchmark，10 行×17 列，含 9 个区室结果与 summary）。从公开 external reference 的 pseudobulk 出发（GSE168652 + GSE171894；660 个 filtered markers 可用），生成 1,000 个 synthetic spot：真实权重 Dirichlet(0.35)、按 independent section 的经验 library size 抽样、multinomial counts、log1p(CP10K)、与 tissue 相同的 per-gene scaling 与 scipy NNLS solver（seed 20261225）。各区室 Pearson r 0.626–0.904（mean 0.783），MAE 0.048–0.094（mean 0.070），TVD mean 0.316、median 0.297、95th percentile 0.574。Results 2.5 与 Methods 5.4 明确写：solver 能恢复主要区室但精度中等，不能作 ground-truth resolution；NNLS 绝对比例仅作描述，candidate 结论依赖 matched-control effect sizes，不依赖绝对 deconvolution 数值。",
"审稿人再问的模拟是否太理想：模拟保留了 platform shift 未模拟、marker 与参考同源等限制，因此 v39 只宣称“recover major compartments with moderate accuracy”，不宣称临床级定量；S25 与 S27 把限制写明，结论不建立在绝对比例之上。"),

("3. 四阶段 GSE208654 mapping 依赖非公开参考却占主图（major）",
"v38 已把独立切片换成公开 external reference，但主图 Figure 5A,B 仍是四阶段同队列 mapping，使用 HSIL + 两个 non-public in-house CSCC/ADC 参考，且与 spatial 数据同属 GSE208654。公正审稿人会说：你声称是 public reproducibility audit，却把不可公开、同队列循环的 mapping 放在主图，这是选择性展示；而且四阶段 mapping 的九区室比例与 neighbourhood 结果可能让读者误以为是验证。",
"v39 把 Figure 5 彻底重排为三个完全公开、独立的分析面板：A = independent section 的 normal vs malignant spot-level z-score 箱线图（MPscore、ITGB1、ARPC1B、ACTR2；ITGB1 检测率 23.1% 在图注说明）；B = candidate z-score 与 reference-free marker-module 的 Spearman 相关热图；C = matched-control marker-module dot-range 图。旧四阶段 A/B 图移出主图，改为 figures_supp/Supplementary_Figure_S1.png/.pdf 的两面板 Supp Fig S1（MPscore/ARPC1B z-score 空间图 + 九区室 mean spot fraction 堆叠柱），并在正文 Figure 7 后插入图注；2.5 标题改为 “Four-Stage Spatial Mapping Is Same-Cohort, Contextual and Reported as Supplementary Context”，首段明写“circular by design and partially reproducible … moved to Supplementary Figure S1 as contextual description only, not candidate validation”。同时新增 Table S27（S27_Reproducibility_Map，12 行×6 列）逐层给出 data_inputs、public_reproducibility、role_in_audit、supports_candidate_claim：11 层中 9 层标为 Fully public，1 层（code snapshot）为“derived results reproducible from included source tables, upstream pipelines available from corresponding author”，唯一 Partial 是四阶段 mapping；该层 supports_candidate_claim = No；全部 candidate/pathway 结论均由公开独立切片、benchmark 与公开数据支持。",
"审稿人再问 in-house 对象是否还影响主结论：Table S27 把四阶段 mapping 的角色限定为 contextual；主图 Figure 1–7 与 Table 2 的 candidate verdict 均不依赖该层；Data Availability 明确 in-house 资源只用于 Supp Fig S1，且公开不可再分发原因写明。"),

("4. 27/51 空间 matched-control 检验依赖结构：BH 不足以做 FWER 声明（major）",
"v38 已承认 control genes 被 reuse，BH 不 model dependence，并在 Methods 写“BH and Holm both reported”。但正文与 Table 2 note 主要报 BH q，未把 24、27、51 三个 family 的 Holm 结果以表格列出；公正审稿人会要求看到 dependence-robust 方法（Holm）的完整对照，否则“no comparison survived BH”可能被读成“只是 BH 不够保守”。",
"v39 新增 Table S28（S28_Multiplicity_Sensitivity，4 行×9 列）并在 Results 2.6、Methods 5.8、Table 2 note、README 与 Discussion 中统一引用：four-stage_24（24 tests）min raw P = 0.039216，7 个 raw P < 0.05，min BH q = 0.134454，BH 显著 0，min Holm P = 1.00，Holm 显著 0；independent_section_27（27 tests）min raw P = 0.039216，5 个 raw P < 0.05，min BH q = 0.211766，BH 显著 0，min Holm P = 1.00，Holm 显著 0；combined_51（51 tests）min raw P = 0.039216，12 个 raw P < 0.05，min BH q = 0.166668，BH 显著 0，min Holm P = 1.00，Holm 显著 0。README S10 中旧的 joint q = 0.154 已改为 0.167，与 S28 和正文 0.1667 一致。",
"审稿人再问“为什么 raw P 有 12 个 < 0.05 却都不显著”：v39 在正文只把这些列为 raw permutation 描述，不作为推断；三个 family 的 BH 与 Holm 均无显著，结论与 v38 相同但多重校正口径更稳健、更透明。"),

("5. 篇幅 1.5 万词与 caveat 重复：信息密度偏低（major）",
"v38 正文段落约 11,426 词，大量 caveat 在 Results 每个小节末尾、Discussion、Limitations、Conclusions 与 Methods 反复出现；同一句“single section / no donor-level replication / descriptive not validation”多次出现，稀释了新数据与证据分级主线。公正审稿人会要求把篇幅压到可读范围，并删除仅为防御而重复的句子，而不是删结果。",
"v39 在不删关键数字与限制的前提下压缩正文：add_body 词数由 11,426 降至 9,763（净减 1,663 词，约 14.6%），而同期新增了 110-gene screen、NNLS benchmark、Holm 敏感性、reproducibility map 与 Supp Fig S1 图注等约 400 词新内容，因此旧有重复表述实际压缩约 2,000 词（约 18%）；Abstract 245 词（≤250），Simple Summary 178 词。压缩重点是删除 repetition（同一 caveat 只在首次与 Limitations 保留完整表述）、把图内解释统一移入图注、把与主线无关的细节留给补充表；Results 的所有关键数值、Table 2 的 verdict、Methods 的统计定义一律保留。",
"审稿人再问会不会删掉必要限制：v39 的 Limitations 仍完整列出 110-gene 非系统综述、post hoc、单切片无 donor replication、GSE168652 单对、GSE171894 四肿瘤无正常、GSE44001 38 events、TCGA-ADC 7–11 events、无湿实验；只是把重复出现的同义句合并，没有隐藏任何限制。"),

("6. 定位仍是“三个候选的阴性故事”，可迁移审计框架不突出（major）",
"v38 题目 “Macropinocytosis-related candidates in cervical cancer: a post hoc reproducibility audit” 容易被读成“这三个基因没戏”的单篇 negative study，novelty 与 impact 受限；但 v38 真正有价值的是把 bulk、单细胞、蛋白、空间、benchmark、multiplicity、可复现性映射放在同一个 grading workflow 里。公正审稿人会说：如果只是三个 post hoc 基因的阴性结论，impact 有限；若能把框架讲成可迁移的 evidence-grading audit，则对 macropinocytosis 与宫颈癌社区有方法学贡献。",
"v39 把题目改为 “Macropinocytosis-related candidates in cervical cancer: a post hoc reproducibility audit and a transferable evidence-grading workflow”，关键词增加 “evidence grading”；Introduction 增补五条 explicit rules 与“workflow, benchmark and reproducibility map are intended as a reusable audit template, not as a target-discovery pipeline”；Results 新增 2.7 Evidence Synthesis 与 Table 2 verdict 汇总；Discussion 强化“single-layer studies would retain ITGB1/ARPC1B” 的反事实论证与“audit logic”贡献；新增 Table S27 逐层映射、S25 benchmark、S26 背景筛查、S28 校正敏感性，并在 Data/Code Availability 说明 code snapshot 可复现、上游管线可应要求提供；README 与 review report 同步。",
"审稿人再问“framework 是否只是包装”：v39 的框架不是空话，而是由 4 张新表（S25–S28）与主图 Figure 5 重排支撑的可操作流程：先给完整选择背景（S26），再 benchmark 测量工具（S25），再逐层标可复现性与是否支持候选（S27），再用 Holm 检验最依赖结构的推断（S28）；所有候选 verdict 均按同一规则输出。"),
]
for head, attack, fix, follow in items:
    h(head)
    para(attack, "审稿攻击：")
    para(fix, "v39 修稿：")
    para(follow, "审稿人再问的口径：")

h("三、v39 自查中发现并修正的一个逻辑错误（说明审稿没有只走形式）")
para("在写 README 与主文时，初稿曾把“三个焦点候选”说成“九个 screen-positive 基因（6 higher + 3 lower）的 post hoc subset”。逐基因核对 Table S26 后发现该说法不成立：ACTR2 是 null（q110 = 0.923），不在 9 个 q < 0.05 基因中；三个焦点候选只有 ARPC1B（higher 第 2）与 ITGB1（higher 第 4）属于 9 个 screen-positive 基因，另外 4 个 higher 基因与 3 个 lower 基因未被审计。v39 已把 Abstract、Results 2.1、Discussion、README 与 Version 全部改写为“focal candidates selected post hoc from the full 110-gene panel; only two of three (ARPC1B and ITGB1) are among the nine screen-positive genes; ACTR2 was null”，并由 verify_v39.py 断言 “subset of nine” 字样不存在。这个例子说明 v39 的 110-gene 筛查不是装饰，而是实际纠正了叙事中的伪精确。")

h("四、关于“还说是无法修掉的拒稿点”与代码 DOI")
para("v38 之后剩下的所谓“无法修掉”点，实际分两类，v39 分别处理。第一类是可修的：110-gene 背景、NNLS benchmark、四阶段 mapping 降级与 reproducibility map、BH vs Holm 敏感性、篇幅、定位，均已在本版实修。第二类是超出本环境或研究设计边界的：单切片无 donor-level replication、scRNA 单对/四肿瘤、post hoc 选择、无湿实验、无法在本环境真实铸造外部 repository DOI。对第二类，v39 不再用“无法修掉”作为结论，而是把它们变成显式的 evidence grade 与 boundary：Table 2 逐项 verdict 为“未达 validated target”；Table S27 逐层写明 partial 还是 full public；README 与 Data/Code Availability 写明 code snapshot 可复现、上游管线 available on reasonable request、无未验证 URL；另生成 CODE_MANIFEST_v39.csv 记录 code/ 与 source_tables/ 文件大小与 SHA256，使审稿人可核对包内快照完整性。若期刊强制要求代码 DOI，需要作者用机构账号在 Zenodo 等平台铸造；本环境不能伪造 DOI，因此如实说明“snapshot as version of record”，不编造链接。")
para("需要坦白：v39 没有把正文压到审稿人建议的 20–30% 净降幅，而是净降 14.6%（旧重复表述实际约 18%）；因为同时新增了 S25–S28 内容，继续硬压会伤及 Methods 定义或 Results 关键数值。我们认为当前 9,763 词在 MDPI Biomolecules 的 Original Research 范围可接受，且信息密度明显高于 v38；如果编辑坚持进一步压缩，优先删 Discussion 5.4 的举例性文献而非结果段。")

h("五、v38→v39 关闭清单")
table(["编号", "公正审稿人的大修项", "v39 修法", "状态"], [
 ["1", "110-gene 背景缺失，focal 基因代表性无法判断", "新增 Table S26（111×10）与 Results 2.1；6 higher / 3 lower / 86 NS / 15 not evaluable；只有 ARPC1B、ITGB1 属 nine screen-positive，ACTR2 null", "已关闭"],
 ["2", "自定义 NNLS 无 benchmark", "新增 Table S25 与 benchmark_nnls_v39.py：1,000 spots，9 compartments，Pearson r 0.63–0.90，mean MAE 0.070，mean TVD 0.316；仅作描述性使用", "已关闭"],
 ["3", "四阶段同队列、非公开 in-house mapping 占主图", "Figure 5 重排为 A/B/C 公开独立切片面板；四阶段移为 Supplementary Figure S1；新增 Table S27（11 layers）可复现性映射，不再支撑候选结论", "已关闭"],
 ["4", "27/51 检验 BH 对依赖结构不足", "新增 Table S28：24/27/51 三个 family 的 BH 与 Holm 对照，BH 与 Holm 均 0 显著；正文/表注/README 统一最小 q = 0.167", "已关闭"],
 ["5", "篇幅与 caveat 重复", "正文净减 1,663 词（−14.6%）；计入新增约 400 词，旧重复表述实际约 −2,000 词；保留全部关键数字与 Limitations", "已修（净降幅未达 20–30%，如实说明）"],
 ["6", "定位未突出可迁移 evidence-grading workflow", "题目/关键词/Introduction 五规则/2.7 Evidence Synthesis/Table 2 verdict/S27 逐层映射/代码 manifest 同步，主线改为 audit + transferable workflow", "已关闭"],
 ["自查", "初稿误写“三焦点基因为九 screen-positive 子集”", "逐基因核对 S26 后修正：只有 ARPC1B、ITGB1 属 nine screen-positive；ACTR2 为 null；Abstract、2.1、Discussion、README 全改并断言", "已修正"],
], [1.0, 4.5, 9.0, 1.5])

h("六、验证摘要（以 verify_v39.py 输出为准）")
para("主稿：166 个段落（158 个非空）、3 个表、8 个内嵌图（Fig1–Fig7 + Supplementary Figure S1）；Abstract 245 词、Simple Summary 178 词、49 条顺序编号参考文献；Table 1 = 11×4，Table 2 = 10×4，Table 3 = 41×2；无 v38/v37 残留字样、无 Figure 5A,B / Figure 5D,E / Figure 5E 旧引用、无 “subset of nine” 误写。")
para("图件：7 张主图 PNG + 7 张 PDF，Fig5 为新 A/B/C 三面板（MD5 6a007c4f7e8ffc50ebf540a4f5e0b6a0），Fig1–Fig4、Fig6、Fig7 与 v38 字节相同；Supplementary Figure S1 PNG/PDF 已生成并嵌入主稿图注顺序；docx 内 8 张图 MD5 与 figures_main / figures_supp 文件逐一相同。")
para("补充材料：29 个 sheet（README + S1–S28）；S25 = 10×17、S26 = 111×10、S27 = 12×6、S28 = 4×9；README 已新增 Table S25–S28 行、把 Supplementary Figures 行改为 Supp Fig S1、更新 Analysis code/Notes/Version，S10 的 joint q 改为 0.167 与 S28 一致。")
para("代码与源表：code/ 含 v39 主稿/图/补充表/审稿报告/核验脚本、benchmark 脚本、110-gene 筛查与敏感性脚本、公开 external-reference 重算脚本与上游脚本；CODE_MANIFEST_v39.csv 记录 SHA256；source_tables 含 32 个 CSV；zip 完整性通过。")

doc.save(OUT)
print("saved", OUT)
