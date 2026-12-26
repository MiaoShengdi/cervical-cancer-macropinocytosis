# v41 高密度严格投稿包（证据分级审计 + 九基因扩展）

**版本：** v41（2026-12-25）  
**目标期刊：** *Biomolecules*（MDPI），Original Research / evidence-graded negative audit  
**上游版本：** `v40_high_density`（未修改，全部 v40 文件保留）  
**主稿：** `Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx`  
**补充工作簿：** `Supplementary_Tables_v41.xlsx`  
**审稿修稿报告：** `Review_Report_v40_to_v41.docx`  
**代码清单：** `CODE_MANIFEST_v41.csv`  
**打包：** `v41_high_density_package.zip`

## 1. 定位

v41 是按 17 页 `Manuscript_Revision_Guide_v40_to_v41.pdf`（Major revision and re-review）完成的 Option A 修稿。文章不再是“三个 focal 基因的阴性描述”，而是对 110-gene CSCC screen 全部 **九个 screen-positive 基因**（GSK3B、ARPC1B、PIK3CA、ITGB1、SLC38A7、ARPC5 上调；PARD6B、CTNNB1、DHODH 下调；ACTR2 保留为异质阴性例）做公开数据证据分级审计。没有新湿实验，没有新招募样本，不声称 validated target。

## 2. v40 → v41 核心科学修订

1. **框架**：题目改为 *An evidence-grading audit of macropinocytosis-related candidates in cervical cancer*；Table 2 增加 “Testable with available data?” 列，区分 tested and failed 与 not testable；criterion (iv) 功能可操作性明确写为无公开数据可测。
2. **撤下伦理未覆盖层**：早前四阶段空间映射依赖两个非公开 in-house 单细胞参考，原伦理声明不覆盖二次使用。v41 删除该层全部主稿内容、Supplementary Figure S1、补充表 S8/S10/S14/S24/S27，并删除 S28 的四阶段行与 S30 的 GSE208654 行。没有任何 v41 结论依赖该层。
3. **权重方案透明**：Abstract、Table 2 与 §2.5 对 focal 三基因与 MPscore 全部给出四方案范围：ITGB1 −0.240 to −0.185、ARPC1B −0.468 to −0.073、ACTR2 −0.285 to −0.000、MPscore +0.072 to +0.560。
4. **Positivity / 共同支撑**：全切片 MPscore 估计违反 positivity；主上皮调整估计改为 epithelial deciles 2–8 的 harmonic +0.1765（95% CI 0.0966–0.2558），并同时报告全十层未加权均值 −0.0059；删除“model-dependent”式模糊表述，Fig6 重绘。
5. **平台敏感性**：改为 replacement（不是加法）：ARPC1B 0.824（P=0.0013，I²=81.1%）、ITGB1 0.283（P=0.118，I²=62.3%）、ACTR2 −0.231（P=0.027，I²=0%）；注明 GSE39001 GPL201 29/12 换 GPL6244 18/5；ITGB1 因 GPL201 无 probe 才作为合法 addition；LOO 修正为 2.1×10⁻¹⁵ to 0.040。
6. **九基因扩展**：新增 TCGA-CESC 303 primary 的 CNV、启动子甲基化（163 probes）、miRNA、TME、四区 block R²、TCGA-CSCC/ADC OS；GSE44001 DFS（univariable + diameter/stage adjusted）；独立切片九基因深度加权/全切片 WLS；250 primary SCC marker correlations。单细胞与蛋白层未重抽，明确标注 not assessed。
7. **ACTR2 重述**：不再称 null，改为 irreconcilably heterogeneous（I²=90.1%）；补分队列 GSE39001 GPL201 +1.137 (adj.P=0.0018)、GSE9750 −0.403、GSE7803 −0.201。
8. **27 项 matched-control**：全部列出；5 项 raw two-sided P=0.039216（ARPC1B–Mac +0.047、ARPC1B–T +0.0049、ACTR2–T +0.0045、ITGB1–CAF marker-module −0.0099、ARPC1B–Mac marker-module +0.1265），BH q27 全部 0.211766，Holm 最小 P=1.000。
9. **ITGB1 niche 口径统一**：改为相对 matched controls 的 fibroblast/CAF-enriched（raw P=0.039；BH q=0.21 不显著；绝对差小或负），删除零参考“no positive fibroblast niche”判决。
10. **TCGA 对账**：303 primary = 250 SCC + 47 ADC + 6 other；随访 270 = 227 CSCC + 43 ADC，33 无随访；旧 n=259 SCC 是 sample12 笛卡尔积重复 aliquot，已改回 n=250 并重算。
11. **全基因特异性**：55,099 genes 全导出；MPscore unweighted +0.560 为 98.87th percentile（z=3.53），表达匹配 random 96-gene z=7.72（P=0.001996）；新增 SpotType 深度表（ malignant nCount 17,982 vs normal 7,581；nFeature 4,241 vs 2,903）；Fig5 重绘为四面板。
12. **引用与格式**：补 GSE208654 (Guo 2023)、GSE168652 (Li 2021)、GSE171894 (Lin 2024)、GSE44001 (Lee 2013) 原始文献；删 Rao2021/Ståhl2016 错引；Abstract 180 词；删 Simple Summary、Received 占位与独立 Generative AI 节；GenAI 声明保留在 Methods 5.7 与 Acknowledgments。

## 3. 交付文件

| 文件 | 说明 |
|---|---|
| `Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx` | 主稿：7 个主图（Fig1–Fig7），Table 1–2，28 条参考文献，Abstract 180 词 |
| `Supplementary_Tables_v41.xlsx` | 37 个工作表：README + 保留的旧表 + 新增 S31–S41；S8/S10/S14/S24/S27 已撤下 |
| `Review_Report_v40_to_v41.docx` | 按指南 §1–§4 逐条对照（P1 1.1–1.7、P2 2.1–2.11、P3 3.1–3.7）与关键数字核对 |
| `README_v41.md` | 本文件 |
| `CODE_MANIFEST_v41.csv` | `code/`、`source_tables/`、`figures_main/`、`figures_supp/` 与根交付物的字节数+SHA256 |
| `requirements_freeze.txt` | Python 3.8 环境 `pip freeze` |
| `sessionInfo.txt` | R 4.4.2 + survival 3.8-6 `sessionInfo()` |
| `v41_high_density_package.zip` | 完整快照：上述全部 + 图件 PNG/PDF + 源表 + 代码 |
| `figures_main/` | Fig1–Fig7 的 PNG + PDF（300 dpi） |
| `figures_supp/` | `Supplementary_Figure_S2_nine_gene_audit.png/pdf` |
| `source_tables/` | 62 个 CSV/CSV.GZ/TXT 源表（含 `v41_` 新表与保留的 `ind_*` 表） |
| `code/` | 53 个文件：v41 新分析/绘图/构建/核验/打包脚本 + 保留的 v39/v40 脚本 |

### 补充工作簿索引

| 表 | 内容 |
|---|---|
| README | 版本、撤下说明、全部工作表说明 |
| S1_Survival | v40 生存稳健性（focal；保留） |
| S2_Weighting_Scheme_Ranges | v41 新：四权重方案全范围 |
| S3_MP110_Genes / S4_MPscore_LOO / S5_MPscore_Genes | 110 基因集、LOO、99 基因（保留） |
| S6_Restricted_Epithelial | v41 新：全切片 vs restricted deciles 2–8、positivity、focal restricted 估计 |
| S7_Platform_Sensitivity | v41 新：平台替换 + LOO 重算 |
| S9_Spatial_Enrichment、S11_Author_State_Summary、S12_Author_State_Tests、S13_CAF_Correlations、S15、S17–S23、S25、S26、S29 | 保留的公开数据描述/审计表；S25 NNLS benchmark；S26 110-gene screen；S29 模块/方向分数 |
| S16_MatchedControl_27Tests | v41 新：全部 27 项（15 NNLS + 12 marker-module）+ raw P + BH q |
| S28_Multiplicity_Sensitivity | v41 新：仅独立切片 27-test 家族的 BH/Holm（四阶段行已删） |
| S30_Analysis_Set_Accounting | v41 新：10 行独立切片计数；GSE208654 四阶段行已删 |
| S31_NineGene_Audit | v41 新：九基因宽表（bulk、TCGA multi-omics/OS、GSE44001 DFS、空间、verdict） |
| S32_NineGene_Spatial | v41 新：九基因 + ACTR2 独立切片空间估计 |
| S33_Transcriptome_AllGenes | v41 新：55,099 基因完整导出 |
| S34_MPscore_Distribution_Stats | v41 新：MPscore 百分位与随机集特异性 |
| S35_SpotType_Depth_Summary | v41 新：SpotType 的 nCount/nFeature |
| S36_Restricted_Deciles | v41 新：上皮 decile 0–9 计数、层内差、harmonic 权重 |
| S37_GSE44001_NineGene_DFS | v41 新：九基因 + ACTR2 的 GSE44001 DFS |
| S38_Methylation_Probes | v41 新：九基因 163 个 HM450 promoter probes |
| S39_TCGA_SCC_Markers_n250 | v41 新：修正后 n=250 SCC marker 相关 |
| S40_MatchedControl_5Nominal | v41 新：27 项中 5 项 raw P<0.05 单列 |
| S41_Platform_Cohorts | v41 新：分队列平台敏感性值 |

## 4. 图件 MD5（PNG）

| 图 | 文件 | MD5 |
|---|---|---|
| Fig1 | `figures_main/Fig1_study_design_bulk.png` | `f33ff963c617d916af48a6a9c5d24fa6` |
| Fig2 | `figures_main/Fig2_TCGA_multiomics_survival.png` | `15ece7c9f179dc7fa130ed54b85e918c` |
| Fig3 | `figures_main/Fig3_public_single_cell.png` | `db4e8072c7d6daf27e7fb67a4cf8eb19` |
| Fig4 | `figures_main/Fig4_protein_external_validation.png` | `43ccc7ebaf3494722ad841fc96fd517c` |
| Fig5 | `figures_main/Fig5_spatial_transcriptomics.png` | `1f20d3be45f99f1f1d058038821c84d1` |
| Fig6 | `figures_main/Fig6_epithelial_sensitivity.png` | `0499da23499365faebda3c1e25373c5c` |
| Fig7 | `figures_main/Fig7_independent_spatial_validation.png` | `dd26a9f0caba55f5435764f457585c06` |
| Suppl Fig S2 | `figures_supp/Supplementary_Figure_S2_nine_gene_audit.png` | `dcb3382494901e3299bdff6d94295871` |

Fig1、Fig2、Fig5、Fig6 为 v41 重绘；Fig3、Fig4、Fig7 为 v40 保留图（Fig7 图注已按 v41 matched-control 口径同步）。Fig2 为九基因五面板图：A 多组学相关热图、B 四区组 R²、C focal 三基因通路相关（扩展六基因未重抽）、D TCGA-CSCC/ADC 单变量 OS 森林图、E 250 例原发 SCC marker 相关热图；Fig1B ACTR2 扩展集标 k = 2，与图注/正文一致。

## 5. 核验摘要

- 主稿：135 段落（非空见 verify 输出）、3 个表（Table 1、Table 2、Abbreviations）、7 个内嵌主图；Abstract 180 词；28 条顺序编号参考文献；不含 Simple Summary、Received 占位、独立 GenAI 节、旧四阶段内容、Supplement Figure S1 引用与旧“no positive fibroblast niche”判决。
- 图：Fig1–Fig7 PNG/PDF 齐全；docx 内嵌的 7 张主图与 `figures_main/` PNG 字节级一致；Suppl Fig S2 PNG/PDF 存在，旧 Suppl Fig S1 已删除。
- 工作簿：37 sheets；S8/S10/S14/S24/S27 不存在；S16 27 行（5 行 raw P<0.05）；S28 仅 27-test 一行；S30 10 行且无 GSE208654 四阶段行；S31 9 基因；S32 9 基因+ACTR2；S33 55,099 行；S36 10 行；S40 5 行。
- 代码：全部 `.py` 可编译；`verify_v41.py` 以 `RESULT: ALL PASS` 结束。
- ZIP：完整性通过，含主稿、补充工作簿、报告、README、manifest、版本文件、图件、源表与代码。

## 6. 代码 / DOI 状态（唯一行政动作）

- v41 没有编造仓库 URL 或 DOI。主稿 Code Availability 写明：完整代码、源表、`CODE_MANIFEST_v41.csv`、`requirements_freeze.txt`、`sessionInfo.txt` 均随投稿包提供；Zenodo DOI 将在公开仓库建立后补入。
- 需作者用本人 GitHub/Zenodo 账号执行：上传 `code/`、`source_tables/` 与 `v41_high_density_package.zip`（或整包）到 GitHub 仓库；在 Zenodo 连仓库发 release 得 DOI；把 DOI 填入 Code Availability 与 Data Availability 的预留句。此步骤不改变任何数字与结论。

## 7. 重建顺序

1. `python code/compute_v41_key_fixes.py` 等 v41 分析脚本（如从原始数据重算；结果已在 `source_tables/`）
2. `python code/build_fig12_v41.py`（仅 Fig1）与 `python code/build_fig2_v41.py`（九基因 Fig2）
3. `python code/build_fig5_v41.py`（Fig5）
4. `python code/build_fig6_epithelial_sensitivity.py`（Fig6）
5. `python code/build_suppfig_s2_v41.py`（Suppl Fig S2）
6. `python code/build_manuscript_v41.py`（主稿，执行 `v41_content.py`）
7. `python code/build_v41_supp.py`（补充工作簿）
8. `python code/build_review_report_v41.py`（审稿修稿报告）
9. `python code/build_chinese_v41.py`（中文阅读版，执行 `cn_part1/2/3.py`）
10. `python code/package_v41.py`（CODE_MANIFEST 与 zip）
11. `python code/verify_v41.py`（应输出 `RESULT: ALL PASS`）

## 8. 明确保留的边界（已在正文逐处写明）

- 110 基因集为人工整理模块面板，不是 PRISMA 系统综述；候选筛选为 post hoc，P/q 未校正项目迭代历史。
- 独立空间分析仍为单张 CSCC Stereo-seq 切片，无 donor-level replication；GSE168652 为一对 donor，GSE171894 为四个无正常对照肿瘤；TCGA-ADC 仅 10 个 OS events；GSE44001 38 个 DFS events。
- 单细胞与蛋白层只覆盖 focal 三基因；六个 extension 基因未重抽，已在 Table 2、Table S31 与正文标注 not assessed。
- 99-gene MPscore 是未加权平均，混合 promotes/inhibits/context-dependent；全切片估计因 positivity violation 不作上皮独立效应；模块与 sign-oriented 结果只作描述。
- 自定义 NNLS 的 simulation 使用同一公开 reference，属于 circular，只作描述性上限，不作 ground truth。
- 没有湿实验；criterion (iv) 对全部九基因 not testable；不提出 validated target。