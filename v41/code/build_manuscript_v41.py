# -*- coding: utf-8 -*-
# Build the submission manuscript in the Biomolecules (MDPI) template.
import os, re, sys
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.style import WD_STYLE_TYPE

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
TEMPLATE = os.path.join(BASE, r'08_manuscript\scripts\template_converted.docx')
OUT = os.path.join(BASE, r'08_manuscript\v41_high_density\Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx')
FIG = os.path.join(BASE, r'08_manuscript\v41_high_density\figures_main')
SUPPFIG = os.path.join(BASE, r'08_manuscript\v41_high_density\figures_supp')
FIG2 = os.path.join(BASE, r'optimization_v2\06_integration_v2\figures')
FIG4 = os.path.join(BASE, r'optimization_v4\06_integration\figures')
FIG6 = os.path.join(BASE, r'optimization_v6_tad_loop\06_integration\figures')
FIG9 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v9')
FIG10 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v11')

FIG12 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v12')
FIG13 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v13')
FIG14 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v14')
FIG15 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v15')
FIG16 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v16')
FIG17 = os.path.join(BASE, r'optimization_v8_public_validation\results\figures_v17')
doc = Document(TEMPLATE)

# Keep the template's sectPr (page size, margins, line numbering, header/footer).
body = doc.element.body
for child in list(body):
    if child.tag != qn('w:sectPr'):
        body.remove(child)

# Force fields (header page numbers, etc.) to refresh when opened in Word.
settings = doc.settings.element
if settings.find(qn('w:updateFields')) is None:
    uf = OxmlElement('w:updateFields')
    uf.set(qn('w:val'), 'true')
    settings.append(uf)

# Map style names used by the Biomolecules template.
STYLE_NAMES = {
    'article': 'MDPI_1.1_article_type',
    'title': 'MDPI_1.2_title',
    'authors': 'MDPI_1.3_authornames',
    'history': 'MDPI_1.4_history',
    'editor': 'MDPI_1.5_academic_editor',
    'affil': 'MDPI_1.6_affiliation',
    'abstract': 'MDPI_1.7_abstract',
    'keywords': 'MDPI_1.8_keywords',
    'h1': 'MDPI_2.1_heading1',
    'h2': 'MDPI_2.2_heading2',
    'h3': 'MDPI_2.3_heading3',
    'text': 'MDPI_3.1_text',
    'text_noindent': 'MDPI_3.2_text_no_indent',
    'table_caption': 'MDPI_4.1_table_caption',
    'table_body': 'MDPI_4.2_table_body',
    'table_footer': 'MDPI_4.3_table_footer',
    'fig_caption': 'MDPI_5.1_figure_caption',
    'figure': 'MDPI_5.2_figure',
    'backmatter': 'MDPI_6.2_back_matter',
    'references': 'MDPI_8.1_references',
    'copyright': 'MDPI_7.2_copyright',
}
STYLES = {}
for k, name in STYLE_NAMES.items():
    try:
        STYLES[k] = doc.styles[name]
    except KeyError:
        # Fallback to built-in styles if a template style name differs slightly.
        fallback = {'h1': 'Heading 1', 'h2': 'Heading 2', 'h3': 'Heading 3'}.get(k, 'Normal')
        STYLES[k] = doc.styles[fallback]

# Citation registry: numbers are assigned by first appearance.
REFS = {
    'bray2024': 'Bray, F.; Laversanne, M.; Sung, H.; et al. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. CA Cancer J. Clin. 2024, 74, 229–263. https://doi.org/10.3322/caac.21834.',
    'tcga2017': 'Cancer Genome Atlas Research Network. Integrated genomic and molecular characterization of cervical cancer. Nature 2017, 543, 378–384. https://doi.org/10.1038/nature21386.',
    'commisso2013': 'Commisso, C.; Davidson, S.M.; Soydaner-Azeloglu, R.G.; et al. Macropinocytosis of protein is an amino acid supply route in Ras-transformed cells. Nature 2013, 497, 633–637. https://doi.org/10.1038/nature12138.',
    'kay2021': 'Kay, R.R. Macropinocytosis: Biology and mechanisms. Cells Dev. 2021, 168, 203713. https://doi.org/10.1016/j.cdev.2021.203713.',
    'ritchie2015': 'Ritchie, M.E.; Phipson, B.; Wu, D.; et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015, 43, e47. https://doi.org/10.1093/nar/gkv007.',
    'johnson2007': 'Johnson, W.E.; Li, C.; Rabinovic, A. Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics 2007, 8, 118–127. https://doi.org/10.1093/biostatistics/kxj037.',
    'osorio2022': 'Osorio, D.; Zhong, Y.; Li, G.; et al. scTenifoldKnk: An efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns 2022, 3, 100434. https://doi.org/10.1016/j.patter.2022.100434.',
    'garcia2019': 'Garcia-Alonso, L.; Holland, C.H.; Ibrahim, M.M.; et al. Benchmark and integration of resources for the estimation of human transcription factor activities. Genome Res. 2019, 29, 1363–1375. https://doi.org/10.1101/gr.240663.118.',
    'jin2021': 'Jin, S.; Guerrero-Juarez, C.F.; Zhang, L.; et al. Inference and analysis of cell-cell communication using CellChat. Nat. Commun. 2021, 12, 1088. https://doi.org/10.1038/s41467-021-21246-9.',
    'browaeys2020': 'Browaeys, R.; Saelens, W.; Saeys, Y. NicheNet: Modeling intercellular communication by linking ligands to target genes. Nat. Methods 2020, 17, 159–162. https://doi.org/10.1038/s41592-019-0667-5.',
    'hanzelmann2013': 'Hänzelmann, S.; Castelo, R.; Guinney, J. GSVA: Gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics 2013, 14, 7. https://doi.org/10.1186/1471-2105-14-7.',
    'firth1993': 'Firth, D. Bias reduction of maximum likelihood estimates. Biometrika 1993, 80, 27–38. https://doi.org/10.1093/biomet/80.1.27.',
    'trott2010': 'Trott, O.; Olson, A.J. AutoDock Vina: Improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J. Comput. Chem. 2010, 31, 455–461. https://doi.org/10.1002/jcc.21334.',
    'eastman2017': 'Eastman, P.; Swails, J.; Chodera, J.D.; et al. OpenMM 7: Rapid development of high performance algorithms for molecular dynamics. PLoS Comput. Biol. 2017, 13, e1005659. https://doi.org/10.1371/journal.pcbi.1005659.',
    'uhlen2015': 'Uhlén, M.; Fagerberg, L.; Hallström, B.M.; et al. Proteomics. Tissue-based map of the human proteome. Science 2015, 347, 1260419. https://doi.org/10.1126/science.1260419.',
    'stahl2016': 'Ståhl, P.L.; Salmén, F.; Vickovic, S.; et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. Science 2016, 353, 78–82. https://doi.org/10.1126/science.aaf2403.',
    'denboon2015': 'den Boon, J.A.; Pyeon, D.; Wang, S.S.; et al. Molecular transitions from papillomavirus infection to cervical precancer and cancer: Role of stromal estrogen receptor signaling. Proc. Natl. Acad. Sci. USA 2015, 112, E3255–E3264. https://doi.org/10.1073/pnas.1509322112.',
    'tsherniak2017': 'Tsherniak, A.; Vazquez, F.; Montgomery, P.G.; et al. Defining a cancer dependency map. Cell 2017, 170, 564–576.e16. https://doi.org/10.1016/j.cell.2017.06.010.',
    'lin2018': 'Lin, D.; Hong, P.; Zhang, S.; et al. Digestion-ligation-only Hi-C is an efficient and cost-effective method for chromosome conformation capture. Nat. Genet. 2018, 50, 754–763. https://doi.org/10.1038/s41588-018-0111-2.',
    'hong2020': 'Hong, P.; Jiang, H.; Xu, W.; et al. The DLO Hi-C tool for digestion-ligation-only Hi-C chromosome conformation capture data analysis. Genes 2020, 11, 289. https://doi.org/10.3390/genes11030289.',
    'drugreflector2025': 'Cellarity Inc. DrugReflector Source Code. 2025. Available online: https://doi.org/10.5281/zenodo.16921928 (accessed on 24 December 2026).',
    'hpa_itgb1': 'Human Protein Atlas. ITGB1 Protein Expression in Cervical Cancer. Available online: https://www.proteinatlas.org/ENSG00000150093-ITGB1/cancer/cervical+cancer (accessed on 24 December 2026).',
    'hpa_arpc1b': 'Human Protein Atlas. ARPC1B Protein Expression in Cervical Cancer. Available online: https://www.proteinatlas.org/ENSG00000130429-ARPC1B/cancer/cervical+cancer (accessed on 24 December 2026).',
    'hpa_actr2': 'Human Protein Atlas. ACTR2 Protein Expression in Cervical Cancer. Available online: https://www.proteinatlas.org/ENSG00000138071-ACTR2/cancer/cervical+cancer (accessed on 24 December 2026).',
    'geo_gse208654': 'NCBI Gene Expression Omnibus. GSE208654. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208654 (accessed on 24 December 2026).',
    'geo_gse168652': 'NCBI Gene Expression Omnibus. GSE168652. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168652 (accessed on 24 December 2026).',
    'geo_gse171894': 'NCBI Gene Expression Omnibus. GSE171894. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171894 (accessed on 24 December 2026).',
    'geo_gse44001': 'NCBI Gene Expression Omnibus. GSE44001. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44001 (accessed on 24 December 2026).',
    'finegray1999': 'Fine, J.P.; Gray, R.J. A proportional hazards model for the subdistribution of a competing risk. J. Am. Stat. Assoc. 1999, 94, 496–509. https://doi.org/10.1080/01621459.1999.10474144.',
    'liana2022': 'Dimitrov, D.; Türei, D.; Garrido-Rodriguez, M.; et al. Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nat. Commun. 2022, 13, 3224. https://doi.org/10.1038/s41467-022-30755-0.',
    'fan2023': 'Fan, J.; Lu, F.; Qin, T.; et al. Multiomic analysis of cervical squamous cell carcinoma identifies cellular ecosystems with biological and clinical relevance. Nat. Genet. 2023, 55, 2175–2188. https://doi.org/10.1038/s41588-023-01570-0.',
    'scidb2023': 'Fan, J.; Lu, F.; Qin, T.; et al. Multiomic analysis of cervical squamous cell carcinoma identifies cellular ecosystems with biological and clinical relevance [Data set]. Science Data Bank 2023. https://doi.org/10.57760/sciencedb.11624.',
    'arbyn2020': 'Arbyn, M.; Weiderpass, E.; Bruni, L.; et al. Estimates of incidence and mortality of cervical cancer in 2018: a worldwide analysis. Lancet Glob. Health 2020, 8, e191–e203. https://doi.org/10.1016/S2214-109X(19)30482-6.',
    'cohen2019': 'Cohen, P.A.; Jhingran, A.; Oaknin, A.; Denny, L. Cervical cancer. Lancet 2019, 393, 169–182. https://doi.org/10.1016/S0140-6736(18)32470-X.',
    'small2017': 'Small, W.; Bacon, M.A.; Bajaj, A.; et al. Cervical cancer: A global health crisis. Cancer 2017, 123, 2404–2412. https://doi.org/10.1002/cncr.30667.',
    'schiffman2016': 'Schiffman, M.; Doorbar, J.; Wentzensen, N.; et al. Carcinogenic human papillomavirus infection. Nat. Rev. Dis. Primers 2016, 2, 16086. https://doi.org/10.1038/nrdp.2016.86.',
    'swanson2008': 'Swanson, J.A. Shaping cups into phagosomes and macropinosomes. Nat. Rev. Mol. Cell Biol. 2008, 9, 639–649. https://doi.org/10.1038/nrm2447.',
    'kerr2009': 'Kerr, M.C.; Teasdale, R.D. Defining macropinocytosis. Traffic 2009, 10, 364–371. https://doi.org/10.1111/j.1600-0854.2009.00878.x.',
    'lim2011': 'Lim, J.P.; Gleeson, P.A. Macropinocytosis: an endocytic pathway for internalising large gulps. Immunol. Cell Biol. 2011, 89, 836–843. https://doi.org/10.1038/icb.2011.20.',
    'recouvreux2017': 'Recouvreux, M.V.; Commisso, C. Macropinocytosis: A Metabolic Adaptation to Nutrient Stress in Cancer. Front. Endocrinol. 2017, 8, 261. https://doi.org/10.3389/fendo.2017.00261.',
    'wu2024': 'Wu, Y.; Hu, X.; Wei, Z.; Lin, Q. Cellular Regulation of Macropinocytosis. Int. J. Mol. Sci. 2024, 25, 6963. https://doi.org/10.3390/ijms25136963.',
    'canton2018': 'Canton, J. Macropinocytosis: New Insights Into Its Underappreciated Role in Innate Immune Cell Surveillance. Front. Immunol. 2018, 9, 2286. https://doi.org/10.3389/fimmu.2018.02286.',
    'quail2013': 'Quail, D.F.; Joyce, J.A. Microenvironmental regulation of tumor progression and metastasis. Nat. Med. 2013, 19, 1423–1437. https://doi.org/10.1038/nm.3394.',
    'binnewies2018': 'Binnewies, M.; Roberts, E.W.; Kersten, K.; et al. Understanding the tumor immune microenvironment (TIME) for effective therapy. Nat. Med. 2018, 24, 541–550. https://doi.org/10.1038/s41591-018-0014-x.',
    'sahai2020': 'Sahai, E.; Astsaturov, I.; Cukierman, E.; et al. A framework for advancing our understanding of cancer-associated fibroblasts. Nat. Rev. Cancer 2020, 20, 174–186. https://doi.org/10.1038/s41568-019-0238-1.',
    'mantovani2017': 'Mantovani, A.; Marchesi, F.; Malesci, A.; Laghi, L.; Allavena, P. Tumour-associated macrophages as treatment targets in oncology. Nat. Rev. Clin. Oncol. 2017, 14, 399–416. https://doi.org/10.1038/nrclinonc.2016.217.',
    'wang2019': 'Wang, Q.; Steger, A.; Mahner, S.; Jeschke, U.; Heidegger, H. The Formation and Therapeutic Update of Tumor-Associated Macrophages in Cervical Cancer. Int. J. Mol. Sci. 2019, 20, 3310. https://doi.org/10.3390/ijms20133310.',
    'choi2024': 'Choi, Y.; Lee, D.; Kim, N.Y.; Seo, I.; Park, N.J.-Y.; Chong, G.O. Role of Tumor-Associated Macrophages in Cervical Cancer: Integrating Classical Perspectives with Recent Technological Advances. Life 2024, 14, 443. https://doi.org/10.3390/life14040443.',
    'desgrosellier2010': 'Desgrosellier, J.S.; Cheresh, D.A. Integrins in cancer: biological implications and therapeutic opportunities. Nat. Rev. Cancer 2010, 10, 9–22. https://doi.org/10.1038/nrc2748.',
    'seguin2015': 'Seguin, L.; Desgrosellier, J.S.; Weis, S.M.; Cheresh, D.A. Integrins and cancer: regulators of cancer stemness, metastasis, and drug resistance. Trends Cell Biol. 2015, 25, 234–240. https://doi.org/10.1016/j.tcb.2014.12.006.',
    'li2022': 'Li, J.; Peng, L.; Chen, Q.; et al. Integrin β1 in Pancreatic Cancer: Expressions, Functions, and Clinical Implications. Cancers 2022, 14, 3377. https://doi.org/10.3390/cancers14143377.',
    'akinjiyan2022': 'Akinjiyan, F.A.; Dave, R.M.; Alpert, E.; Longmore, G.D.; Fuh, K.C. DDR2 Expression in Cancer-Associated Fibroblasts Promotes Ovarian Cancer Tumor Invasion and Metastasis through Periostin-ITGB1. Cancers 2022, 14, 3482. https://doi.org/10.3390/cancers14143482.',
    'rotty2012': 'Rotty, J.D.; Wu, C.; Bear, J.E. New insights into the regulation and cellular functions of the ARP2/3 complex. Nat. Rev. Mol. Cell Biol. 2013, 14, 7–12. https://doi.org/10.1038/nrm3492.',
    'goley2006': 'Goley, E.D.; Welch, M.D. The ARP2/3 complex: an actin nucleator comes of age. Nat. Rev. Mol. Cell Biol. 2006, 7, 713–726. https://doi.org/10.1038/nrm2026.',
    'izdebska2020': 'Izdebska, M.; Zielińska, W.; Hałas-Wiśniewska, M.; Grzanka, A. Involvement of Actin and Actin-Binding Proteins in Carcinogenesis. Cells 2020, 9, 2245. https://doi.org/10.3390/cells9102245.',
    'kuijpers2017': 'Kuijpers, T.W.; Tool, A.T.J.; van der Bijl, I.; et al. Combined immunodeficiency with severe inflammation and allergy caused by ARPC1B deficiency. J. Allergy Clin. Immunol. 2017, 140, 273–277.e10. https://doi.org/10.1016/j.jaci.2016.09.061.',
    'rao2021': 'Rao, A.; Barkley, D.; França, G.S.; Yanai, I. Exploring tissue architecture using spatial transcriptomics. Nature 2021, 596, 211–220. https://doi.org/10.1038/s41586-021-03634-9.',
    'newman2015': 'Newman, A.M.; Liu, C.L.; Green, M.R.; et al. Robust enumeration of cell subsets from tissue expression profiles. Nat. Methods 2015, 12, 453–457. https://doi.org/10.1038/nmeth.3337.',
    'elosua2021': 'Elosua-Bayes, M.; Nieto, P.; Mereu, E.; Gut, I.; Heyn, H. SPOTlight: seeded NMF regression to deconvolute spatial transcriptomics spots with single-cell transcriptomes. Nucleic Acids Res. 2021, 49, e50. https://doi.org/10.1093/nar/gkab043.',
    'guo2023': 'Guo, C.; Qu, X.; Tang, X.; Song, Y.; Wang, J.; Hua, K.; Qiu, J. Spatiotemporally deciphering the mysterious mechanism of persistent HPV-induced malignant transition and immune remodelling from HPV-infected normal cervix, precancer to cervical cancer: Integrating single-cell RNA-sequencing and spatial transcriptome. Clin. Transl. Med. 2023, 13, e1219. https://doi.org/10.1002/ctm2.1219.',
    'li2021': 'Li, C.; Guo, L.; Li, S.; Hua, K. Single-cell transcriptomics reveals the landscape of intra-tumoral heterogeneity and transcriptional activities of ECs in CC. Mol. Ther. Nucleic Acids 2021, 24, 682–694. https://doi.org/10.1016/j.omtn.2021.03.017.',
    'lin2024': 'Lin, Z.; Li, X.; Shi, H.; Cao, R.; Zhu, L.; Dang, C.; Sheng, Y.; Fan, W.; Yang, Z.; Wu, S. Decoding the tumor microenvironment and molecular mechanism: unraveling cervical cancer subpopulations and prognostic signatures through scRNA-Seq and bulk RNA-seq analyses. Front. Immunol. 2024, 15, 1351287. https://doi.org/10.3389/fimmu.2024.1351287.',
    'lee2013': 'Lee, Y.-Y.; Kim, T.-J.; Kim, J.-Y.; Choi, C.H.; Do, I.-G.; Song, S.Y.; Sohn, I.; Jung, S.-H.; Bae, D.-S.; Lee, J.-W.; Kim, B.-G. Genetic profiling to predict recurrence of early cervical cancer. Gynecol. Oncol. 2013, 131, 650–654. https://doi.org/10.1016/j.ygyno.2013.10.003.',
    'kleshchevnikov2122': 'Kleshchevnikov, V.; Shmatko, A.; Dann, E.; et al. Cell2location maps fine-grained cell types in spatial transcriptomics. Nat. Biotechnol. 2022, 40, 661–671. https://doi.org/10.1038/s41587-021-01139-4.',
}
CITATION_ORDER = []

def citation_label(keys):
    nums = []
    for k in keys:
        k = k.strip()
        if k not in REFS:
            raise KeyError('Unknown reference key: ' + k)
        if k not in CITATION_ORDER:
            CITATION_ORDER.append(k)
        nums.append(CITATION_ORDER.index(k) + 1)
    nums = sorted(set(nums))
    parts = []
    i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j - i >= 2:
            parts.append('%d–%d' % (nums[i], nums[j]))
        else:
            parts.extend(str(n) for n in nums[i:j + 1])
        i = j + 1
    return '[' + ','.join(parts) + ']'

def add_runs_with_citations(p, text):
    pos = 0
    for m in re.finditer(r'\{\{([^}]+)\}\}', text):
        if m.start() > pos:
            p.add_run(text[pos:m.start()])
        keys = m.group(1).split(',')
        r = p.add_run(citation_label(keys))
        r.font.superscript = True
        pos = m.end()
    if pos < len(text):
        p.add_run(text[pos:])

def set_east_asia(run, font='宋体'):
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn('w:rFonts'))
    if rFonts is None:
        rFonts = OxmlElement('w:rFonts')
        rPr.append(rFonts)
    rFonts.set(qn('w:eastAsia'), font)

def add_body(text, style='text'):
    p = doc.add_paragraph(style=STYLES[style])
    add_runs_with_citations(p, text)
    return p

def add_heading(text, level=1):
    key = {1: 'h1', 2: 'h2', 3: 'h3'}[level]
    p = doc.add_paragraph(style=STYLES[key])
    p.add_run(text)
    p.paragraph_format.keep_with_next = True
    return p

def add_labeled(style_key, label, text, label_bold=True):
    p = doc.add_paragraph(style=STYLES[style_key])
    r = p.add_run(label)
    if label_bold:
        r.bold = True
    add_runs_with_citations(p, text)
    return p

def add_figure(img_path, caption, width_cm=13.2):
    p = doc.add_paragraph(style=STYLES['figure'])
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.keep_with_next = True
    run = p.add_run()
    run.add_picture(img_path, width=Cm(width_cm))
    cap = doc.add_paragraph(style=STYLES['fig_caption'])
    cap.add_run(caption)
    cap.paragraph_format.keep_with_next = False
    return p, cap

def set_cell_border(cell, edge, sz=4, val='single'):
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = tcPr.first_child_found_in('w:tcBorders')
    if tcBorders is None:
        tcBorders = OxmlElement('w:tcBorders')
        tcPr.append(tcBorders)
    el = OxmlElement('w:' + edge)
    el.set(qn('w:val'), val)
    el.set(qn('w:sz'), str(sz))
    el.set(qn('w:space'), '0')
    el.set(qn('w:color'), '000000')
    tcBorders.append(el)

def add_table(caption, headers, rows, widths_cm, note=None, font_size=8.5):
    if caption:
        cap = doc.add_paragraph(style=STYLES['table_caption'])
        cap.add_run(caption)
        cap.paragraph_format.keep_with_next = True
    table = doc.add_table(rows=1, cols=len(headers))
    table.autofit = False
    table.alignment = WD_TABLE_ALIGNMENT.LEFT
    tbl = table._tbl
    tblPr = tbl.tblPr
    # Fixed layout, width and left indent to align with the template text column.
    layout = OxmlElement('w:tblLayout')
    layout.set(qn('w:type'), 'fixed')
    tblPr.append(layout)
    tblW = tblPr.find(qn('w:tblW'))
    if tblW is None:
        tblW = OxmlElement('w:tblW')
        tblPr.append(tblW)
    total_twips = int(sum(widths_cm) * 567)
    tblW.set(qn('w:type'), 'dxa')
    tblW.set(qn('w:w'), str(total_twips))
    tblInd = OxmlElement('w:tblInd')
    tblInd.set(qn('w:type'), 'dxa')
    tblInd.set(qn('w:w'), '2608')
    tblPr.append(tblInd)
    # Table borders: top and bottom only; header gets its own bottom rule.
    borders = OxmlElement('w:tblBorders')
    for edge in ['top', 'left', 'bottom', 'right', 'insideH', 'insideV']:
        el = OxmlElement('w:' + edge)
        if edge in ('top', 'bottom'):
            el.set(qn('w:val'), 'single')
            el.set(qn('w:sz'), '8')
            el.set(qn('w:space'), '0')
            el.set(qn('w:color'), '000000')
        else:
            el.set(qn('w:val'), 'nil')
        borders.append(el)
    tblPr.append(borders)
    # Cell margins.
    mar = OxmlElement('w:tblCellMar')
    for side, w in [('top', 30), ('left', 60), ('bottom', 30), ('right', 60)]:
        el = OxmlElement('w:' + side)
        el.set(qn('w:w'), str(w))
        el.set(qn('w:type'), 'dxa')
        mar.append(el)
    tblPr.append(mar)

    def fill_cell(cell, text, bold=False, align=WD_ALIGN_PARAGRAPH.LEFT):
        cell.text = ''
        p = cell.paragraphs[0]
        p.paragraph_format.first_line_indent = Pt(0)
        p.paragraph_format.left_indent = Pt(0)
        p.paragraph_format.right_indent = Pt(0)
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.0
        p.alignment = align
        r = p.add_run(str(text))
        r.font.size = Pt(font_size)
        r.font.name = 'Palatino Linotype'
        r.bold = bold
        set_east_asia(r, '宋体')
        tcPr = cell._tc.get_or_add_tcPr()
        vAlign = OxmlElement('w:vAlign')
        vAlign.set(qn('w:val'), 'center')
        tcPr.append(vAlign)

    # Header row.
    hdr = table.rows[0]
    trPr = hdr._tr.get_or_add_trPr()
    trPr.append(OxmlElement('w:tblHeader'))
    trPr.append(OxmlElement('w:cantSplit'))
    for i, h in enumerate(headers):
        cell = hdr.cells[i]
        cell.width = Cm(widths_cm[i])
        fill_cell(cell, h, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER)
        set_cell_border(cell, 'bottom', sz=4)
    for row in rows:
        tr = table.add_row()
        trPr = tr._tr.get_or_add_trPr()
        trPr.append(OxmlElement('w:cantSplit'))
        for i, val in enumerate(row):
            cell = tr.cells[i]
            cell.width = Cm(widths_cm[i])
            align = WD_ALIGN_PARAGRAPH.LEFT
            if i == 0:
                align = WD_ALIGN_PARAGRAPH.CENTER
            fill_cell(cell, val, bold=False, align=align)
    # Set grid column widths explicitly.
    grid = tbl.tblGrid
    for i, gc in enumerate(grid.gridCol_lst):
        gc.set(qn('w:w'), str(int(widths_cm[i] * 567)))
    if note:
        p = doc.add_paragraph(style=STYLES['table_footer'])
        p.add_run(note)
    return table


exec(compile(open(r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density\code\v41_content.py', encoding='utf-8').read(), 'v41_content.py', 'exec'))


