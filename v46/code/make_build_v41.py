# -*- coding: utf-8 -*-
src = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v40_high_density\code\build_manuscript_v40.py"
dst = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density\code\build_manuscript_v41.py"
t = open(src, encoding="utf-8").read().replace("v40", "v41")
add = """    'guo2023': 'Guo, C.; Qu, X.; Tang, X.; Song, Y.; Wang, J.; Hua, K.; Qiu, J. Spatiotemporally deciphering the mysterious mechanism of persistent HPV-induced malignant transition and immune remodelling from HPV-infected normal cervix, precancer to cervical cancer: Integrating single-cell RNA-sequencing and spatial transcriptome. Clin. Transl. Med. 2023, 13, e1219. https://doi.org/10.1002/ctm2.1219.',
    'li2021': 'Li, C.; Guo, L.; Li, S.; Hua, K. Single-cell transcriptomics reveals the landscape of intra-tumoral heterogeneity and transcriptional activities of ECs in CC. Mol. Ther. Nucleic Acids 2021, 24, 682–694. https://doi.org/10.1016/j.omtn.2021.03.017.',
    'lin2024': 'Lin, Z.; Li, X.; Shi, H.; Cao, R.; Zhu, L.; Dang, C.; Sheng, Y.; Fan, W.; Yang, Z.; Wu, S. Decoding the tumor microenvironment and molecular mechanism: unraveling cervical cancer subpopulations and prognostic signatures through scRNA-Seq and bulk RNA-seq analyses. Front. Immunol. 2024, 15, 1351287. https://doi.org/10.3389/fimmu.2024.1351287.',
    'lee2013': 'Lee, Y.-Y.; Kim, T.-J.; Kim, J.-Y.; Choi, C.H.; Do, I.-G.; Song, S.Y.; Sohn, I.; Jung, S.-H.; Bae, D.-S.; Lee, J.-W.; Kim, B.-G. Genetic profiling to predict recurrence of early cervical cancer. Gynecol. Oncol. 2013, 131, 650–654. https://doi.org/10.1016/j.ygyno.2013.10.003.',
"""
t = t.replace("    'kleshchevnikov2122':", add + "    'kleshchevnikov2122':")
open(dst, "w", encoding="utf-8").write(t)
print("written", len(t))