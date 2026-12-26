# -*- coding: utf-8 -*-
src = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density\code\build_figures_v39.py"
dst = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density\code\build_fig12_v41.py"
L = open(src, encoding="utf-8").read().splitlines()
out = L[:340]
t = "\n".join(out)
t = t.replace(r"08_manuscript\v39_high_density\figures_main", r"08_manuscript\v41_high_density\figures_main")
t = t.replace(r"08_manuscript\v39_high_density\figures_supp", r"08_manuscript\v41_high_density\figures_supp")
t = t.replace(r"optimization_v8_public_validation\results\bulk_deconv\tables\TCGA_CESC_bulk_marker_candidate_correlations.csv", r"08_manuscript\v41_high_density\source_tables\v41_TCGA_bulk_marker_candidate_correlations_n250.csv")
open(dst, "w", encoding="utf-8").write(t)
print("written", len(t))