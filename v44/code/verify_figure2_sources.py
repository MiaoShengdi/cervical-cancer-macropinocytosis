# -*- coding: utf-8 -*-
"""Recompute the source values used in Figure 2A/B and export a flat check table."""
import os
import pandas as pd

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V35 = os.path.join(BASE, r'08_manuscript\v35_high_density')
SRC = os.path.join(BASE, r'optimization_v4\01_tcga_multiomics\tables')
GENES = ['ITGB1', 'ARPC1B', 'ACTR2']

summ = pd.read_csv(os.path.join(SRC, 'table_target_multiomics_summary.csv')).set_index('target')
tme = pd.read_csv(os.path.join(SRC, 'table_TME_target_cor.csv'))
tme_p = tme.pivot(index='target', columns='score', values='rho')
vd = pd.read_csv(os.path.join(SRC, 'table_multiomics_variance_decomposition.csv'))
partial = (vd.pivot_table(index='target', columns='block', values='partial_R2', aggfunc='sum'))
full = vd.groupby('target')['full_model_R2'].first()
adj = vd.groupby('target')['full_model_adj_R2'].first()

rows = []
for g in GENES:
    rows.append({
        'target': g,
        'cnv_rho': round(float(summ.loc[g, 'cnv_rho']), 6),
        'promoter_beta_rho': round(float(summ.loc[g, 'promoter_beta_rho']), 6),
        'TME_Macrophage_rho': round(float(tme_p.loc[g, 'TME_Macrophage']), 6),
        'TME_CAF_rho': round(float(tme_p.loc[g, 'TME_CAF']), 6),
        'TME_Tcell_rho': round(float(tme_p.loc[g, 'TME_Tcell']), 6),
        'TME_Cytotoxic_rho': round(float(tme_p.loc[g, 'TME_Cytotoxic']), 6),
        'TME_Endothelial_rho': round(float(tme_p.loc[g, 'TME_Endothelial']), 6),
        'full_model_R2': round(float(full.loc[g]), 6),
        'full_model_adj_R2': round(float(adj.loc[g]), 6),
        'partial_R2_cnv': round(float(partial.loc[g, 'cnv_cont']), 6),
        'partial_R2_methylation': round(float(partial.loc[g, 'promoter_beta']), 6),
        'partial_R2_macrophage': round(float(partial.loc[g, 'TME_Macrophage']), 6),
        'partial_R2_CAF': round(float(partial.loc[g, 'TME_CAF']), 6),
    })

out = pd.DataFrame(rows)
out.to_csv(os.path.join(V35, 'Figure2_source_values.csv'), index=False)
print(out.to_string(index=False))