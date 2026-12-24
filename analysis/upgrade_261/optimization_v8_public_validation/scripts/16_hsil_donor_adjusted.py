# Donor-stratified HSIL vs epithelial comparison adjusted for proliferation and quality.
import os
import numpy as np
import pandas as pd
from scipy import stats

V8 = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
OUT = os.path.join(V8, 'results', 'hsil_trajectory')
d = pd.read_csv(os.path.join(OUT, 'hsil_epithelial_trajectory_cells.csv.gz'))
rows = []
for donor in ['Treat.GSM6360684', 'Treat.GSM6360685']:
    g = d[d['orig.ident'] == donor].copy()
    for f in ['ITGB1', 'ARPC1B', 'ACTR2', 'MPscore']:
        y = g[f].values.astype(float)
        X = np.column_stack([np.ones(len(g)), (g.cellType == 'HSIL').astype(float), g.MKI67.values,
                             np.log1p(g.nCount_RNA.values), g.nFeature_RNA.values, g['percent.mt'].values])
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        resid = y - X @ beta
        dof = len(y) - X.shape[1]
        s2 = resid @ resid / dof
        cov = s2 * np.linalg.inv(X.T @ X)
        se = np.sqrt(np.diag(cov))
        t = beta[1] / se[1]
        pval = 2 * stats.t.sf(abs(t), dof)
        rows.append(dict(donor=donor, n_cells=len(g), n_HSIL=int((g.cellType == 'HSIL').sum()),
                         feature=f, HSIL_coef=beta[1], se=se[1], t=t, p=pval,
                         covariates='MKI67 + log1p(nCount_RNA) + nFeature_RNA + percent.mt'))
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'hsil_donor_adjusted_ols.csv'), index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))