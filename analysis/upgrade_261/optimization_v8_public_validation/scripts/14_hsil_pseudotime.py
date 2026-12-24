# Diffusion pseudotime of epithelial + HSIL cells from the unpublished HSIL scRNA dataset.
# Harmony embedding (batch-corrected by donor) -> kNN adaptive Gaussian kernel -> diffusion map ->
# DPT rooted in normal epithelial cells; donor-level correlations account for cell-level pseudoreplication.
import os
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.neighbors import NearestNeighbors

V8 = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
IN = os.path.join(V8, 'results', 'hsil_trajectory', 'hsil_epithelial_trajectory_cells.csv.gz')
OUT = os.path.join(V8, 'results', 'hsil_trajectory')
d = pd.read_csv(IN)
print('cells:', d.shape)
H = [f'H{i}' for i in range(1, 21)]
X = d[H].values.astype(float)
# cosine geometry is standard for diffusion maps on PCA/harmony embeddings; euclidean on scaled PCs also fine.
# normalize rows (cosine) for a scale-free embedding
Xn = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-9)
k = 30
nbrs = NearestNeighbors(n_neighbors=k, metric='euclidean').fit(Xn)
dist, inds = nbrs.kneighbors(Xn)
sigma = dist[:, -1].copy()
sigma[sigma < 1e-9] = 1.0
# local adaptive kernel, symmetrized
rows = np.repeat(np.arange(len(d)), k)
cols = inds.ravel()
w = np.exp(-(dist.ravel() ** 2) / (sigma[rows] * sigma[cols]))
W = sparse.csr_matrix((w, (rows, cols)), shape=(len(d), len(d)))
W = W.maximum(W.T)
W = sparse.csr_matrix(W)
deg = np.asarray(W.sum(axis=1)).ravel()
deg[deg < 1e-12] = 1e-12
Dm = sparse.diags(1.0 / np.sqrt(deg))
M = Dm @ W @ Dm
# top eigenvectors of symmetric normalized transition matrix
evals, evecs = eigsh(M, k=15, which='LA', tol=1e-6)
order = np.argsort(evals)[::-1]
evals = evals[order]; evecs = evecs[:, order]
print('top eigenvalues:', np.round(evals[:8], 4))
psi = evecs / np.sqrt(deg)[:, None]
psi = psi[:, 1:]          # drop trivial component
lam = evals[1:]
# choose diagnostic diffusion component separating HSIL from epithelial
is_hsil = (d['cellType'].values == 'HSIL').astype(int)
diag_scores = []
for j in range(psi.shape[1]):
    v = psi[:, j]
    # standardized mean difference (Cohen's d)
    a = v[is_hsil == 1]; b = v[is_hsil == 0]
    sd = np.sqrt((a.var(ddof=1) * len(a) + b.var(ddof=1) * len(b)) / len(v))
    diag_scores.append(abs(a.mean() - b.mean()) / max(sd, 1e-9))
diag = int(np.argmax(diag_scores))
print('diagnostic component index (nontrivial):', diag + 1, ' Cohen d:', round(diag_scores[diag], 3))
v = psi[:, diag].copy()
# orient so HSIL has higher values
if v[is_hsil == 1].mean() < v[is_hsil == 0].mean():
    psi[:, diag] *= -1.0
    v = psi[:, diag]
# root: normal epithelial cell at the low extreme of the diagnostic component, restricted to well-covered cells
normal_mask = (is_hsil == 0)
cand_root_idx = np.where(normal_mask)[0]
q_cut = np.quantile(v[cand_root_idx], 0.02)
root_pool = cand_root_idx[v[cand_root_idx] <= q_cut]
# choose cell closest to median nFeature within this extreme pool to avoid outliers
nf = d['nFeature_RNA'].values
root = int(root_pool[np.argmin(np.abs(nf[root_pool] - np.median(nf[root_pool])))])
print('root cell:', d.iloc[root][['cell','orig.ident','cellType']].to_dict())
# DPT using first 8 nontrivial components, weight lambda/(1-lambda)
ncomp = min(8, psi.shape[1])
lamb = np.clip(lam[:ncomp], 0, 0.999)
weights = lamb / (1.0 - lamb)
diff = psi[:, :ncomp] - psi[root, :ncomp][None, :]
dpt = np.sqrt(np.sum((diff ** 2) * weights[None, :], axis=1))
pt = (dpt - dpt.min()) / max(dpt.max() - dpt.min(), 1e-12)
d['pseudotime'] = pt
d['diagnostic_dc'] = v
print('DPT correlation with HSIL label (Spearman):', spearmanr(pt, is_hsil))
print('DPT by cell type:\n', d.groupby('cellType')['pseudotime'].describe().round(3).to_string())
print('DPT by donor:\n', d.groupby(['orig.ident','cellType'])['pseudotime'].median().round(3).to_string())

# root-sensitivity: alternative roots at 1%, 5%, 10%, 20% quantiles of normal epithelial diagnostic DC
root_sens = []
for qq in [0.01, 0.05, 0.10, 0.20]:
    pool = cand_root_idx[v[cand_root_idx] <= np.quantile(v[cand_root_idx], qq)]
    rr = int(pool[np.argmin(np.abs(nf[pool] - np.median(nf[pool])))])
    dd = psi[:, :ncomp] - psi[rr, :ncomp][None, :]
    dp = np.sqrt(np.sum((dd ** 2) * weights[None, :], axis=1))
    p2 = (dp - dp.min()) / max(dp.max() - dp.min(), 1e-12)
    root_sens.append(dict(root_quantile=qq, root_cell=d.iloc[rr]['cell'], spearman_vs_main=spearmanr(pt, p2)[0]))
print('\nRoot sensitivity:\n', pd.DataFrame(root_sens).round(4).to_string(index=False))

# trajectories: Spearman across all cells (descriptive, cells are not independent)
features = ['ITGB1','ARPC1B','ACTR2','MPscore','MKI67','VIM','CDH1','KRT17','KRT5','KRT14','EPCAM','ISG15','IFIT1','CDKN1A']
features = [f for f in features if f in d.columns]
all_rows = []
for f in features:
    rho, p = spearmanr(d['pseudotime'], d[f], nan_policy='omit')
    all_rows.append(dict(level='all_cells', group='all', feature=f, n=int(d[f].notna().sum()), spearman_rho=rho, p=p))
# donor-level Spearman (n=6 donors; primary units for inference)
donor_rows = []
for donor, g in d.groupby('orig.ident'):
    for f in ['ITGB1','ARPC1B','ACTR2','MPscore']:
        if g['pseudotime'].nunique() > 5 and g[f].nunique() > 1:
            rho, p = spearmanr(g['pseudotime'], g[f], nan_policy='omit')
            donor_rows.append(dict(donor=donor, n_cells=len(g), feature=f, spearman_rho=rho, p=p))
donor_df = pd.DataFrame(donor_rows)
print('\nDonor-level Spearman with pseudotime:\n', donor_df.round(3).to_string(index=False))
# within-donor HSIL vs epithelial comparison in the donor with both cell types (descriptive)
hsil_donors = d[d.cellType == 'HSIL']['orig.ident'].unique()
within_rows = []
for donor in hsil_donors:
    g = d[d['orig.ident'] == donor]
    a = g[g.cellType == 'HSIL']; b = g[g.cellType == 'epithelial cells']
    if len(a) < 20 or len(b) < 20: continue
    for f in ['ITGB1','ARPC1B','ACTR2','MPscore','MKI67','VIM','KRT17']:
        if f not in g.columns: continue
        u, p = mannwhitneyu(a[f].dropna(), b[f].dropna(), alternative='two-sided')
        within_rows.append(dict(donor=donor, n_HSIL=len(a), n_epithelial=len(b), feature=f,
                                mean_HSIL=a[f].mean(), mean_epithelial=b[f].mean(),
                                diff=a[f].mean()-b[f].mean(), mannwhitney_p=p))
within_df = pd.DataFrame(within_rows)
print('\nWithin-donor HSIL vs epithelial (descriptive):\n', within_df.round(3).to_string(index=False))

# pseudotime bins for plotting
bins = np.linspace(0, 1, 21)
d['pt_bin'] = pd.cut(d['pseudotime'], bins=bins, include_lowest=True, labels=False) + 1
bin_rows = []
for b, g in d.groupby('pt_bin'):
    rec = dict(pt_bin=int(b), pt_mid=float(g['pseudotime'].mean()), n=len(g),
               frac_HSIL=float((g['cellType'] == 'HSIL').mean()),
               mean_ITGB1=g['ITGB1'].mean(), mean_ARPC1B=g['ARPC1B'].mean(),
               mean_ACTR2=g['ACTR2'].mean(), mean_MPscore=g['MPscore'].mean())
    for f in ['MKI67','VIM','KRT17','ISG15']:
        if f in g.columns: rec['mean_' + f] = g[f].mean()
    bin_rows.append(rec)
bin_df = pd.DataFrame(bin_rows)
bin_df.to_csv(os.path.join(OUT, 'hsil_trajectory_bins.csv'), index=False)
pd.DataFrame(all_rows).to_csv(os.path.join(OUT, 'hsil_trajectory_all_cell_correlations.csv'), index=False)
donor_df.to_csv(os.path.join(OUT, 'hsil_trajectory_donor_correlations.csv'), index=False)
within_df.to_csv(os.path.join(OUT, 'hsil_trajectory_within_donor_HSIL_vs_epithelial.csv'), index=False)
pd.DataFrame(root_sens).to_csv(os.path.join(OUT, 'hsil_trajectory_root_sensitivity.csv'), index=False)
d.to_csv(os.path.join(OUT, 'hsil_epithelial_trajectory_cells.csv.gz'), index=False, compression='gzip')
print('\nBin table:\n', bin_df.round(3).to_string(index=False))
print('DONE hsil pseudotime')