# -*- coding: utf-8 -*-
"""GSE208654 spatial transcriptomics processing (Normal / HSIL / CSCC / ADC).

Spot barcodes are mapped to Visium v1 array coordinates using a public Visium v1
tissue_positions_list.csv (all 4,983 GSE208654 barcodes matched 100% of the 4,992
Visium v1 barcode set; coordinates are array grid positions, not sample-specific
H&E pixel coordinates).

Outputs:
- data/spatial/spatial_spots.csv.gz
- results/spatial_stage_summary.csv
- results/spatial_morans_I.csv
- results/spatial_correlations.csv
- results/spatial_niche_overlap.csv
- results/spatial_plot_*.csv (for R plotting)
"""
import os, gzip, re, itertools
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
from scipy.stats import spearmanr, pearsonr, fisher_exact
from scipy.spatial import cKDTree

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal"
RAW = os.path.join(ROOT, "data", "spatial", "raw")
SP = os.path.join(ROOT, "data", "spatial")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

MPFILE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v5_hic\inputs\MP110_genes.txt"
mp_genes = [x.strip().upper() for x in open(MPFILE, encoding="utf-8") if x.strip() and not x.startswith("#")]
mp_genes = [g for g in mp_genes if not g.startswith("MIR")]

SAMPLES = [
    ("Normal", "GSM6360689_N"),
    ("HSIL", "GSM6360690_HSIL"),
    ("CSCC", "GSM6360691_SCC"),
    ("ADC", "GSM6360692_ADC"),
]
CAND = ["ITGB1", "ARPC1B", "ACTR2"]
SIGS = {
    "Epithelial": ["EPCAM","KRT5","KRT14","KRT17","KRT8","KRT18","KRT19","TP63","SFN","KRT6A","KRT6B","KRT13","KRT4","PERP"],
    "Macrophage": ["CD68","CD163","CSF1R","C1QA","C1QB","C1QC","APOE","MSR1","MRC1","ITGAM","LYZ","AIF1","TYROBP","FCER1G","CD14"],
    "CAF": ["COL1A1","COL1A2","COL3A1","DCN","LUM","FAP","POSTN","PDGFRB","ACTA2","TAGLN","MYL9","SFRP2","CTHRC1","COL6A2"],
    "T_cell": ["CD3D","CD3E","CD2","TRAC","CD8A","CD4","IL7R","NKG7","GZMA","GZMB","CXCR6","CCL5"],
    "Proliferation": ["MKI67","TOP2A","CCNB1","CCNB2","CDC20","BUB1","AURKB","STMN1","PCNA","MCM2","MCM4","RRM2","TYMS"],
    "Glycolysis": ["HK2","SLC2A1","LDHA","PKM","ENO1","ALDOA","PGK1","GPI","PFKP","TPI1","GAPDH","PDK1","PGAM1","LDHB"],
    "Lysosome": ["LAMP1","LAMP2","CTSA","CTSB","CTSD","CTSH","CTSL","CTSS","GLA","GLB1","HEXA","HEXB","NPC1","NPC2","SCARB2","SORT1","IGF2R","M6PR","ATP6V0A1","ATP6V0C","ATP6V1A","ATP6V1B2","ATP6V1D","ATP6V1F","ATP6V0D1"],
}

# reference Visium v1 full grid (4,992 barcodes) for array coordinates
POSFILE = os.path.join(SP, "tnbc_example", "tnbc_bassiouni", "sample_092a", "spatial", "GSM6433585_092A_tissue_positions_list.csv")
pos = pd.read_csv(POSFILE, header=None, names=["barcode","in_tissue_ref","array_row","array_col","pxl_row_ref","pxl_col_ref"])
pos["barcode"] = pos["barcode"].astype(str)
pos_map = pos.set_index("barcode")[["array_row","array_col"]]

def load_sample(name, prefix):
    feat = pd.read_csv(os.path.join(RAW, f"{prefix}.features.tsv.gz"), sep="\t", header=None, names=["ensembl","symbol","type"])
    feat["symbol"] = feat["symbol"].astype(str).str.upper()
    barcodes = [x.strip() for x in gzip.open(os.path.join(RAW, f"{prefix}.barcodes.tsv.gz"), "rt")]
    with gzip.open(os.path.join(RAW, f"{prefix}.matrix.mtx.gz"), "rb") as fh:
        mat = mmread(fh).tocsr()  # genes x spots
    mat = mat.T.tocsr()  # spots x genes
    print(name, prefix, "matrix", mat.shape, "features", feat.shape)
    # gene symbol -> first column index
    first_idx = {}
    for i, g in enumerate(feat["symbol"].values):
        if g not in first_idx:
            first_idx[g] = i
    # coordinate mapping
    coord = pos_map.reindex(barcodes)
    miss = coord.isna().sum().sum()
    print("  barcode mapping missing:", miss)
    if miss:
        raise RuntimeError("barcode mapping missing")
    return mat, barcodes, first_idx, coord.reset_index(drop=True)

def lognorm(mat):
    lib = np.asarray(mat.sum(axis=1)).ravel().astype(float)
    lib[lib == 0] = 1.0
    # scale rows by 1e4/lib
    scaling = sparse.diags(1e4 / lib)
    m = scaling @ mat
    m.data = np.log1p(m.data)
    return m, lib

def mean_zscore(logmat, idxs):
    sub = logmat[:, idxs].toarray().astype(np.float32)
    mu = sub.mean(axis=0, keepdims=True)
    sd = sub.std(axis=0, keepdims=True)
    sd[sd < 1e-8] = 1.0
    z = (sub - mu) / sd
    return z.mean(axis=1), sub.mean(axis=1)

def morans_i(coords, x, k=6, nperm=499, seed=1):
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    coords_ok = coords[ok]; x = x[ok]
    n = len(x)
    if n < 50 or np.nanstd(x) == 0:
        return np.nan, np.nan, n
    tree = cKDTree(coords_ok)
    d, ind = tree.query(coords_ok, k=min(k+1, n))
    rows = np.repeat(np.arange(n), d.shape[1]-1)
    cols = ind[:, 1:].ravel()
    w = np.ones(len(rows)) / (d.shape[1]-1)
    W = sparse.csr_matrix((w, (rows, cols)), shape=(n, n))
    z = x - x.mean()
    denom = np.sum(z*z)
    obs = (z @ (W @ z)) / denom
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(nperm):
        zp = rng.permutation(z)
        val = (zp @ (W @ zp)) / denom
        if abs(val) >= abs(obs) - 1e-12:
            ge += 1
    p = (ge + 1) / (nperm + 1)
    return obs, p, n

def zscore_vec(x):
    x = np.asarray(x, float)
    sd = x.std()
    return (x - x.mean()) / (sd if sd > 1e-12 else 1.0)

stage_rows = []   # per sample summary
moran_rows = []
corr_rows = []
overlap_rows = []
spot_tables = []
moran_features = CAND + ["MPscore_z", "Macrophage", "CAF", "Epithelial", "T_cell", "Glycolysis", "Lysosome", "Proliferation"]

for stage, prefix in SAMPLES:
    mat, barcodes, first_idx, coord = load_sample(stage, prefix)
    logmat, lib = lognorm(mat)
    nspots = mat.shape[0]
    ngene = np.asarray((mat > 0).sum(axis=1)).ravel()
    df = pd.DataFrame({"barcode": barcodes, "stage": stage, "prefix": prefix,
                       "array_row": coord["array_row"].astype(int).values, "array_col": coord["array_col"].astype(int).values,
                       "nUMI": lib.astype(int), "nGene": ngene.astype(int)})
    # MP genes present
    mp_idx = [first_idx[g] for g in mp_genes if g in first_idx]
    mp_z, mp_raw = mean_zscore(logmat, mp_idx)
    df["MPscore_z"] = mp_z.astype(np.float32)
    df["MPscore_raw"] = mp_raw.astype(np.float32)
    print(f"  MP genes present: {len(mp_idx)}/{len(mp_genes)}")
    # candidates
    for g in CAND:
        if g in first_idx:
            v = logmat[:, first_idx[g]].toarray().ravel().astype(np.float32)
            df[g] = v
            df[g + "_z"] = zscore_vec(v).astype(np.float32)
            df[g + "_pos"] = (mat[:, first_idx[g]].toarray().ravel() > 0).astype(int)
        else:
            print("  MISSING candidate", g)
    # signatures
    for sname, genes in SIGS.items():
        idx = [first_idx[g] for g in genes if g in first_idx]
        z, raw = mean_zscore(logmat, idx)
        df[sname] = z.astype(np.float32)
        df[sname + "_raw"] = raw.astype(np.float32)
        print(f"  signature {sname}: {len(idx)}/{len(genes)} genes")
    # stage-level QC summary
    stage_rows.append({
        "stage": stage, "sample": prefix, "n_spots": nspots,
        "median_UMI": float(np.median(lib)), "median_genes": float(np.median(ngene)),
        "MP_genes_present": len(mp_idx), "MPscore_mean_raw": float(np.mean(mp_raw)), "MPscore_mean_z": float(np.mean(mp_z)),
        "ITGB1_mean_logexpr": float(df["ITGB1"].mean()) if "ITGB1" in df else np.nan,
        "ARPC1B_mean_logexpr": float(df["ARPC1B"].mean()) if "ARPC1B" in df else np.nan,
        "ACTR2_mean_logexpr": float(df["ACTR2"].mean()) if "ACTR2" in df else np.nan,
        "ITGB1_pct_pos": float(df["ITGB1_pos"].mean()*100) if "ITGB1_pos" in df else np.nan,
        "ARPC1B_pct_pos": float(df["ARPC1B_pos"].mean()*100) if "ARPC1B_pos" in df else np.nan,
        "ACTR2_pct_pos": float(df["ACTR2_pos"].mean()*100) if "ACTR2_pos" in df else np.nan,
        "Macrophage_mean": float(df["Macrophage"].mean()), "CAF_mean": float(df["CAF"].mean()), "Epithelial_mean": float(df["Epithelial"].mean()),
    })
    coords = df[["array_col", "array_row"]].values.astype(float)  # x=col, y=row
    # Moran's I
    for f in moran_features:
        if f not in df: continue
        I, p, n = morans_i(coords, df[f].values, k=6, nperm=499, seed=17)
        moran_rows.append({"stage": stage, "feature": f, "moran_I": I, "perm_p": p, "n_spots": n})
    # spatial neighbors for lagged correlation
    tree = cKDTree(coords)
    d, ind = tree.query(coords, k=7)
    rows = np.repeat(np.arange(nspots), 6); cols = ind[:, 1:].ravel()
    W = sparse.csr_matrix((np.ones(len(rows))/6.0, (rows, cols)), shape=(nspots, nspots))
    # spot-level correlations & spatial lag correlations
    target_feats = CAND + ["MPscore_z"]
    for f in target_feats:
        if f not in df: continue
        x = df[f].values.astype(float)
        for s in list(SIGS.keys()):
            y = df[s].values.astype(float)
            rho, p = spearmanr(x, y)
            lag_y = W @ zscore_vec(y)
            # clip extremes for pearson
            lr, lp = pearsonr(zscore_vec(x), lag_y)
            corr_rows.append({"stage": stage, "feature": f, "signature": s, "spearman_rho": rho, "spearman_p": p,
                              "spatial_lag_pearson_r": lr, "spatial_lag_p": lp})
    # niche overlap: top quartile of feature vs top quartile of signature
    for f in target_feats:
        if f not in df: continue
        hi_f = df[f].values >= np.quantile(df[f].values, 0.75)
        for s in ["Macrophage", "CAF", "Epithelial", "Glycolysis", "Lysosome", "Proliferation"]:
            hi_s = df[s].values >= np.quantile(df[s].values, 0.75)
            a = int(np.sum(hi_f & hi_s)); b = int(np.sum(hi_f & ~hi_s)); c = int(np.sum(~hi_f & hi_s)); d0 = int(np.sum(~hi_f & ~hi_s))
            OR, p = fisher_exact([[a, b], [c, d0]], alternative="two-sided")
            overlap_rows.append({"stage": stage, "feature": f, "signature": s, "n_feature_high": int(hi_f.sum()), "n_signature_high": int(hi_s.sum()),
                                 "overlap": a, "odds_ratio": OR, "fisher_p": p,
                                 "pct_signature_high_in_feature_high": 100*a/max(1,hi_f.sum()),
                                 "pct_signature_high_in_rest": 100*c/max(1,(~hi_f).sum())})
    spot_tables.append(df)

spots = pd.concat(spot_tables, ignore_index=True)
spots.to_csv(os.path.join(SP, "spatial_spots.csv.gz"), index=False, compression="gzip")

stage_df = pd.DataFrame(stage_rows)
stage_df.to_csv(os.path.join(RES, "spatial_stage_summary.csv"), index=False, encoding="utf-8-sig")
mor = pd.DataFrame(moran_rows)
# BH q per stage across features
mor["bh_q_within_stage"] = np.nan
for st, sub in mor.groupby("stage"):
    p = sub["perm_p"].values
    order = np.argsort(p)
    q = np.empty_like(p); n = len(p); prev = 1.0
    for rank in range(n-1, -1, -1):
        i = order[rank]
        prev = min(prev, p[i] * n / (rank + 1))
        q[i] = prev
    mor.loc[sub.index, "bh_q_within_stage"] = q
mor.to_csv(os.path.join(RES, "spatial_morans_I.csv"), index=False, encoding="utf-8-sig")
corr = pd.DataFrame(corr_rows)
corr["bh_q_within_stage_feature"] = np.nan
for (st, ft), sub in corr.groupby(["stage", "feature"]):
    p = sub["spearman_p"].values
    order = np.argsort(p); q = np.empty_like(p); n = len(p); prev = 1.0
    for rank in range(n-1, -1, -1):
        i = order[rank]; prev = min(prev, p[i]*n/(rank+1)); q[i] = prev
    corr.loc[sub.index, "bh_q_within_stage_feature"] = q
corr.to_csv(os.path.join(RES, "spatial_correlations.csv"), index=False, encoding="utf-8-sig")
ov = pd.DataFrame(overlap_rows)
ov.to_csv(os.path.join(RES, "spatial_niche_overlap.csv"), index=False, encoding="utf-8-sig")

print("\n=== STAGE SUMMARY ===")
print(stage_df.to_string(index=False))
print("\n=== MORAN'S I (selected) ===")
print(mor.pivot(index="feature", columns="stage", values="moran_I").round(3).to_string())
print("\n=== CORRELATIONS: MPscore_z vs signatures (spearman rho) ===")
print(corr[corr.feature=="MPscore_z"].pivot(index="signature", columns="stage", values="spearman_rho").round(3).to_string())
print("\n=== CORRELATIONS: candidate genes vs CAF/Macrophage/Epithelial (rho) ===")
for f in CAND:
    print(f)
    print(corr[corr.feature==f].pivot(index="signature", columns="stage", values="spearman_rho").round(3).to_string())