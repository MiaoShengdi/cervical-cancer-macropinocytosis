import os, re
import numpy as np
import pandas as pd
from scipy import stats
def bh(p):
    p=np.asarray(p,dtype=float); out=np.full_like(p,np.nan); ok=~np.isnan(p)
    q=p[ok]; n=len(q); order=np.argsort(q); ranked=q[order]*n/np.arange(1,n+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1]
    tmp=np.empty(n); tmp[order]=np.clip(ranked,0,1); out[ok]=tmp; return out

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
base = os.path.join(root, "04_external_validation", "depmap")
outdir = os.path.join(root, "04_external_validation", "tables")
os.makedirs(outdir, exist_ok=True)

genes = ["ITGB1","ARPC1B","ACTR2","ACTR3","ARPC2","ARPC4","ITGA5","ITGB3","ITGAV","CD44","RAC1","CDC42","PAK1","PTK2","SRC","JAK1","JAK2","STAT1","STAT3","EGFR","MTOR","HIF1A","MYC","KRAS","WASL","CSF1R","ITGAM","ITGB2","FN1","SPP1","TGFB1","SMAD2","SMAD3","YAP1","WWTR1","RHOA","ROCK1","LIMK1","CFL1","PFN1"]

model = pd.read_csv(os.path.join(base, "Model.csv"))
cerv_codes = ["CESC","ECAD","CEAD","CEGCC","MCCE","SCCE"]
cerv = model[model["OncotreeCode"].isin(cerv_codes)].copy()
print("cervical models in Model.csv:", len(cerv))

f = os.path.join(base, "CRISPRGeneEffect.csv")
hdr = pd.read_csv(f, nrows=0)
cols = hdr.columns.tolist()
sel = {}
for g in genes:
    m = [c for c in cols if re.match(rf"^{re.escape(g)} \(\d+\)$", str(c))]
    if m:
        sel[g] = m[0]
usecols = [cols[0]] + list(sel.values())
df = pd.read_csv(f, usecols=usecols)
df = df.rename(columns={cols[0]:"ModelID"})
df = df.set_index("ModelID")
df = df.rename(columns={v:k for k,v in sel.items()})
print("CRISPR matrix rows:", df.shape)
print("cervical rows present:", df.index.isin(cerv["ModelID"]).sum(), "/", len(cerv))

wide = cerv[["ModelID","CellLineName","StrippedCellLineName","OncotreeCode","OncotreePrimaryDisease","OncotreeSubtype","Age","Sex"]].merge(df.reset_index(), on="ModelID", how="left")
wide["histology_group"] = np.select(
    [wide["OncotreeCode"].eq("CESC"), wide["OncotreeCode"].isin(["ECAD","CEAD"])],
    ["Squamous (CESC)", "Adenocarcinoma (ECAD/CEAD)"], default="Other cervical")
wide.to_csv(os.path.join(outdir, "table_DepMap_cervical_gene_effect_wide.csv"), index=False)

long = wide.melt(id_vars=["ModelID","CellLineName","OncotreeCode","histology_group"], value_vars=[g for g in sel], var_name="gene", value_name="gene_effect")
long = long.dropna(subset=["gene_effect"])
long.to_csv(os.path.join(outdir, "table_DepMap_cervical_gene_effect_long.csv"), index=False)

# pan-cancer background and cervical summary
rows=[]
for g in sel:
    if g not in df.columns: continue
    pan = pd.to_numeric(df[g], errors="coerce").dropna()
    cv = pd.to_numeric(wide[g], errors="coerce").dropna()
    if len(cv)==0: continue
    rest = pan[~pan.index.isin(cv.index)]
    try:
        p = stats.mannwhitneyu(cv, rest, alternative="two-sided").pvalue
    except Exception:
        p = np.nan
    rows.append(dict(gene=g, n_models=len(cv), median=round(cv.median(),4), mean=round(cv.mean(),4),
                     sd=round(cv.std(),4), min=round(cv.min(),4), max=round(cv.max(),4),
                     n_lt_05=int((cv < -0.5).sum()), pct_lt_05=round((cv < -0.5).mean()*100,1),
                     n_lt_10=int((cv < -1).sum()), pct_lt_10=round((cv < -1).mean()*100,1),
                     pan_median=round(pan.median(),4), pan_pct_lt_05=round((pan < -0.5).mean()*100,1),
                     cervical_minus_pan_median=round(cv.median()-pan.median(),4), mannwhitney_p=p))
summ=pd.DataFrame(rows).rename(columns={"n_lt_05":"n_lt_-0.5","pct_lt_05":"pct_lt_-0.5","n_lt_10":"n_lt_-1","pct_lt_10":"pct_lt_-1","pan_pct_lt_05":"pan_pct_lt_-0.5"})
if len(summ):
    summ["mannwhitney_fdr"] = bh(summ["mannwhitney_p"].fillna(1))
    summ = summ.sort_values("median")
    summ.to_csv(os.path.join(outdir, "table_DepMap_cervical_gene_summary.csv"), index=False)
print("\n=== Top dependency genes in cervical models (sorted by median) ===")
print(summ.head(20).to_string(index=False))
print("\n=== Core genes ===")
print(summ[summ["gene"].isin(["ITGB1","ARPC1B","ACTR2","ACTR3","ARPC2","JAK1","JAK2","ITGA5","CD44","RAC1","CDC42","STAT1","STAT3"])].to_string(index=False))

# histology comparison
squ = wide[wide["OncotreeCode"].eq("CESC")]
non = wide[wide["histology_group"].eq("Adenocarcinoma (ECAD/CEAD)")]
rows2=[]
for g in sel:
    a=pd.to_numeric(squ[g],errors="coerce").dropna(); b=pd.to_numeric(non[g],errors="coerce").dropna()
    if len(a)<2 or len(b)<2: continue
    try: p=stats.mannwhitneyu(a,b,alternative="two-sided").pvalue
    except Exception: p=np.nan
    rows2.append(dict(gene=g, n_squamous=len(a), median_squamous=round(a.median(),4),
                      n_adeno=len(b), median_adeno=round(b.median(),4),
                      delta_median=round(a.median()-b.median(),4), mannwhitney_p=p))
hist=pd.DataFrame(rows2)
if len(hist):
    hist["fdr"] = bh(hist["mannwhitney_p"].fillna(1))
    hist=hist.sort_values("mannwhitney_p")
    hist.to_csv(os.path.join(outdir, "table_DepMap_cervical_histology_comparison.csv"), index=False)
print("\n=== Squamous vs Adenocarcinoma ===")
print(hist.head(15).to_string(index=False))

# models for core genes
print("\n=== Per-model core gene effects ===")
print(wide[["CellLineName","OncotreeCode","ITGB1","ARPC1B","ACTR2","JAK1","JAK2"]].sort_values(["OncotreeCode","CellLineName"]).to_string(index=False))


