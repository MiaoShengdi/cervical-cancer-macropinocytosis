import os, numpy as np, pandas as pd
from scipy.io import mmread
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
BASE=r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V8=os.path.join(BASE,"optimization_v8_public_validation")
IND=os.path.join(V8,"results","spatial_independent_validation")
OUT=r"C:\Users\miaos\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\v38_work\extref_tables"
os.makedirs(OUT,exist_ok=True)
TYPES=['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']
CANDS=['ITGB1','ARPC1B','ACTR2']
TARGETS=['Fibroblast','Macrophage','Epithelial','Endothelial','T cell']
spots0=pd.read_csv(os.path.join(IND,"ind_spatial_spot_level.csv.gz"))
ext=pd.read_csv(os.path.join(IND,"ind_external_ref_spot_level.csv.gz"))
cols=['spot_id']+['ext_prop_'+t for t in TYPES]
sp=spots0[['spot_id','x','y','nCount','nFeature','SpotType','SpotMap','SpotType2','ITGB1_z','ARPC1B_z','ACTR2_z','MPscore_z']].merge(ext[cols],on='spot_id',how='left',validate='one_to_one')
assert len(sp)==len(spots0)==7535 and sp['ext_prop_Epithelial'].notna().all()
print("mean ext props", sp[['ext_prop_'+t for t in TYPES]].mean().round(4).to_dict())
# neighbours
coords=sp[['x','y']].values.astype(float); tree=cKDTree(coords); k=6
dist,inds=tree.query(coords,k=k+1)
neigh=[[int(j) for j in inds[i] if int(j)!=i][:k] for i in range(len(sp))]
for t in TARGETS:
    arr=sp['ext_prop_'+t].values.astype(float)
    sp['ext_neigh_'+t]=[arr[idx].mean() if len(idx) else np.nan for idx in neigh]
# raw counts for matched controls
m=mmread(os.path.join(IND,"ind_selected_counts.mtx")).tocsr()
genes=[x.strip() for x in open(os.path.join(IND,"ind_selected_genes.txt")) if x.strip()]
gidx={g:i for i,g in enumerate(genes)}
lib=sp['nCount'].values.astype(float)
def raw(g): return np.asarray(m[gidx[g],:].todense()).ravel().astype(float)
def split_hl(feat, rawvec=None):
    if feat=='ITGB1':
        if rawvec is None: rawvec=raw('ITGB1')
        return rawvec>0, rawvec<=0, 'detected_vs_undetected'
    z=sp[feat+'_z'].values.astype(float)
    q75,q25=np.nanpercentile(z,75),np.nanpercentile(z,25)
    return z>=q75, z<=q25, 'top_vs_bottom_quartile'
def bh(p):
    p=np.asarray(p,float); n=len(p); order=np.argsort(p); q=np.empty(n); prev=1.0
    for rank in range(n-1,-1,-1):
        i=order[rank]; prev=min(prev,p[i]*n/(rank+1)); q[i]=prev
    return np.clip(q,0,1)
# raw niche summaries
rng=np.random.default_rng(20261225); nperm=1000
rows=[]
for feat in CANDS+['MPscore']:
    high,low,rule=split_hl(feat)
    nh,nl=int(high.sum()),int(low.sum())
    for t in TARGETS:
        nf=sp['ext_neigh_'+t].values.astype(float)
        obs=float(nf[high].mean()-nf[low].mean())
        # vectorized-ish loop for reproducibility (1000 x)
        perm=np.empty(nperm)
        for b in range(nperm):
            sel=rng.permutation(len(sp)); perm[b]=nf[sel[:nh]].mean()-nf[sel[nh:nh+nl]].mean()
        p_perm=float((1+np.sum(np.abs(perm)>=abs(obs)))/(nperm+1))
        rows.append(dict(candidate=feat,neighbor_type=t,threshold_rule=rule,n_high=nh,n_low=nl,
                         mean_neigh_high=float(nf[high].mean()),mean_neigh_low=float(nf[low].mean()),
                         diff=obs,perm_p=p_perm))
niche=pd.DataFrame(rows); niche['bh_q_all']=bh(niche['perm_p'].values)
niche.to_csv(os.path.join(OUT,"v38_ind_external_niche_raw.csv"),index=False)
# matched controls 50 per candidate x 5 targets
ctrls=pd.read_csv(os.path.join(IND,"ind_matched_controls.csv"))
mc_rows=[]; n_used={}
for feat in CANDS:
    high,low,rule=split_hl(feat)
    feat_ctrls=list(ctrls.loc[ctrls['candidate']==feat,'control_gene'])
    usable=[g for g in feat_ctrls if g in gidx]
    n_used[feat]=len(usable)
    for t in TARGETS:
        nf=sp['ext_neigh_'+t].values.astype(float)
        obs=float(nf[high].mean()-nf[low].mean())
        vals=[]
        for g in usable:
            rv=raw(g)
            if feat=='ITGB1':
                h=rv>0; l=rv<=0
            else:
                v=np.log1p(rv/np.maximum(lib,1.0)*10000.0)
                z=(v-v.mean())/(v.std(ddof=0)+1e-12)
                h=z>=np.percentile(z,75); l=z<=np.percentile(z,25)
            vals.append(float(nf[h].mean()-nf[l].mean()))
        vals=np.asarray(vals,float)
        pg=float((1+np.sum(vals>=obs))/(len(vals)+1))
        pl=float((1+np.sum(vals<=obs))/(len(vals)+1))
        p2=float(min(1.0,2*min(pg,pl)))
        mc_rows.append(dict(candidate=feat,neighbor_type=t,n_controls=len(vals),observed_diff=obs,
                            control_mean=float(vals.mean()),control_sd=float(vals.std(ddof=1)),
                            control_q025=float(np.percentile(vals,2.5)),control_q975=float(np.percentile(vals,97.5)),
                            empirical_p_greater=pg,empirical_p_less=pl,empirical_p_two_sided=p2))
mc=pd.DataFrame(mc_rows)
mc['bh_q_within_deconv_15']=bh(mc['empirical_p_two_sided'].values)
mc.to_csv(os.path.join(OUT,"v38_ind_external_niche_matched.csv"),index=False)
print("n controls used",n_used)
print(mc.round(4).to_string(index=False))
# QC ext props vs SpotMap labels
key_map=[('Epithelial','Squamous'),('Fibroblast','Fibroblast'),('Macrophage','Macro'),('Endothelial','Endothelial'),('T cell','CD4.T'),('B/Plasma','B')]
qc=[]
for comp,lab in key_map:
    ind=(sp['SpotMap'].astype(str)==lab).astype(float)
    rho,p=spearmanr(sp['ext_prop_'+comp],ind)
    qc.append(dict(compartment=comp,spotmap_label=lab,n_labeled=int(ind.sum()),
                   mean_prop_in_labeled=float(sp.loc[ind==1,'ext_prop_'+comp].mean()),
                   mean_prop_other=float(sp.loc[ind==0,'ext_prop_'+comp].mean()),
                   spearman_rho=float(rho),p=float(p)))
pd.DataFrame(qc).to_csv(os.path.join(OUT,"v38_ind_external_deconv_vs_spotmap_qc.csv"),index=False)
# SpotType means
rows2=[]
for st in ['Malignant','Normal']:
    q=sp['SpotType']==st
    rows2.append(dict(SpotType=st,n=int(q.sum()),
        mean_prop_Epithelial=float(sp.loc[q,'ext_prop_Epithelial'].mean()),
        mean_prop_Fibroblast=float(sp.loc[q,'ext_prop_Fibroblast'].mean()),
        mean_Community_Squamous=float(sp.loc[q,'Community_Squamous'].mean()) if 'Community_Squamous' in sp.columns else np.nan,
        mean_module_Epithelial=float(spots0.loc[spots0['SpotType']==st,'module_Epithelial'].mean()),
        mean_MPscore_z=float(sp.loc[q,'MPscore_z'].mean())))
# add Community_Squamous from spots0 because sp subset excluded
for d in rows2:
    d['mean_Community_Squamous']=float(spots0.loc[spots0['SpotType']==d['SpotType'],'Community_Squamous'].mean()) if 'Community_Squamous' in spots0.columns else float('nan')
pd.DataFrame(rows2).to_csv(os.path.join(OUT,"v38_ind_external_spottype_means.csv"),index=False)
# mean proportions
sp[['ext_prop_'+t for t in TYPES]].mean().to_csv(os.path.join(OUT,"v38_ind_external_mean_props.csv"))
print("\nQC\n",pd.DataFrame(qc).round(3).to_string(index=False))
print("\nSpotType\n",pd.DataFrame(rows2).round(3).to_string(index=False))
sp[['spot_id','ext_prop_'+TARGETS[0]]].to_csv(os.path.join(OUT,"dummy.csv"),index=False)
