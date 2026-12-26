# -*- coding: utf-8 -*-
"""v40 scientific sensitivity: module-resolved and direction-signed MPscore in the independent CSCC Stereo-seq section; plus analysis-set accounting."""
import os, numpy as np, pandas as pd
from scipy.io import mmread
from scipy.stats import spearmanr, t as tdist
from sklearn.linear_model import LogisticRegression

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
V8 = os.path.join(BASE, "optimization_v8_public_validation")
V40 = os.path.join(BASE, "08_manuscript", "v40_high_density")
ST = os.path.join(V40, "source_tables")
os.makedirs(ST, exist_ok=True)

# annotation from the v40 package copy of Table S3
ann = pd.read_csv(os.path.join(V40, "Table_S3_MP110_gene_set.csv"))
ann = ann.rename(columns={"Gene symbol": "gene", "Functional module": "module", "Effect on macropinocytosis": "effect"})
ann["gene"] = ann["gene"].astype(str).str.strip()
assert len(ann) == 110

m = mmread(os.path.join(IND, "ind_selected_counts.mtx")).tocsc()
genes = [x.strip() for x in open(os.path.join(IND, "ind_selected_genes.txt")) if x.strip()]
spots = pd.read_csv(os.path.join(IND, "ind_spatial_spots.csv"))
lib = spots["nCount"].values.astype(float)
X = np.log1p(m.T.toarray().astype(np.float32) / np.maximum(lib, 1.0)[:, None] * 10000.0)
gidx = {g: i for i, g in enumerate(genes)}

mp = [x.strip() for x in open(os.path.join(IND, "MP_genes_present_in_reference.txt")) if x.strip()]
mp_present = [g for g in mp if g in gidx]
assert len(mp) == 106 and len(mp_present) == 99
annp = ann[ann.gene.isin(mp_present)].copy()
assert len(annp) == 99 and set(annp.gene) == set(mp_present)

def zvec(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / (v.std(ddof=0) + 1e-12)

Z = {g: zvec(X[:, gidx[g]]) for g in genes}
mods = pd.read_csv(os.path.join(IND, "ind_marker_module_scores.csv.gz"))
d = spots.merge(mods, on="spot_id", how="inner", validate="one_to_one")
stored = pd.read_csv(os.path.join(IND, "ind_spatial_spot_level.csv.gz"), usecols=["spot_id", "MPscore_z"])
d = d.merge(stored, on="spot_id", how="inner")
assert len(d) == 7535
is_mal = (d["SpotType"] == "Malignant").values
logc = np.log1p(d["nCount"].values.astype(float))
logf = np.log1p(d["nFeature"].values.astype(float))
Xcov = np.column_stack([logc, logf]); Xcov = (Xcov - Xcov.mean(0)) / Xcov.std(0)
Xdesign = np.column_stack([Xcov, Xcov[:, 0] ** 2, Xcov[:, 1] ** 2, Xcov[:, 0] * Xcov[:, 1]])
clf = LogisticRegression(C=1.0, max_iter=5000, solver="lbfgs").fit(Xdesign, is_mal.astype(int))
p = clf.predict_proba(Xdesign)[:, 1]
w = np.where(is_mal, 1 - p, p)
wn = w / w.mean()

def wmean(v, ww):
    return float(np.sum(v * ww) / np.sum(ww))

def wls(y, X):
    X = np.column_stack([np.ones(len(y)), X])
    XtWX = X.T @ (X * wn[:, None])
    beta = np.linalg.lstsq(XtWX, X.T @ (wn * y), rcond=None)[0]
    resid = y - X @ beta
    n, k = X.shape
    cov = np.linalg.inv(XtWX) * (np.sum(wn * resid ** 2) / (n - k))
    se = np.sqrt(np.diag(cov))
    return beta, se

rng = np.random.default_rng(20261225)
B = 2000
idx_m = np.where(is_mal)[0]; idx_n = np.where(~is_mal)[0]
allmods = ["Epithelial", "CAF", "Macrophage", "DC", "T cell", "Endothelial"]

def summarize(score_id, category, score_label, score, n_genes, note):
    z = zvec(score)
    wd = wmean(z[idx_m], w[idx_m]) - wmean(z[idx_n], w[idx_n])
    boot = np.empty(B)
    for b in range(B):
        sm = rng.choice(idx_m, len(idx_m), replace=True)
        sn = rng.choice(idx_n, len(idx_n), replace=True)
        boot[b] = wmean(z[sm], w[sm]) - wmean(z[sn], w[sn])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    b_epi, se_epi = wls(z, np.column_stack([is_mal.astype(float), d["Epithelial"].values]))
    b_all, se_all = wls(z, np.column_stack([is_mal.astype(float)] + [d[c].values for c in allmods]))
    rho = spearmanr(z, d["Epithelial"].values).correlation
    return dict(score_id=score_id, category=category, score_label=score_label, n_genes=int(n_genes),
                depth_weighted_diff=round(wd, 4), ci_low=round(float(lo), 4), ci_high=round(float(hi), 4),
                unweighted_diff=round(float(z[idx_m].mean() - z[idx_n].mean()), 4),
                wls_epithelial_beta=round(float(b_epi[1]), 4), wls_epithelial_se=round(float(se_epi[1]), 4),
                wls_all_six_modules_beta=round(float(b_all[1]), 4), wls_all_six_modules_se=round(float(se_all[1]), 4),
                spearman_rho_epithelial=round(float(rho), 4), note=note)

res = []
mp99 = np.mean([Z[g] for g in mp_present], axis=0)
assert abs(np.corrcoef(zvec(mp99), d["MPscore_z"].values)[0, 1] - 1.0) < 1e-8
res.append(summarize("MPscore_unsigned_99", "Reference score", "MPscore (unsigned mean z-score, 99 genes)", mp99, 99,
                     "Unsigned mean of 84 promotes, 11 inhibits and 4 context-dependent genes; independent bootstrap gives 0.198-0.345, consistent with the reported 0.197-0.344."))
mod_short = {
    "A. Upstream signalling": "Module A: upstream signalling",
    "B. Cytoskeleton and membrane protrusion": "Module B: cytoskeleton and membrane protrusion",
    "C. Membrane phospholipid metabolism": "Module C: membrane phospholipid metabolism",
    "D. Macropinosome maturation and trafficking": "Module D: macropinosome maturation and trafficking",
    "E. Receptor, adhesion and microenvironment": "Module E: receptor, adhesion and microenvironment",
    "F. Transcriptional and stress regulation": "Module F: transcriptional and stress regulation",
}
for modname, g in annp.groupby("module"):
    gs = list(g.gene)
    sc = np.mean([Z[x] for x in gs], axis=0)
    res.append(summarize("module_" + modname[0], "Functional module", mod_short[modname], sc, len(gs),
                         "Mean z-score of detectable genes in this module; module G (three miRNAs) was not detectable."))
prom = list(annp.loc[annp.effect == "Promotes", "gene"])
inh = list(annp.loc[annp.effect == "Inhibits", "gene"])
ctx = list(annp.loc[annp.effect == "Context-dependent", "gene"])
assert len(prom) == 84 and len(inh) == 11 and len(ctx) == 4
res.append(summarize("promotes_only_84", "Directional sensitivity", "Promotes-only score (84 genes)",
                     np.mean([Z[x] for x in prom], axis=0), len(prom), "Mean z-score of genes annotated as promoting macropinocytosis."))
res.append(summarize("inhibits_only_11", "Directional sensitivity", "Inhibits-only score (11 genes)",
                     np.mean([Z[x] for x in inh], axis=0), len(inh), "Mean z-score of genes annotated as inhibiting macropinocytosis."))
res.append(summarize("signed_95", "Directional sensitivity", "Sign-oriented score (+ promotes, - inhibits; 95 genes)",
                     np.mean([Z[x] for x in prom] + [-Z[x] for x in inh], axis=0), len(prom) + len(inh),
                     "Context-dependent genes (MTOR, PIP5K1A, SLC9A1, IGF1R) excluded."))
out = pd.DataFrame(res)
out.to_csv(os.path.join(ST, "v40_module_signed_mp_score.csv"), index=False)

# ---------------- analysis-set accounting (computed from actual files) ----------------
needed = [x.strip() for x in open(os.path.join(V8, "data", "independent_spatial", "scidb11624", "needed_genes.txt")) if x.strip()]
deconv = [x.strip() for x in open(os.path.join(V8, "data", "independent_spatial", "scidb11624", "deconv_marker_genes.txt")) if x.strip()]
ctrls = pd.read_csv(os.path.join(IND, "ind_matched_controls.csv"))
ref = pd.read_csv(os.path.join(IND, "reference_9comp_pseudobulk.csv.gz"), index_col=0)
mkdf = pd.read_csv(os.path.join(V8, "results", "spatial_external_ref_filtered", "external_ref_filtered_markers.csv"))
filtered_markers = sorted(set(mkdf["gene"].astype(str)))
present_needed = sorted(set(needed) & set(genes))
unique_ctrl = sorted(set(ctrls["control_gene"]))
present_deconv = sorted(set(deconv) & set(genes))
nonrp_deconv = [g for g in present_deconv if not g.startswith(("MT-", "RPL", "RPS", "MRPL", "MRPS"))]
assert len(ann) == 110 and len(deconv) == 1064 and len(mp) == 106 and len(needed) == 1170
assert len(set(needed) - (set(deconv) | set(mp))) == 7 and (set(deconv) | set(mp)) <= set(needed)
assert len(genes) == 1253 and len(present_needed) == 1148 and len(unique_ctrl) == 105
assert set(genes) == set(present_needed) | set(unique_ctrl)
assert len(present_deconv) == 1048 and len(nonrp_deconv) == 1046
eg = [x.strip() for x in open(os.path.join(IND, "ind_external_marker_genes.txt")) if x.strip()]
assert len(set(eg)) == 445 and len(set(eg) & set(genes)) == 0
usable_map = set(g for g in filtered_markers if g in ref.index and g in (set(genes) | set(eg)))
assert len(usable_map) == 660 and len(usable_map & set(genes)) == 215 and len(usable_map & set(eg)) == 445
acc = [
 dict(stage="1. Curated macropinocytosis panel", gene_set="110-gene set", n_genes=110,
      definition="107 protein-coding genes and 3 miRNA genes (MIR103A1, MIR103A2, MIR107), grouped into seven functional modules (A-G).",
      role="Annotation and reference set; not all genes are detectable in every platform."),
 dict(stage="2. Independent-section request list", gene_set="Requested export panel", n_genes=1170,
      definition="1,064 external-reference candidate marker genes (top 120 per compartment per source dataset) plus 106 macropinocytosis genes (7 overlapping) plus 7 additional QC marker genes, giving 1,170 unique requested genes; includes ITGB1, ARPC1B, ACTR2 and 26 QC marker genes (overlapping).",
      role="Defines the genes requested from the Stereo-seq object; not a separate analysis sample."),
 dict(stage="3. Request-list genes present in independent section", gene_set="Present requested genes", n_genes=1148,
      definition="Of the 1,170 requested genes, 1,148 were detected in the independent CSCC section and exported; these genes were also excluded from the matched-control background.",
      role="Part of the 1,253-gene spot-level export matrix."),
 dict(stage="4. External-reference candidate markers present in independent section", gene_set="Marker genes present", n_genes=1048,
      definition="1,048 of the 1,064 external-reference candidate markers were present in the independent section (1,046 after excluding two ribosomal/mitochondrial genes), and form part of the marker background.",
      role="Marker background; the NNLS model uses the 660 externally filtered subset in row 5."),
 dict(stage="5. Filtered external-reference markers", gene_set="NNLS filtered markers", n_genes=660,
      definition="Top 100 positive markers per compartment across nine compartments after excluding ribosomal and mitochondrial genes, requiring at least 10% expression in the compartment and a positive difference versus the remaining compartments; all 660 were usable in the independent object (215 in the 1,253-gene export matrix and 445 in a separate external marker count matrix with no overlap).",
      role="Marker-constrained NNLS in Figures 5 and 7 and the 1,000-spot simulation benchmark (Table S25)."),
 dict(stage="6. Detectable macropinocytosis genes", gene_set="MPscore genes", n_genes=99,
      definition="99 of 106 reference-present macropinocytosis genes were detectable in the independent section (84 promotes, 11 inhibits, 4 context-dependent; modules A-F only; three module G miRNAs not detected).",
      role="Unsigned MPscore (mean z-score) and module/direction sensitivity (Tables S4 and S29)."),
 dict(stage="7. Leave-one-out score", gene_set="LOO MPscore genes", n_genes=96,
      definition="The 99 MPscore genes minus the three focal candidates (ITGB1, ARPC1B and ACTR2).",
      role="Leave-one-out sensitivity (Table S4)."),
 dict(stage="8. Expression- and detection-matched controls", gene_set="Unique matched-control genes", n_genes=105,
      definition="150 candidate-control pairs (50 per candidate; ARPC1B and ACTR2 sets overlap by 45 genes; 105 unique genes) selected from all expressed genes with detection >5%, excluding ribosomal/mitochondrial genes and the entire 1,170-gene request list, by smallest sum of absolute z-score differences in mean log1p(CP10K) expression and detection rate.",
      role="Matched-control negative controls in Tables S16, S18 and S23."),
 dict(stage="9. Final independent-section expression matrix", gene_set="Spot-level export matrix", n_genes=1253,
      definition="1,148 present request-list genes plus 105 unique matched-control genes (1,148 + 105 = 1,253); supplies candidate expression, MPscore, marker-module, neighbourhood and matched-control analyses.",
      role="Source matrix for all spot-level scores, NNLS neighbourhood and matched-control analyses in the independent section."),
 dict(stage="10. Separate external marker count matrix", gene_set="External reference markers not in export matrix", n_genes=445,
      definition="445 of the 660 filtered external-reference markers were absent from the 1,253-gene export matrix and were counted separately for NNLS only; the other 215 markers were already in the export matrix.",
      role="Supplies the remaining NNLS markers in Figures 5 and 7 and the simulation benchmark; not used for candidate expression or matched controls."),
 dict(stage="11. GSE208654 same-cohort mapping", gene_set="GSE208654 MPscore genes", n_genes=106,
      definition="106 detectable macropinocytosis genes from the 110-gene set in the GSE208654 Visium object.",
      role="Exploratory four-stage same-cohort mapping only (Supplementary Figure S1; not validation)."),
]
pd.DataFrame(acc).to_csv(os.path.join(ST, "v40_analysis_set_accounting.csv"), index=False)
print("wrote", os.path.join(ST, "v40_module_signed_mp_score.csv"), len(out), "rows")
print("wrote", os.path.join(ST, "v40_analysis_set_accounting.csv"), len(acc), "rows")
print(out[["score_id", "n_genes", "depth_weighted_diff", "ci_low", "ci_high", "wls_epithelial_beta", "wls_all_six_modules_beta", "spearman_rho_epithelial"]].to_string(index=False))



