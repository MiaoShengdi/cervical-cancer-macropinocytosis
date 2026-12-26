# -*- coding: utf-8 -*-
"""v41 key numerical fixes requested by the v40->v41 revision guide."""
import os, json, math
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V8 = os.path.join(BASE, "optimization_v8_public_validation")
IND = os.path.join(V8, "results", "spatial_independent_validation")
V40 = os.path.join(BASE, "08_manuscript", "v40_high_density")
V41 = os.path.join(BASE, "08_manuscript", "v41_high_density")
ST = os.path.join(V41, "source_tables")
os.makedirs(ST, exist_ok=True)

# ------------------------------------------------------------------
# 1. Weighting-scheme ranges for 3 candidates + MPscore (Table S2)
# ------------------------------------------------------------------
s2_path = os.path.join(IND, "ind_depth_overlap_weighting.csv")
# Build from Table S2 values already in workbook for consistency; also check source file.
import openpyxl
wb40 = openpyxl.load_workbook(os.path.join(V40, "Supplementary_Tables_v40.xlsx"), data_only=True, read_only=True)
rows = list(wb40["S2_Depth"].iter_rows(values_only=True))
hdr = rows[0]
recs = [dict(zip(hdr, r)) for r in rows[1:] if r[0] in ("overlap_weighting", "nCount_decile_permutation", "common_window_5k_15k")]
recs = [r for r in recs if r["feature"] in ("ITGB1_z", "ARPC1B_z", "ACTR2_z", "MPscore_z")]
by_feat = {}
for r in recs:
    f = r["feature"].replace("_z", "")
    by_feat.setdefault(f, {})[r["analysis"]] = r
range_rows = []
for f in ["ITGB1", "ARPC1B", "ACTR2", "MPscore"]:
    d = by_feat[f]
    unw = float(d["overlap_weighting"]["unweighted_diff"])
    dep = float(d["overlap_weighting"]["weighted_diff"])
    win_r = d["common_window_5k_15k"]
    win = float(win_r["diff"])
    perm = float(d["nCount_decile_permutation"]["stratified_diff"])
    vals = [unw, dep, win, perm]
    range_rows.append(dict(
        feature=f,
        unweighted=round(unw, 4), depth_weighted=round(dep, 4),
        common_window_5k_15k=round(win, 4), nCount_decile_permutation=round(perm, 4),
        min=round(min(vals), 4), max=round(max(vals), 4),
        range_text="%.3f to %.3f" % (min(vals), max(vals)) if f != "MPscore" else "%.3f to %.3f" % (min(vals), max(vals)),
        n_mal_common=int(win_r["n_malignant"]), n_nor_common=int(win_r["n_normal"]),
        common_window_perm_p=float(win_r["perm_p"]),
    ))
pd.DataFrame(range_rows).to_csv(os.path.join(ST, "v41_weighting_scheme_ranges.csv"), index=False)
print("weighting ranges:")
print(pd.DataFrame(range_rows)[["feature", "unweighted", "depth_weighted", "common_window_5k_15k", "nCount_decile_permutation", "range_text"]].to_string(index=False))

# ------------------------------------------------------------------
# 2. Epithelial decile distribution, restricted overlap (deciles 2-8)
# ------------------------------------------------------------------
d = pd.read_csv(os.path.join(IND, "ind_spatial_spot_level.csv.gz"))
d["epi_decile"] = pd.qcut(d["module_Epithelial"], 10, labels=False, duplicates="drop")
counts = pd.crosstab(d["epi_decile"], d["SpotType"])
assert len(d) == 7535
assert counts.loc[0, "Malignant"] == 15 and counts.loc[0, "Normal"] == 739
assert counts.loc[9, "Malignant"] == 738 and counts.loc[9, "Normal"] == 16

features = ["MPscore_z", "ITGB1_z", "ARPC1B_z", "ACTR2_z"]
D = d[["nCount", "nFeature", "SpotType", "module_Epithelial", "epi_decile"] + features].copy()
D["is_mal"] = (D["SpotType"] == "Malignant").astype(float)
D["logc"] = np.log1p(D["nCount"].astype(float))
D["logf"] = np.log1p(D["nFeature"].astype(float))

def harmonic_decile(dd, feat, deciles):
    sub = dd[dd.epi_decile.isin(deciles)]
    deltas, ws, ns = [], [], []
    for dec in deciles:
        x = sub[sub.epi_decile == dec]
        m = x.loc[x.is_mal == 1, feat].values
        n = x.loc[x.is_mal == 0, feat].values
        delta = m.mean() - n.mean()
        w = len(m) * len(n) / (len(m) + len(n))
        deltas.append(delta); ws.append(w); ns.append((len(m), len(n), delta, w))
    ws = np.array(ws, float); deltas = np.array(deltas, float)
    return float(np.sum(ws * deltas) / np.sum(ws)), ns

def boot_harmonic(dd, feat, deciles, B=2000, seed=20261225):
    rng = np.random.default_rng(seed)
    strata = []
    for dec in deciles:
        x = dd[dd.epi_decile == dec]
        m = x.loc[x.is_mal == 1, feat].values
        n = x.loc[x.is_mal == 0, feat].values
        strata.append((m, n))
    vals = np.empty(B)
    for b in range(B):
        deltas, ws = [], []
        for m, n in strata:
            sm = rng.choice(m, len(m), replace=True)
            sn = rng.choice(n, len(n), replace=True)
            deltas.append(sm.mean() - sn.mean())
            ws.append(len(sm) * len(sn) / (len(sm) + len(sn)))
        vals[b] = np.sum(np.array(ws) * np.array(deltas)) / np.sum(ws)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def wls_overlap(dd, feat, B=2000, seed=20261225, restricted=False):
    # overlap weights on depth (and depth^2/interaction) within the supplied spot set
    X = dd[["logc", "logf"]].values
    X = (X - X.mean(0)) / X.std(0)
    Xd = np.column_stack([X, X ** 2, X[:, 0] * X[:, 1]])
    # logistic via Newton-Raphson (no sklearn dependency issues)
    y = dd["is_mal"].values.astype(float)
    beta = np.zeros(Xd.shape[1] + 1)
    Xa = np.column_stack([np.ones(len(dd)), Xd])
    for _ in range(100):
        eta = Xa @ beta
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        grad = Xa.T @ (y - p)
        H = Xa.T @ (Xa * W[:, None])
        step = np.linalg.solve(H, grad)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    p = 1 / (1 + np.exp(-(Xa @ beta)))
    w = np.where(y == 1, 1 - p, p)
    idx_m = np.where(y == 1)[0]; idx_n = np.where(y == 0)[0]
    vals = dd[feat].values
    est = np.sum(vals[idx_m] * w[idx_m]) / np.sum(w[idx_m]) - np.sum(vals[idx_n] * w[idx_n]) / np.sum(w[idx_n])
    rng = np.random.default_rng(seed)
    boot = np.empty(B)
    for b in range(B):
        sm = rng.choice(idx_m, len(idx_m), replace=True)
        sn = rng.choice(idx_n, len(idx_n), replace=True)
        boot[b] = np.sum(vals[sm] * w[sm]) / np.sum(w[sm]) - np.sum(vals[sn] * w[sn]) / np.sum(w[sn])
    return float(est), float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))

def ols_hc3(dd, feat, deciles):
    # restricted to decile range; decile fixed effects with lowest decile as reference
    sub = dd[dd.epi_decile.isin(deciles)].copy()
    base_dec = min(deciles)
    dummies = []
    for dec in sorted([x for x in deciles if x != base_dec]):
        dummies.append((sub.epi_decile == dec).astype(float).values)
    X = np.column_stack([np.ones(len(sub)), sub.is_mal.values.astype(float), sub.logc.values, sub.logf.values] + dummies)
    y = sub[feat].values.astype(float)
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta
    n, k = X.shape
    bread = np.linalg.inv(X.T @ X)
    h = np.sum((X @ bread) * X, axis=1)
    adj = resid / np.maximum(1 - h, 1e-8)
    cov = bread @ (X.T @ (X * (adj ** 2)[:, None])) @ bread
    se = np.sqrt(np.diag(cov))
    tval = beta[1] / se[1]
    pval = 2 * stats.t.sf(abs(tval), df=n - k)
    return float(beta[1]), float(se[1]), float(pval), n

epi_rows = []
for dec in range(10):
    sub = D[D.epi_decile == dec]
    m = sub[sub.is_mal == 1]; n = sub[sub.is_mal == 0]
    epi_rows.append(dict(
        epi_decile=dec, n_malignant=int(len(m)), n_normal=int(len(n)),
        within_decile_mp_diff=round(m["MPscore_z"].mean() - n["MPscore_z"].mean(), 4),
        harmonic_weight=round(len(m) * len(n) / (len(m) + len(n)), 2),
    ))
epi_df = pd.DataFrame(epi_rows)
unweighted_decile_mean = float(epi_df.within_decile_mp_diff.mean())
harm_all, strata_all = harmonic_decile(D, "MPscore_z", list(range(10)))
restricted_deciles = list(range(2, 9))
harm_res, strata_res = harmonic_decile(D, "MPscore_z", restricted_deciles)
restricted_unweighted_mean = float(epi_df.loc[epi_df.epi_decile.isin(restricted_deciles), "within_decile_mp_diff"].mean())
ci_res = boot_harmonic(D, "MPscore_z", restricted_deciles, B=2000, seed=20261225)
print("all-decile harmonic:", round(harm_all, 4), "unweighted decile mean:", round(unweighted_decile_mean, 4))
print("restricted deciles 2-8 harmonic:", round(harm_res, 4), "CI", ci_res, "unweighted mean:", round(restricted_unweighted_mean, 4))

summary_rows = []
obs_d = D[D.epi_decile.isin(restricted_deciles)]
for feat in features:
    h_res, _ = harmonic_decile(D, feat, restricted_deciles)
    h_all, _ = harmonic_decile(D, feat, list(range(10)))
    ci = boot_harmonic(D, feat, restricted_deciles, B=2000, seed=20261225)
    ow, owlo, owhi = wls_overlap(obs_d, feat, B=2000, seed=20261225)
    b, se, pval, n_obs = ols_hc3(D, feat, restricted_deciles)
    b_all, se_all, p_all, n_all = ols_hc3(D, feat, list(range(10)))
    summary_rows.append(dict(
        feature=feat, primary_model="restricted_overlap_deciles_2_8_harmonic",
        restricted_decile_harmonic=round(h_res, 4), restricted_ci_low=round(ci[0], 4), restricted_ci_high=round(ci[1], 4),
        restricted_unweighted_decile_mean=round(restricted_unweighted_mean, 4),
        all_decile_harmonic=round(h_all, 4), unweighted_decile_mean_all10=round(unweighted_decile_mean, 4),
        restricted_ols_depth_decile_fe_beta=round(b, 4), restricted_ols_se=round(se, 4), restricted_ols_p=float(pval), restricted_n=n_obs,
        all_spot_ols_depth_decile_fe_beta=round(b_all, 4), all_spot_ols_se=round(se_all, 4), all_spot_ols_p=float(p_all), all_spot_n=n_all,
        restricted_depth_overlap_beta=round(ow, 4), restricted_depth_overlap_ci_low=round(owlo, 4), restricted_depth_overlap_ci_high=round(owhi, 4),
        n_malignant_restricted=int(obs_d.is_mal.sum()), n_normal_restricted=int((1 - obs_d.is_mal).sum()),
    ))
summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv(os.path.join(ST, "v41_epithelial_restricted_overlap.csv"), index=False)
epi_df.to_csv(os.path.join(ST, "v41_epithelial_decile_distribution.csv"), index=False)
print(summary_df[["feature", "restricted_decile_harmonic", "restricted_ci_low", "restricted_ci_high", "unweighted_decile_mean_all10", "all_decile_harmonic", "restricted_ols_depth_decile_fe_beta", "restricted_ols_se", "restricted_ols_p", "restricted_depth_overlap_beta"]].to_string(index=False))

# Sanity check all-spot OLS values against Table S6H
assert abs(summary_rows[1]["all_spot_ols_depth_decile_fe_beta"] - (-0.1235)) < 0.002, summary_rows[1]
assert abs(summary_rows[0]["all_spot_ols_depth_decile_fe_beta"] - 0.2615) < 0.002, summary_rows[0]

# ------------------------------------------------------------------
# 3. Platform sensitivity meta-analysis (replacement, not addition)
# ------------------------------------------------------------------
wb = wb40["S7_Meta_Sensitivity"]
s7rows = list(wb.iter_rows(values_only=True))
# parse section B header index
b_start = next(i for i, r in enumerate(s7rows) if isinstance(r[0], str) and r[0].startswith("B. Per-cohort"))
b_hdr = s7rows[b_start + 1]
coh = [dict(zip(b_hdr, r)) for r in s7rows[b_start + 2:] if r[0] and str(r[0]).startswith("GSE")]

def dl_meta(estimates, ses):
    y = np.asarray(estimates, float); se = np.asarray(ses, float)
    w = 1 / se ** 2
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = np.sum(w * (y - mu_fe) ** 2)
    df = len(y) - 1
    if df <= 0:
        return mu_fe, 1 / np.sqrt(w[0]), 1.0, 0.0
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C)
    wr = 1 / (se ** 2 + tau2)
    mu = np.sum(wr * y) / np.sum(wr)
    se_mu = np.sqrt(1 / np.sum(wr))
    p = 2 * stats.norm.sf(abs(mu / se_mu))
    I2 = max(0.0, (Q - df) / Q * 100) if Q > 0 else 0.0
    return float(mu), float(se_mu), float(p), float(I2)

# Filter rows
sel = {}
for r in coh:
    sel.setdefault(r["Gene"], []).append(r)
platform_rows = []
meta_summary = []
for gene in ["ITGB1", "ARPC1B", "ACTR2"]:
    rr = sel[gene]
    # primary CSCC
    primary = [r for r in rr if r["Histology"] == "CSCC" and "primary" in r["Platform / note"] and r["log2FC"] != "—"]
    prim_est = [float(r["log2FC"]) for r in primary]; prim_se = [float(r["SE"]) for r in primary]
    mu, se, p, i2 = dl_meta(prim_est, prim_se)
    meta_summary.append(dict(analysis="primary_CSCC", gene=gene, k=len(primary), cohorts=";".join(r["Cohort"] for r in primary),
                             sample_sizes=";".join("%s %s/%s" % (r["Cohort"], r["n tumour"], r["n normal"]) for r in primary),
                             meta_log2FC=mu, SE=se, P=p, I2=i2))
    # replacement: for gene where GPL201 present, replace GSE39001 GPL201 by GPL6244; ITGB1 has no GPL201, so add GPL6244 (legal)
    gpl = [r for r in rr if "GPL6244" in r["Platform / note"] and r["log2FC"] != "—"]
    others = [r for r in primary if r["Cohort"] != "GSE39001"]
    if gene == "ITGB1":
        combo = primary + gpl  # addition; no GPL201 for ITGB1
        label = "platform_sensitivity_GPL6244_replacement_for_ITGB1_no_GPL201"
    else:
        combo = others + gpl
        label = "platform_sensitivity_GPL6244_replacement"
    est = [float(r["log2FC"]) for r in combo]; ses = [float(r["SE"]) for r in combo]
    mu2, se2, p2, i22 = dl_meta(est, ses)
    meta_summary.append(dict(analysis=label, gene=gene, k=len(combo), cohorts=";".join(r["Cohort"] + (" (GPL6244)" if "GPL6244" in r["Platform / note"] else "") for r in combo),
                             sample_sizes=";".join("%s %s/%s" % (r["Cohort"], r["n tumour"], r["n normal"]) for r in combo),
                             meta_log2FC=mu2, SE=se2, P=p2, I2=i22))
    for r in combo:
        platform_rows.append(dict(gene=gene, analysis="platform_sensitivity", cohort=r["Cohort"], platform_note=r["Platform / note"],
                                  log2FC=float(r["log2FC"]), SE=float(r["SE"]), P=float(r["P"]), adj_P=float(r["adj.P"]),
                                  n_tumour=int(r["n tumour"]), n_normal=int(r["n normal"])))
    # leave-one-out primary
    for i, r in enumerate(primary):
        y = [float(x["log2FC"]) for j, x in enumerate(primary) if j != i]
        s = [float(x["SE"]) for j, x in enumerate(primary) if j != i]
        if len(y) >= 2:
            mu3, se3, p3, i23 = dl_meta(y, s)
            meta_summary.append(dict(analysis="leave_one_out_primary", gene=gene, k=len(y),
                                     cohorts=";".join(x["Cohort"] for j, x in enumerate(primary) if j != i),
                                     sample_sizes="", meta_log2FC=mu3, SE=se3, P=p3, I2=i23))
    # full primary row
    meta_summary.append(dict(analysis="leave_one_out_primary", gene=gene, k=len(primary), cohorts="none (full primary CSCC)",
                             sample_sizes="", meta_log2FC=mu, SE=se, P=p, I2=i2))

ms_df = pd.DataFrame(meta_summary)
ms_df.to_csv(os.path.join(ST, "v41_platform_sensitivity_loo_recomputed.csv"), index=False)
pd.DataFrame(platform_rows).to_csv(os.path.join(ST, "v41_platform_sensitivity_cohorts.csv"), index=False)
print("\nMeta recomputation:")
print(ms_df[["analysis", "gene", "k", "meta_log2FC", "SE", "P", "I2"]].to_string(index=False))
rep = ms_df[ms_df.analysis.str.startswith("platform_sensitivity")]
print("\nReplacement summary:")
print(rep[["gene", "k", "cohorts", "sample_sizes", "meta_log2FC", "SE", "P", "I2"]].to_string(index=False))
loo = ms_df[ms_df.analysis == "leave_one_out_primary"]
print("\nLOO ARPC1B:")
print(loo[loo.gene == "ARPC1B"][["cohorts", "meta_log2FC", "P", "I2"]].to_string(index=False))

# ------------------------------------------------------------------
# 4. Multiplicity raw-significant tests across 27 matched-control family
# ------------------------------------------------------------------
sig_rows = []
for sheet, test_type in [("S16_Independent_Niche_Matched", "NNLS compartment"), ("S18_MarkerModule_Matched", "marker-module")]:
    ws = wb40[sheet]
    rows = list(ws.iter_rows(values_only=True))
    hd = rows[0]
    for r in rows[1:]:
        if not r or not r[0]:
            continue
        dd = dict(zip(hd, r))
        if dd["empirical_p_two_sided"] is not None and float(dd["empirical_p_two_sided"]) < 0.05:
            sig_rows.append(dict(test_type=test_type, candidate=dd["candidate"],
                                 target=dd.get("neighbor_type", dd.get("module")),
                                 observed_diff=dd["observed_diff"], raw_two_sided_p=dd["empirical_p_two_sided"],
                                 bh_q_27=dd["bh_q_across_27_matched_controls"],
                                 control_q025=dd["control_q025"], control_q975=dd["control_q975"]))
sig_df = pd.DataFrame(sig_rows).sort_values("raw_two_sided_p")
sig_df.to_csv(os.path.join(ST, "v41_five_raw_significant_matched_tests.csv"), index=False)
print("\nRaw-significant matched-control tests (27-test family):")
print(sig_df.to_string(index=False))

# ------------------------------------------------------------------
# 5. MPscore position in all-gene distribution and random-set z
# ------------------------------------------------------------------
allg = pd.read_csv(os.path.join(ST, "v41_ind_all_gene_malignant_normal_summary.csv"))
allg = allg[np.isfinite(allg.standardized_diff)]
# expressed background: detection_all > 5%
allg["expressed_gt5pct"] = allg.detection_all > 0.05
# MPscore: z-scored 99-gene mean, unweighted diff 0.560, overall SD across spots = 1 by construction
mp_unw = 0.5599577737284167
mp_weighted = 0.2698318332718736
for bg_name, bg in [("all_55099_genes", allg), ("expressed_gt5pct", allg[allg.expressed_gt5pct])]:
    pct = float((bg.standardized_diff < mp_unw).mean() * 100)
    z_all = (mp_unw - bg.standardized_diff.mean()) / bg.standardized_diff.std(ddof=1)
    print(bg_name, "n=", len(bg), "mean=", round(bg.standardized_diff.mean(), 4), "sd=", round(bg.standardized_diff.std(ddof=1), 4), "MP percentile=", round(pct, 1), "z=", round(z_all, 2))
# random-set null z (weighted diff)
null = pd.read_csv(os.path.join(IND, "ind_random_gene_set_null.csv"))
null_summary = pd.read_csv(os.path.join(IND, "ind_random_gene_set_null_summary.csv"))
expr_null = null[null.null_type.str.contains("expression")]["weighted_diff"].values
unm_null = null[null.null_type.str.contains("unmatched")]["weighted_diff"].values
def zobs(obs, arr): return (obs - arr.mean()) / arr.std(ddof=1)
z_expr = zobs(mp_weighted, expr_null); z_unm = zobs(mp_weighted, unm_null)
# rank-based empirical p with +1 correction
p_expr = (np.sum(expr_null >= mp_weighted) + 1) / (len(expr_null) + 1)
p_unm = (np.sum(unm_null >= mp_weighted) + 1) / (len(unm_null) + 1)
print("random null weighted MP z vs expr-matched:", round(z_expr, 2), "P", p_expr, "| unmatched z", round(z_unm, 2), "P", p_unm)

# per-gene weighted diff is unavailable for all genes; report unweighted standardized diff percentile as descriptive.
mp_stats = pd.DataFrame([
    dict(metric="unweighted_standardized_diff_mp", value=mp_unw,
         percentile_all_genes=round(float((allg.standardized_diff < mp_unw).mean() * 100), 2),
         z_all_genes=round(float((mp_unw - allg.standardized_diff.mean()) / allg.standardized_diff.std(ddof=1)), 3),
         n_all_genes=len(allg),
         percentile_expressed=round(float((allg.loc[allg.expressed_gt5pct, "standardized_diff"] < mp_unw).mean() * 100), 2),
         z_expressed=round(float((mp_unw - allg.loc[allg.expressed_gt5pct, "standardized_diff"].mean()) / allg.loc[allg.expressed_gt5pct, "standardized_diff"].std(ddof=1)), 3),
         n_expressed=int(allg.expressed_gt5pct.sum())),
    dict(metric="depth_weighted_diff_mp_vs_expression_matched_random96", value=mp_weighted,
         percentile_all_genes=np.nan, z_all_genes=np.nan, n_all_genes=np.nan,
         percentile_expressed=np.nan, z_expressed=np.nan, n_expressed=np.nan,
         random_set_mean=float(expr_null.mean()), random_set_sd=float(expr_null.std(ddof=1)),
         random_set_z=float(z_expr), random_set_empirical_p=float(p_expr), null_sets=len(expr_null)),
    dict(metric="depth_weighted_diff_mp_vs_unmatched_random96", value=mp_weighted,
         percentile_all_genes=np.nan, z_all_genes=np.nan, n_all_genes=np.nan,
         percentile_expressed=np.nan, z_expressed=np.nan, n_expressed=np.nan,
         random_set_mean=float(unm_null.mean()), random_set_sd=float(unm_null.std(ddof=1)),
         random_set_z=float(z_unm), random_set_empirical_p=float(p_unm), null_sets=len(unm_null)),
])
mp_stats.to_csv(os.path.join(ST, "v41_mp_distribution_stats.csv"), index=False)

# SpotType depth table
depth = d.groupby("SpotType")[["nCount", "nFeature"]].agg(["count", "mean", "median", "std", "min", "max"]).reset_index()
# flatten columns
depth.columns = ["_".join([str(x) for x in col if x != ""]) for col in depth.columns.values]
depth.to_csv(os.path.join(ST, "v41_spottype_depth_summary.csv"), index=False)
print(depth.to_string(index=False))
print("\nWrote v41 key fix tables to", ST)