# -*- coding: utf-8 -*-
"""v42 extension of bulk verification from the focal three to all nine screen-positive genes
(plus ACTR2 as the negative worked example).

Uses the same per-cohort limma outputs and the same DerSimonian-Laird random-effects
meta-analysis as v41 (dl_meta in compute_v41_key_fixes.py). Outputs:
  v42_bulk_platform_loo_9genes.csv
  v42_bulk_adc_9genes.csv
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
RES = os.path.join(BASE, "optimization_v2", "01_bulk_gene_level_meta", "results")
ST = os.path.join(BASE, "08_manuscript", "v42_high_density", "source_tables")
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]
CSCC_FILES = {
    "GSE39001_GPL201": "GSE39001_CSCC_limma.csv",
    "GSE9750": "GSE9750_CSCC_limma.csv",
    "GSE7803": "GSE7803_CSCC_limma.csv",
    "GSE6473": "GSE6473_CSCC_limma.csv",
    "GSE39001_GPL6244": "GSE39001_GPL6244_CSCC_sens_limma.csv",
}
ADC_FILES = {
    "GSE39001": "GSE39001_ADC_limma.csv",
    "GSE6473": "GSE6473_ADC_limma.csv",
    "GSE145372": "GSE145372_ADC_limma.csv",
}


def dl_meta(estimates, ses):
    y = np.asarray(estimates, float)
    se = np.asarray(ses, float)
    if len(y) == 0:
        return [np.nan] * 4
    w = 1 / se ** 2
    mu_fe = np.sum(w * y) / np.sum(w)
    if len(y) == 1:
        return float(mu_fe), float(se[0]), float(2 * stats.norm.sf(abs(mu_fe / se[0]))), 0.0
    Q = np.sum(w * (y - mu_fe) ** 2)
    df = len(y) - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C)
    wr = 1 / (se ** 2 + tau2)
    mu = np.sum(wr * y) / np.sum(wr)
    se_mu = np.sqrt(1 / np.sum(wr))
    p = 2 * stats.norm.sf(abs(mu / se_mu))
    I2 = max(0.0, (Q - df) / Q * 100) if Q > 0 else 0.0
    return float(mu), float(se_mu), float(p), float(I2)


def load_cohorts(fmap):
    out = {}
    for cohort, fn in fmap.items():
        p = os.path.join(RES, fn)
        if not os.path.exists(p):
            continue
        d = pd.read_csv(p)
        d = d.drop_duplicates("gene").set_index("gene")
        out[cohort] = d
    return out


def per_gene(cohorts, gene, order):
    rows = []
    for c in order:
        d = cohorts.get(c)
        if d is None or gene not in d.index:
            continue
        r = d.loc[gene]
        rows.append(dict(cohort=c, logFC=float(r["logFC"]), SE=float(r["SE"]),
                         P=float(r["P"]), adj_P=float(r["adj.P"]),
                         n_tumor=int(r["n_tumor"]), n_normal=int(r["n_normal"])))
    return rows


cscc = load_cohorts(CSCC_FILES)
adc = load_cohorts(ADC_FILES)

CSCC_ORDER = ["GSE39001_GPL201", "GSE9750", "GSE7803", "GSE6473", "GSE39001_GPL6244"]
# sanity: reproduce v41 focal estimates
print("v41 focal sanity check")
for g in ["ITGB1", "ARPC1B", "ACTR2"]:
    prim = per_gene(cscc, g, CSCC_ORDER)
    prim = [r for r in prim if r["cohort"] != "GSE39001_GPL6244"]
    mu, se, p, i2 = dl_meta([r["logFC"] for r in prim], [r["SE"] for r in prim])
    if g == "ITGB1":
        combo = prim + [r for r in per_gene(cscc, g, CSCC_ORDER) if r["cohort"] == "GSE39001_GPL6244"]
    else:
        combo = [r for r in prim if r["cohort"] != "GSE39001_GPL201"] + \
                [r for r in per_gene(cscc, g, CSCC_ORDER) if r["cohort"] == "GSE39001_GPL6244"]
    mu2, se2, p2, i22 = dl_meta([r["logFC"] for r in combo], [r["SE"] for r in combo])
    print(g, "primary k=%d mu=%.4f P=%.4g I2=%.2f | sensitivity k=%d mu=%.4f P=%.4g I2=%.2f" %
          (len(prim), mu, p, i2, len(combo), mu2, p2, i22))

rows = []
for g in GENES:
    prim = [r for r in per_gene(cscc, g, CSCC_ORDER) if r["cohort"] != "GSE39001_GPL6244"]
    gpl201 = [r for r in prim if r["cohort"] == "GSE39001_GPL201"]
    gpl6244 = [r for r in per_gene(cscc, g, CSCC_ORDER) if r["cohort"] == "GSE39001_GPL6244"]
    if gpl201:
        sens = [r for r in prim if r["cohort"] != "GSE39001_GPL201"] + gpl6244
        sens_mode = "GPL6244 replaces GPL201"
    else:
        sens = prim + gpl6244
        sens_mode = "GPL6244 added (no GPL201 probe)"
    mu, se, p, i2 = dl_meta([r["logFC"] for r in prim], [r["SE"] for r in prim])
    mu2, se2, p2, i22 = dl_meta([r["logFC"] for r in sens], [r["SE"] for r in sens])
    dirs_prim = [np.sign(r["logFC"]) for r in prim]
    concord_prim = len(set(dirs_prim)) == 1
    dirs_sens = [np.sign(r["logFC"]) for r in sens]
    concord_sens = len(set(dirs_sens)) == 1
    loo = []
    if len(prim) >= 3:
        for i, r in enumerate(prim):
            y = [x["logFC"] for j, x in enumerate(prim) if j != i]
            s = [x["SE"] for j, x in enumerate(prim) if j != i]
            lm, lse, lp, li2 = dl_meta(y, s)
            loo.append(dict(dropped=r["cohort"], k=len(y), logFC=lm, SE=lse, P=lp, I2=li2))
    loo_p = [x["P"] for x in loo]
    rows.append(dict(
        gene=g,
        primary_k=len(prim),
        primary_cohorts=";".join(r["cohort"] for r in prim),
        primary_per_cohort=";".join("%s:%.3f" % (r["cohort"], r["logFC"]) for r in prim),
        primary_logFC=mu, primary_SE=se, primary_P=p, primary_I2=i2,
        direction_concordant_primary=concord_prim,
        sensitivity_mode=sens_mode,
        sensitivity_k=len(sens),
        sensitivity_cohorts=";".join(r["cohort"] for r in sens),
        sensitivity_per_cohort=";".join("%s:%.3f" % (r["cohort"], r["logFC"]) for r in sens),
        sensitivity_logFC=mu2, sensitivity_SE=se2, sensitivity_P=p2, sensitivity_I2=i22,
        direction_concordant_sensitivity=concord_sens,
        loo_k_min=(min([x["k"] for x in loo]) if loo else 0),
        loo_P_min=(min(loo_p) if loo_p else np.nan),
        loo_P_max=(max(loo_p) if loo_p else np.nan),
        loo_all_P_lt_005=(all(x < 0.05 for x in loo_p) if loo_p else np.nan),
        loo_detail=";".join("drop %s: P=%.3g I2=%.1f" % (x["dropped"], x["P"], x["I2"]) for x in loo),
    ))
bulk = pd.DataFrame(rows)
bulk.to_csv(os.path.join(ST, "v42_bulk_platform_loo_9genes.csv"), index=False)
print("\nCSCC primary/platform/LOO:")
print(bulk[["gene", "primary_k", "primary_logFC", "primary_P", "primary_I2", "direction_concordant_primary",
            "sensitivity_mode", "sensitivity_logFC", "sensitivity_P", "sensitivity_I2",
            "direction_concordant_sensitivity", "loo_P_min", "loo_P_max"]].round(4).to_string(index=False))

# ADC discovery and extended
rows = []
for g in GENES:
    disc = per_gene(adc, g, ["GSE39001", "GSE6473"])
    ext = per_gene(adc, g, ["GSE39001", "GSE6473", "GSE145372"])
    dm, dse, dp, di2 = dl_meta([r["logFC"] for r in disc], [r["SE"] for r in disc])
    em, ese, ep, ei2 = dl_meta([r["logFC"] for r in ext], [r["SE"] for r in ext])
    rows.append(dict(
        gene=g,
        discovery_k=len(disc), discovery_cohorts=";".join(r["cohort"] for r in disc),
        discovery_per_cohort=";".join("%s:%.3f" % (r["cohort"], r["logFC"]) for r in disc),
        discovery_logFC=dm, discovery_SE=dse, discovery_P=dp, discovery_I2=di2,
        discovery_direction_concordant=(len(set(np.sign([r["logFC"] for r in disc]))) == 1 if disc else np.nan),
        extended_k=len(ext), extended_cohorts=";".join(r["cohort"] for r in ext),
        extended_per_cohort=";".join("%s:%.3f" % (r["cohort"], r["logFC"]) for r in ext),
        extended_logFC=em, extended_SE=ese, extended_P=ep, extended_I2=ei2,
        extended_direction_concordant=(len(set(np.sign([r["logFC"] for r in ext]))) == 1 if ext else np.nan),
    ))
adcdf = pd.DataFrame(rows)
adcdf.to_csv(os.path.join(ST, "v42_bulk_adc_9genes.csv"), index=False)
print("\nADC discovery/extended:")
print(adcdf[["gene", "discovery_k", "discovery_logFC", "discovery_P", "extended_k", "extended_logFC", "extended_P", "extended_I2"]].round(4).to_string(index=False))