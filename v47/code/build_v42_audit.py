# -*- coding: utf-8 -*-
"""Assemble the v42 nine-gene audit table with explicit criterion (i)-(iii) verdicts."""
import os
import numpy as np
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
ST = os.path.join(BASE, "08_manuscript", "v42_high_density", "source_tables")

old = pd.read_csv(os.path.join(ST, "v41_nine_gene_audit.csv")).set_index("gene")
bulk = pd.read_csv(os.path.join(ST, "v42_bulk_platform_loo_9genes.csv")).set_index("gene")
adc = pd.read_csv(os.path.join(ST, "v42_bulk_adc_9genes.csv")).set_index("gene")
sp = pd.read_csv(os.path.join(ST, "v42_independent_spatial_restricted_9genes.csv")).set_index("gene")
genes = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]

crit_i = {"GSK3B": "Pass", "ARPC1B": "Fail", "PIK3CA": "Pass", "ITGB1": "Fail", "SLC38A7": "Fail",
          "ARPC5": "Pass", "PARD6B": "Fail", "CTNNB1": "Pass", "DHODH": "Fail"}
crit_ii = {"GSK3B": "Pass (nominal)", "ARPC1B": "Fail", "PIK3CA": "Fail", "ITGB1": "Fail", "SLC38A7": "Fail",
           "ARPC5": "Pass (nominal)", "PARD6B": "Not testable", "CTNNB1": "Fail", "DHODH": "Fail"}
crit_iii = {"GSK3B": "Fail", "ARPC1B": "Fail", "PIK3CA": "Fail", "ITGB1": "Fail", "SLC38A7": "Fail",
            "ARPC5": "Fail", "PARD6B": "Pass", "CTNNB1": "Fail", "DHODH": "Fail"}
verdict = {
 "GSK3B": "Passes (i) and (ii, nominal ADC); survival null and full-section positive spatial signal does not persist in restricted deciles 2-8 (harmonic -0.052, OLS P=0.34), so (iii) fails; protein not assessed; not validated.",
 "ARPC1B": "Fails (i) because GSE6473 is directionally opposite despite platform/LOO significance; fails ADC extension (P=0.099), adjusted GSE44001 DFS (P=0.156) and malignant-spot criterion; not validated.",
 "PIK3CA": "Passes (i) narrowly (platform P=0.028; LOO max 0.030) but fails ADC extension (P=0.073), survival and robust spatial; not validated.",
 "ITGB1": "Fails (i) (GPL6244 added as fourth cohort, P=0.118; LOO max 0.076), ADC extension (P=0.132) and external DFS/spatial; TCGA-CSCC OS association only; not validated.",
 "SLC38A7": "Fails (i) (LOO max P=0.170), ADC extension (P=0.563), external DFS and spatial; TCGA-CSCC OS nominal only; not validated.",
 "ARPC5": "Passes (i) and (ii, nominal ADC); no survival association and spatial evidence is scheme-dependent (full-section WLS negative), so (iii) fails; not validated.",
 "PARD6B": "Fails (i) (k=2; GPL6244 sensitivity P=0.216 with direction reversal); (ii) not testable (no probe in discovery ADC cohorts); meets (iii) (GSE44001 adjusted DFS and restricted spatial positive); non-validated hypothesis.",
 "CTNNB1": "Passes (i); fails ADC, survival and spatial; not validated.",
 "DHODH": "Fails (i) narrowly (LOO max P=0.051), ADC and spatial; not validated.",
}
rows = []
for g in genes:
    o = old.loc[g]; b = bulk.loc[g]; a = adc.loc[g]; s = sp.loc[g]
    rows.append({
        "gene": g,
        "bulk_direction": o["bulk_direction"],
        "bulk_log2FC": o["bulk_log2FC"], "bulk_P": o["bulk_P"], "bulk_q110": o["bulk_q110"],
        "bulk_I2": o["bulk_I2"], "bulk_k": o["bulk_k"],
        "bulk_platform_mode": b["sensitivity_mode"],
        "bulk_platform_logFC": b["sensitivity_logFC"], "bulk_platform_P": b["sensitivity_P"], "bulk_platform_I2": b["sensitivity_I2"],
        "bulk_platform_direction_concordant": b["direction_concordant_sensitivity"],
        "loo_P_min": b["loo_P_min"], "loo_P_max": b["loo_P_max"],
        "adc_discovery_k": a["discovery_k"], "adc_discovery_logFC": a["discovery_logFC"], "adc_discovery_P": a["discovery_P"],
        "adc_extended_k": a["extended_k"], "adc_extended_logFC": a["extended_logFC"], "adc_extended_P": a["extended_P"],
        "adc_extended_I2": a["extended_I2"],
        "tcga_cnv_rho": o["tcga_cnv_rho"], "tcga_promoter_methylation_rho": o["tcga_promoter_methylation_rho"],
        "top_negative_mirna_id": o["top_negative_mirna_id"], "top_negative_mirna_rho": o["top_negative_mirna_rho"],
        "top_negative_mirna_fdr": o["top_negative_mirna_fdr"],
        "tme_macrophage_rho": o["tme_macrophage_rho"], "tme_CAF_rho": o["tme_CAF_rho"],
        "tme_endothelial_rho": o["tme_endothelial_rho"], "tme_Tcell_rho": o["tme_Tcell_rho"],
        "tcga_4block_R2": o["tcga_4block_R2"], "tcga_4block_adj_R2": o["tcga_4block_adj_R2"],
        "tcga_cscc_OS_HR": o["tcga_cscc_OS_HR"], "tcga_cscc_OS_P": o["tcga_cscc_OS_P"],
        "tcga_adc_OS_HR": o["tcga_adc_OS_HR"], "tcga_adc_OS_P": o["tcga_adc_OS_P"],
        "gse44001_DFS_HR_uni": o["gse44001_DFS_HR_uni"], "gse44001_DFS_P_uni": o["gse44001_DFS_P_uni"],
        "gse44001_DFS_HR_adj": o["gse44001_DFS_HR_adj"], "gse44001_DFS_P_adj": o["gse44001_DFS_P_adj"],
        "ind_spatial_depth_weighted_diff": o["ind_spatial_depth_weighted_diff"],
        "ind_spatial_ci_low": o["ind_spatial_ci_low"], "ind_spatial_ci_high": o["ind_spatial_ci_high"],
        "ind_spatial_full_slice_wls_epithelial_beta": o["ind_spatial_full_slice_wls_epithelial_beta"],
        "ind_spatial_full_slice_wls_P": o["ind_spatial_full_slice_wls_P"],
        "ind_spatial_restricted_harmonic": s["restricted_decile_harmonic"],
        "ind_spatial_restricted_ci_low": s["restricted_ci_low"], "ind_spatial_restricted_ci_high": s["restricted_ci_high"],
        "ind_spatial_restricted_ols_beta": s["restricted_ols_depth_decile_fe_beta"], "ind_spatial_restricted_ols_P": s["restricted_ols_p"],
        "criterion_i": crit_i[g], "criterion_ii": crit_ii[g], "criterion_iii": crit_iii[g],
        "criterion_iv": "Not testable with public data",
        "overall": "Not validated" if g != "PARD6B" else "Not validated (hypothesis only)",
        "verdict": verdict[g],
    })
out = pd.DataFrame(rows)
out.to_csv(os.path.join(ST, "v42_nine_gene_audit.csv"), index=False)
print(out[["gene", "criterion_i", "criterion_ii", "criterion_iii", "overall"]].to_string(index=False))
print("saved", len(out), "genes")