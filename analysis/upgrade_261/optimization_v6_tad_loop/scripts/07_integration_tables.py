# -*- coding: utf-8 -*-
"""Copy/assemble v6 key tables into 06_integration/tables and write a compact key-metrics table."""
import os, shutil
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
OUT = os.path.join(BASE, "06_integration", "tables")
os.makedirs(OUT, exist_ok=True)

copies = [
    (os.path.join(BASE, "results", "tad", "tad_summary_metrics.csv"), "TAD_v6_boundary_summary.csv"),
    (os.path.join(BASE, "results", "tad", "tad_insulation_correlation.csv"), "TAD_v6_insulation_correlation.csv"),
    (os.path.join(BASE, "results", "tad", "tad_boundary_overlap.csv"), "TAD_v6_boundary_overlap.csv"),
    (os.path.join(BASE, "results", "tad", "candidate_TSS_TAD_annotation.csv"), "TAD_v6_candidate_TSS_annotation.csv"),
    (os.path.join(BASE, "results", "tad", "tad_boundary_strength_changes.csv"), "TAD_v6_boundary_strength_changes.csv"),
    (os.path.join(BASE, "results", "tad", "tad_boundary_sensitivity.csv"), "TAD_v6_boundary_sensitivity.csv"),
    (os.path.join(BASE, "results", "loops", "TSS_anchor_robust_clusters.csv"), "loop_v6_TSS_robust_clusters.csv"),
    (os.path.join(BASE, "results", "loops", "TSS_anchor_profile_correlation.csv"), "loop_v6_TSS_profile_correlation.csv"),
]
for src, dst in copies:
    shutil.copyfile(src, os.path.join(OUT, dst))

# matrix-wide loop counts raw + depth matched
raw_sum = pd.read_csv(os.path.join(BASE, "results", "loops", "loop_count_summary_40kb.csv"))
raw_sum["analysis"] = "raw_counts"
dm_sum = pd.read_csv(os.path.join(BASE, "results", "loops", "depth_matched_loop_count_summary.csv"))
keep_cols = ["chrom", "library", "analysis", "n_loops", "total_counts", "thinning_fraction", "total_counts_after_thinning"]
dm_sum["total_counts_after_thinning"] = dm_sum.get("total_counts_after_thinning", pd.Series([None] * len(dm_sum)))
raw_sum["total_counts"] = None; raw_sum["thinning_fraction"] = None; raw_sum["total_counts_after_thinning"] = None
counts = pd.concat([raw_sum[keep_cols], dm_sum[keep_cols]], ignore_index=True)
counts.to_csv(os.path.join(OUT, "loop_v6_matrix_loop_counts.csv"), index=False)

raw_ov = pd.read_csv(os.path.join(BASE, "results", "loops", "loop_overlap_40kb.csv")); raw_ov["analysis"] = "raw_counts"
dm_ov = pd.read_csv(os.path.join(BASE, "results", "loops", "depth_matched_loop_overlap.csv")); dm_ov["analysis"] = "depth_matched"
cols = ["chrom", "lib_a", "lib_b", "tol_kb", "n_a", "n_b", "n_matched", "frac_a_matched", "frac_b_matched", "jaccard", "analysis"]
pd.concat([raw_ov[cols], dm_ov[cols]], ignore_index=True).to_csv(os.path.join(OUT, "loop_v6_matrix_loop_overlap.csv"), index=False)

# compact key metrics for manuscript quick reference
summary = pd.read_csv(os.path.join(OUT, "TAD_v6_boundary_summary.csv"))
corr = pd.read_csv(os.path.join(OUT, "TAD_v6_insulation_correlation.csv"))
ov = pd.read_csv(os.path.join(OUT, "TAD_v6_boundary_overlap.csv"))
cl = pd.read_csv(os.path.join(OUT, "loop_v6_TSS_robust_clusters.csv"))
rows = []
for _, r in summary.iterrows():
    rows.append(dict(domain="TAD", metric="n_boundaries", chrom=r.chrom, sample=r.library, value=r.n_boundaries,
                     detail="40 kb bins; w=10 (400 kb); score<-0.3, prominence>=0.2, gap score<-3 excluded"))
for _, r in summary.iterrows():
    rows.append(dict(domain="TAD", metric="median_boundary_strength_log2", chrom=r.chrom, sample=r.library,
                     value=round(r.median_boundary_strength, 3), detail="boundary strength = -log2(insulation/median)"))
for _, r in corr.iterrows():
    if pd.isna(r.get("region", "")) or r.get("region", "") == "":
        rows.append(dict(domain="TAD", metric="insulation_profile_pearson_r", chrom=r.chrom,
                         sample="%s vs %s" % (r.lib_a, r.lib_b), value=round(r.pearson_r, 3),
                         detail="valid bins excluding score<-3 gaps"))
for _, r in ov[ov.tol_kb == 40].iterrows():
    rows.append(dict(domain="TAD", metric="boundary_overlap_jaccard_40kb", chrom=r.chrom,
                     sample="%s vs %s" % (r.lib_a, r.lib_b), value=round(r.jaccard, 3),
                     detail="n_a=%d; n_b=%d; n_matched=%d" % (r.n_a, r.n_b, r.n_matched)))
for _, r in cl.iterrows():
    rows.append(dict(domain="TSS-anchored loop/contact", metric="robust_cluster_contact_ppm",
                     chrom="", sample="%s cluster%d (%s to %s kb)" % (r.gene, r.cluster_id, r.rel_kb_start, r.rel_kb_end),
                     value="Ncepi=%.0f; Carc1=%.0f; Carc2=%.0f" % (r.Ncepi_contact_ppm, r.Carcinoma_1_contact_ppm, r.Carcinoma_2_contact_ppm),
                     detail="fold vs Ncepi: Carc1=%.2f, Carc2=%.2f" % (r.Carcinoma_1_vs_Ncepi_fold, r.Carcinoma_2_vs_Ncepi_fold)))
km = pd.DataFrame(rows)
km.to_csv(os.path.join(OUT, "HiC_v6_TAD_loop_key_metrics.csv"), index=False)
print(km.to_string(index=False))