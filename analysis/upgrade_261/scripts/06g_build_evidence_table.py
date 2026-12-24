# 06g_build_evidence_table.py
import os
import pandas as pd
import numpy as np

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
outdir = os.path.join(root, "06_integration", "tables")
os.makedirs(outdir, exist_ok=True)
rows = []

def add(**kw):
    base = {k: "" for k in ["layer", "subtype", "target", "from_node", "to_node", "evidence_type",
                            "metric", "value", "statistic", "fdr_or_p", "source_file", "notes"]}
    base.update(kw)
    rows.append(base)

# ---------------- 1. Bulk ----------------
bs = pd.read_csv(os.path.join(root, "01_bulk_reference/results/bulk_reference_style_summary.csv"))
for _, r in bs.iterrows():
    sub = r["subtype"]
    add(layer="01 Bulk reference", subtype=sub, target="cohort-level", from_node="Normal", to_node="Tumor",
        evidence_type="ComBat + limma merged", metric="samples; common genes; DEG; MP tested",
        value=f"{int(r['n_samples'])} ({int(r['n_tumor'])}T/{int(r['n_normal'])}N)",
        statistic=f"{int(r['n_common_genes'])} genes; {int(r['n_DEG'])} DEG; {int(r['n_110MP_tested'])}/110 MP",
        source_file="01_bulk_reference/results/bulk_reference_style_summary.csv",
        notes=f"cohorts={r['cohorts']}; up={int(r['n_DEG_up'])}; down={int(r['n_DEG_down'])}; MP direction concordance with old meta={r['direction_concordance_with_meta']}")
for sub, fn in [("CSCC", "CSCC_110MP_vs_meta.csv"), ("ADC", "ADC_110MP_vs_meta.csv")]:
    d = pd.read_csv(os.path.join(root, "01_bulk_reference/results", fn))
    for tg in ["ARPC1B", "ITGB1", "ACTR2"]:
        x = d[d["gene"] == tg]
        if len(x):
            x = x.iloc[0]
            add(layer="01 Bulk reference", subtype=sub, target=tg, from_node="Normal", to_node="Tumor",
                evidence_type="merged limma (ComBat)", metric="logFC (merged); merged adj.P; old meta FDR",
                value=round(float(x["logFC"]), 4), statistic=round(float(x["meta_logFC"]), 4),
                fdr_or_p=f"merged adj.P={x['adj.P.Val']:.3g}; meta FDR={x['FDR_meta']:.3g}",
                source_file=f"01_bulk_reference/results/{fn}", notes="covered by 5,562-gene merged background")
        else:
            add(layer="01 Bulk reference", subtype=sub, target=tg, from_node="Normal", to_node="Tumor",
                evidence_type="merged limma (ComBat)", metric="not covered", value="NA",
                statistic="NA", fdr_or_p="NA",
                source_file=f"01_bulk_reference/results/{fn}",
                notes="absent from merged 5,562-gene background = not testable here, NOT negative")

# ---------------- 2. Upstream candidates ----------------
up = pd.read_csv(os.path.join(root, "03_upstream_regulation/tables/upstream_candidates.csv"))
for tg in ["ITGB1", "ARPC1B", "ACTR2"]:
    x = up[(up["target"] == tg) & (up["consistent_sign"] == True) & (up["n_support"] >= 2)].copy()
    x["cat_rank"] = (x["category"] == "TF").astype(int)
    x = x.sort_values(["n_support", "cat_rank", "rho_TCGA"], ascending=[False, True, False])
    x = x.drop_duplicates("gene").head(12)
    for _, r in x.iterrows():
        add(layer="03 Upstream candidate", subtype=r["subtype"], target=tg, from_node=r["gene"], to_node=tg,
            evidence_type="correlation + DoRothEA" + ("; direct TF" if bool(r["direct_DoRothEA"]) else ""),
            metric=r["category"], value=round(float(r["rho_TCGA"]), 3),
            statistic=round(float(r["rho_scTAM"]), 3),
            fdr_or_p=f"TCGA FDR={float(r['FDR_TCGA']):.2g}; scTAM FDR={float(r['FDR_scTAM']):.2g}",
            source_file="03_upstream_regulation/tables/upstream_candidates.csv",
            notes=f"consistent_sign={r['consistent_sign']}; n_support={int(r['n_support'])}; direct_DoRothEA={bool(r['direct_DoRothEA'])}")

# ---------------- 3. CellChat ----------------
ccdir = os.path.join(root, "03_upstream_regulation/cellchat")
for ds in ["SCC", "ADC"]:
    for grp in ["Treat", "Control"]:
        f = os.path.join(ccdir, f"cellchat_{ds}_{grp}_to_macrophage_LR.csv")
        if not os.path.exists(f):
            continue
        d = pd.read_csv(f)
        it = d[d["receptor"].fillna("").str.contains("ITGB1")].sort_values("prob", ascending=False)
        for _, r in it.head(12).iterrows():
            add(layer="03 CellChat", subtype=("CSCC" if ds == "SCC" else "ADC"), target="ITGB1",
                from_node=f"{r['source']} : {r['ligand']}", to_node=f"macrophages : {r['receptor']}",
                evidence_type="ligand-receptor communication (CellChat)", metric=r["pathway_name"],
                value=round(float(r["prob"]), 5), statistic=f"p={r['pval']}",
                source_file=f"03_upstream_regulation/cellchat/cellchat_{ds}_{grp}_to_macrophage_LR.csv",
                notes=f"group={grp}; interaction={r['interaction_name']}; non-macrophage cell types sampled to <=700 for CellChat")
        add(layer="03 CellChat", subtype=("CSCC" if ds == "SCC" else "ADC"), target="ITGB1",
            from_node=f"all sources ({grp})", to_node="macrophages",
            evidence_type="CellChat summary", metric="ITGB1-receptor LR rows; total macrophage LR rows",
            value=int(len(it)), statistic=int(len(d)),
            source_file=f"03_upstream_regulation/cellchat/cellchat_{ds}_{grp}_to_macrophage_LR.csv",
            notes=f"group={grp}; sum_prob_ITGB1={it['prob'].sum():.4f}")

# ---------------- 4. Virtual perturbation ----------------
pdir = os.path.join(root, "02_virtual_perturbation/results")
for ds, tg in [("SCC", "ITGB1"), ("ADC", "ARPC1B"), ("ADC", "ACTR2"), ("ADC", "ITGB1")]:
    for mode in ["KO", "OE"]:
        f = os.path.join(pdir, f"{ds}_main5000_{tg}_{mode}_summary.csv")
        if not os.path.exists(f):
            continue
        s = pd.read_csv(f).iloc[0]
        add(layer="02 Virtual perturbation (main5000)", subtype=("CSCC" if ds == "SCC" else "ADC"), target=tg,
            from_node=f"virtual {mode} of {tg}", to_node="macrophage transcriptional network",
            evidence_type="scTenifoldKnk/OE (in silico)", metric="n_sig (p.adj<0.05); n_genes; target Z",
            value=int(s["n_sig_padj05_excluding_target"]), statistic=float(s["target_Z"]),
            fdr_or_p=f"target_p.adj={s['target_p.adj']}",
            source_file=f"02_virtual_perturbation/results/{ds}_main5000_{tg}_{mode}_summary.csv",
            notes=f"n_genes_tested={int(s['n_genes_tested'])}; top={s['top_sig_gene']} (Z={s['top_sig_Z']:.2f}); elapsed={s['elapsed_sec']:.1f}s")
sens = os.path.join(root, "02_virtual_perturbation/tables/sensitivity_compare_main5000_vs_sens3000.csv")
if os.path.exists(sens):
    sd = pd.read_csv(sens)
    for _, r in sd.iterrows():
        add(layer="02 Sensitivity (3000-HVG)", subtype=("CSCC" if r["subtype"] == "SCC" else "ADC"), target=r["target"],
            from_node=f"virtual {r['mode']}", to_node="macrophage network",
            evidence_type="main5000 vs sens3000", metric="n_sig main; n_sig sens; Jaccard",
            value=int(r["n_sig_main"]), statistic=int(r["n_sig_sens"]),
            fdr_or_p=f"Jaccard={r['jaccard']:.3f}",
            source_file="02_virtual_perturbation/tables/sensitivity_compare_main5000_vs_sens3000.csv",
            notes=f"distance_spearman={r['distance_spearman']:.3f}; top50_overlap={int(r['top50_overlap'])}/50; top_sens={r['top_sig_sens']}")

# ---------------- 5. Downstream ----------------
rdir = os.path.join(root, "04_downstream_chain/results")
for ds, tg in [("SCC", "ITGB1"), ("ADC", "ARPC1B"), ("ADC", "ACTR2"), ("ADC", "ITGB1")]:
    pref = f"{ds}_{tg}" if ds == "SCC" else f"{ds}_{tg}"
    f = os.path.join(rdir, f"{'SCC' if ds == 'SCC' else 'ADC'}_{tg}_module_summary.csv")
    f = os.path.join(rdir, f"scTAM_{ds}_{tg}_module_summary.csv")
    if os.path.exists(f):
        s = pd.read_csv(f)
        for _, r in s.iterrows():
            add(layer="04 scTAM downstream", subtype=("CSCC" if ds == "SCC" else "ADC"), target=tg,
                from_node=tg, to_node=r["module"], evidence_type="module score Treat vs Control (Wilcoxon)",
                metric="median Treat; median Control", value=round(float(r["median_Treat"]), 3),
                statistic=round(float(r["median_Control"]), 3), fdr_or_p=f"Wilcox P={r['wilcox_P']:.2g}",
                source_file=f"04_downstream_chain/results/scTAM_{ds}_{tg}_module_summary.csv",
                notes=f"n_genes={int(r['n_genes'])}; spearman_target={r['spearman_target']:.3f}; spearman_MPscore={r['spearman_MPscore']:.3f}")
    f = os.path.join(rdir, f"TCGA_{ds}_{tg}_module_cox.csv")
    if os.path.exists(f):
        c = pd.read_csv(f)
        for _, r in c[c["score"].isin(["target_expr", "module_pos", "module_neg"])].iterrows():
            add(layer="04 TCGA Cox", subtype=("CSCC" if ds == "SCC" else "ADC"), target=tg,
                from_node=r["score"], to_node=r["endpoint"], evidence_type="univariate Cox per SD",
                metric="HR per SD", value=round(float(r["HR_per_SD"]), 3),
                statistic=f"{r['CI_low']:.3f}-{r['CI_high']:.3f}", fdr_or_p=f"P={r['P']:.3g}; FDR={r['FDR']:.3g}",
                source_file=f"04_downstream_chain/results/TCGA_{ds}_{tg}_module_cox.csv",
                notes=f"n={int(r['n'])}; events={int(r['events'])}")
    f = os.path.join(rdir, f"TCGA_{ds}_{tg}_mediation.csv")
    if os.path.exists(f):
        m = pd.read_csv(f)
        for _, r in m.iterrows():
            add(layer="04 Mediation (exploratory)", subtype=("CSCC" if ds == "SCC" else "ADC"), target=tg,
                from_node=tg, to_node=r["endpoint"], evidence_type="product-of-coefficients bootstrap (500)",
                metric=r["module"], value=round(float(r["prop_mediated"]), 3),
                statistic=f"{r['boot_CI_low']:.3f} to {r['boot_CI_high']:.3f}", fdr_or_p=f"boot P={r['boot_P']:.3g}",
                source_file=f"04_downstream_chain/results/TCGA_{ds}_{tg}_mediation.csv",
                notes=f"total={r['total_effect']:.3f}; a={r['a_target_to_module']:.3f}; b={r['b_module_to_surv']:.3f}; indirect={r['indirect_effect']:.3f}; n={int(r['n'])}; events={int(r['events'])}")
    f = os.path.join(rdir, f"TCGA_{ds}_{tg}_module_immune_cor.csv")
    if os.path.exists(f):
        ic = pd.read_csv(f)
        ic = ic[(ic["score"] == "module_pos") & (ic["immune_score"] != "MP_Score")].sort_values("P").head(5)
        for _, r in ic.iterrows():
            add(layer="04 TCGA immune link", subtype=("CSCC" if ds == "SCC" else "ADC"), target=tg,
                from_node="module_pos", to_node=r["immune_score"], evidence_type="Spearman correlation with ssGSEA score",
                metric="Spearman rho", value=round(float(r["spearman_rho"]), 3), statistic="",
                fdr_or_p=f"P={r['P']:.3g}; FDR={r['FDR']:.3g}",
                source_file=f"04_downstream_chain/results/TCGA_{ds}_{tg}_module_immune_cor.csv",
                notes=f"n={int(r['n'])}")

# ---------------- 6. DrugReflector ----------------
tdir = os.path.join(root, "05_drugreflector/tables")
for sig, sub, desc in [
    ("CSCC_meta_Tumor_vs_Normal", "CSCC", "CSCC meta v-score, Tumor vs Normal"),
    ("ADC_meta_Tumor_vs_Normal", "ADC", "ADC meta v-score, Tumor vs Normal"),
    ("ADC_GSE145372_Tumor_vs_Normal", "ADC", "ADC GSE145372 v-score, Tumor vs Normal")]:
    f = os.path.join(tdir, f"{sig}_top30.csv")
    if os.path.exists(f):
        d = pd.read_csv(f).head(8)
        for _, r in d.iterrows():
            add(layer="05 DrugReflector (computational)", subtype=sub, target="drug_priority",
                from_node=r["compound"], to_node="disease signature reversal score",
                evidence_type="DrugReflector ensemble (3-fold models, CPU)", metric=desc,
                value=round(float(r["logit"]), 3), statistic=round(float(r["prob"]), 4),
                fdr_or_p=f"rank={int(r['rank'])+1}",
                source_file=f"05_drugreflector/tables/{sig}_top30.csv",
                notes="BRD ID only; no compound-name mapping; score is not a therapeutic efficacy estimate")

out = pd.DataFrame(rows)
out.to_csv(os.path.join(outdir, "edge_evidence_table.csv"), index=False, encoding="utf-8-sig")
print("rows:", len(out))
print(out.groupby("layer").size().to_string())
print(out.head(3).to_string())