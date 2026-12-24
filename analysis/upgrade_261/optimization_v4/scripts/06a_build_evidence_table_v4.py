import os, pandas as pd
root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
v3_path = os.path.join(root, "optimization_v3", "06_integration_v3", "tables", "edge_evidence_table_v3.csv")
v4 = os.path.join(root, "optimization_v4")
outdir = os.path.join(v4, "06_integration", "tables"); os.makedirs(outdir, exist_ok=True)
base = pd.read_csv(v3_path)
base["v4_status"] = "retained_v3"; base["v4_note"] = ""
cols = list(base.columns)
rows = []
def add(layer, subtype, target, from_node, to_node, evidence_type, metric, value, statistic, fdr_or_p, source_file, notes, v4_note=""):
    rows.append(dict(layer=layer, subtype=subtype, target=target, from_node=from_node, to_node=to_node,
        evidence_type=evidence_type, metric=metric, value=value, statistic=statistic, fdr_or_p=fdr_or_p,
        source_file=source_file, notes=notes, v2_status="", v2_note="", v3_status="", v3_note="",
        v4_status="added_v4", v4_note=v4_note))

# P0-A TCGA multi-omics
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ITGB1","CNV","ITGB1","CNV association","Spearman rho","0.1969","n=290","P=7.47e-4","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","GISTIC/thresholded/continuous CNV; deep_loss_pct=0","GISTIC thresholded deep_loss=0, use gain/loss")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ITGB1","promoter methylation","ITGB1","Promoter methylation","Spearman rho","-0.4611","n=290","P=2.66e-17","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","18 promoter probes; top probe cg06538549 rho=-0.3397","strongest upstream layer for ITGB1: partial R2 0.1236")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ITGB1","hsa-miR-378a-5p","ITGB1","miRNA negative correlation","Spearman rho","-0.4173","n=301","FDR=2.15e-11","01_tcga_multiomics/tables/table_miRNA_target_cor_full.csv","strongest negative rho; hsa-miR-378c rho=-0.4170 same FDR; hsa-let-7c-5p rho=-0.3258 FDR=6.46e-7","candidate only; not ceRNA validation")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ITGB1","CAF TME","ITGB1","TME association","Spearman rho","0.3234","n=303","FDR=4.18e-8","01_tcga_multiomics/tables/table_TME_target_cor.csv","Macrophage rho=-0.076 FDR=0.234 not significant","partial R2 0.0709 in n=290 complete cases")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ITGB1","multi-omics blocks","ITGB1 expression","Variance decomposition","full model R2","0.3074","n=290 complete cases","adj R2=0.2977","01_tcga_multiomics/tables/table_multiomics_variance_decomposition.csv","partial R2: methylation 0.1236, CAF 0.0709, CNV 0.0315, Macrophage 0.0162","correlative; partial R2 conditional, not additive; no clinical covariate adjustment")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ARPC1B","CNV","ARPC1B","CNV association","Spearman rho","0.2991","n=290","P=2.10e-7","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","partial R2 0.1078","CNV is major layer for ARPC1B")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ARPC1B","promoter methylation","ARPC1B","Promoter methylation","Spearman rho","-0.3045","n=290","P=6.72e-8","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","14 promoter probes; partial R2 0.0888","moderate")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ARPC1B","hsa-miR-23b-3p","ARPC1B","miRNA negative correlation","Spearman rho","-0.3333","n=301","FDR=6.94e-7","01_tcga_multiomics/tables/table_miRNA_target_cor_full.csv","strongest negative rho; hsa-let-7c-5p rho=-0.2396 FDR=6.33e-4","candidate only")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ARPC1B","Macrophage TME","ARPC1B","TME association","Spearman rho","0.3351","n=303","FDR=1.10e-8","01_tcga_multiomics/tables/table_TME_target_cor.csv","CAF rho=0.107 FDR=0.077 not significant","partial R2 0.0494")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ARPC1B","multi-omics blocks","ARPC1B expression","Variance decomposition","full model R2","0.2970","n=290 complete cases","adj R2=0.2871","01_tcga_multiomics/tables/table_multiomics_variance_decomposition.csv","partial R2: CNV 0.1078, methylation 0.0888, Macrophage 0.0494, CAF 0.0035","correlative; partial R2 conditional, not additive; no clinical covariate adjustment")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ACTR2","CNV","ACTR2","CNV association","Spearman rho","0.3084","n=290","P=8.27e-8","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","partial R2 0.1056","CNV major block; partial R2 not additive")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ACTR2","promoter methylation","ACTR2","Promoter methylation","Spearman rho","-0.0138","n=290","P=0.812","01_tcga_multiomics/tables/table_target_multiomics_summary.csv","10 probes; not supported","do not claim methylation regulation")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ACTR2","hsa-miR-20b-3p","ACTR2","miRNA negative correlation","Spearman rho","-0.2817","n=301","FDR=2.90e-4","01_tcga_multiomics/tables/table_miRNA_target_cor_full.csv","strongest negative rho; hsa-let-7c-5p rho=-0.1991 FDR=1.67e-2","candidate only")
add("v4 P0-A TCGA multi-omics","CSCC/ADC/CESC","ACTR2","multi-omics blocks","ACTR2 expression","Variance decomposition","full model R2","0.1124","n=290 complete cases","adj R2=0.1000","01_tcga_multiomics/tables/table_multiomics_variance_decomposition.csv","partial R2: CNV 0.1056, methylation 0.0001, Macrophage 0.0004, CAF 0.0116","partial R2 conditional, not additive; TME/methylation not supported")

# P0-B pathway / external
for target,path,rho,loo,fdr,in_set in [
    ("ITGB1","FOCAL_ADHESION",0.645,0.633,"1.2e-35",True),
    ("ITGB1","INTEGRIN1_PATHWAY",0.634,0.612,"1.1e-34",True),
    ("ITGB1","Adhesion_machinery",0.641,0.590,"1.9e-35",True),
    ("ITGB1","TGF_BETA",0.601,0.601,"1.6e-30",False),
    ("ITGB1","EMT",0.559,0.550,"8.9e-26",True),
    ("ITGB1","YAP_TAZ",0.547,0.547,"1.3e-24",False),
    ("ARPC1B","IL6_JAK_STAT3",0.340,0.340,"2.5e-8",False),
    ("ARPC1B","IFN_GAMMA",0.334,0.334,"2.6e-8",False),
    ("ARPC1B","APICAL_JUNCTION",0.324,0.324,"5.5e-8",False),
    ("ARPC1B","IFN_ALPHA",0.310,0.310,"1.9e-7",False),
    ("ACTR2","Adhesion_machinery",0.541,0.481,"4.0e-23",True),
    ("ACTR2","MP110",0.471,0.441,"4.3e-17",True),
    ("ACTR2","REACTOME_INTEGRIN_SIGNALING",0.463,0.463,"1.2e-16",False)]:
    note = ("leave-target-out rho="+str(loo)) if in_set else "target not in gene set; LOO equals raw (not an informative LOO test)"
    add("v4 P0-B pathway ssGSEA","CSCC/ADC/CESC",target,path,target,"ssGSEA correlation","Spearman rho",str(rho),"n=303","FDR="+fdr if fdr else "","02_pathway_tf/tables/table_pathway_target_cor.csv",note,"correlative; GSE63514 replication see below")
add("v4 P0-B pathway OS Cox","All CESC","ITGB1_pathway","PID_INTEGRIN1","OS","Multivariable Cox","HR","1.748","n=228/52 events; adj age/stage/grade/histology","P=1.72e-4; FDR=0.0026; PH P=0.957","02_pathway_tf/tables/table_pathway_os_cox.csv","CI 1.306-2.340","adjusted outcome association")
add("v4 P0-B pathway OS Cox","SCC","ITGB1_pathway","PID_INTEGRIN1","OS","Multivariable Cox","HR","1.68","n=189/43 events","P=0.0013; FDR=0.014","02_pathway_tf/tables/table_pathway_os_cox.csv","subgroup analysis","SCC robust")
add("v4 P0-B pathway OS Cox","ADC","ACTR2_pathway","PID_AVB3","OS","Multivariable Cox","HR","2.55","n=39/9 events","P=0.018; FDR=0.18","02_pathway_tf/tables/table_pathway_os_cox.csv","exploratory only","FDR not significant")
add("v4 P0-B pathway OS Cox","All CESC","ARPC1B_pathway","HALLMARK_IL6_JAK_STAT3","OS","Multivariable Cox","HR","1.056","n=228/52 events","P=0.717; FDR=0.793","02_pathway_tf/tables/table_pathway_os_cox.csv","correlation with ARPC1B does not translate to OS","do not overclaim JAK/STAT prognostic")
for target,rho,p,fc,padj,note in [("ITGB1",0.462,"4.13e-8",1.084,"1.82e-5","Kruskal P=2.71e-6"),("ARPC1B",0.221,"0.0122",0.594,"0.0706","trend; Cancer vs Normal Wilcoxon not significant"),("ACTR2",0.168,"0.0583",0.608,"0.0828","edge trend; exploratory")]:
    add("v4 P0-B GSE63514 external","Normal/CIN/Cancer",target,"stage","target expression","Stage trend","Spearman trend rho",str(rho),"128 samples (24/14/22/40/28)","trend P="+p,"04_external_validation/tables/table_GSE63514_target_stage.csv",f"Cancer vs Normal log2FC={fc}, P={padj}; {note}","external validation; laser-capture epithelium")
for target,r,s,conc,both in [("ITGB1",0.630,0.716,"90.5%","19/21"),("ARPC1B",0.472,0.574,"95.2%","18/21"),("ACTR2",0.303,0.325,"100%","18/21")]:
    add("v4 P0-B cross-cohort concordance","TCGA vs GSE63514",target,"21 pathways","TCGA ssGSEA","Cross-cohort correlation","Pearson r",str(r),"21 pathway pairs","both FDR<0.05="+both,"04_external_validation/tables/table_GSE63514_vs_TCGA_concordance.csv",f"Spearman rho={s}; sign concordant {conc}","ITGB1 strongest consistency")

# P0-C LR
for subtype,direction,pair,lig,rec,diff,perm,note in [
 ("ADC","sender_to_macrophage","LGALS9__CD44","LGALS9","CD44","0.1498","0.019","primary multi-method"),
 ("ADC","sender_to_macrophage","MIF__CD74_CD44","MIF","CD74_CD44","3.6232","0.019","stable_present_both=True"),
 ("ADC","sender_to_macrophage","MIF__CD74_CXCR4","MIF","CD74_CXCR4","3.3713","0.019","primary"),
 ("ADC","sender_to_macrophage","APP__CD74","APP","CD74","2.9607","0.024","primary"),
 ("SCC","sender_to_macrophage","APP__CD74","APP","CD74","2.5380","0.0079","primary"),
 ("SCC","sender_to_macrophage","THBS1__CD47","THBS1","CD47","0.4547","0.016","stable_present_both=True")]:
    add("v4 P0-C LR consensus","%s"%subtype,lig,"%s -> macrophage"%subtype,rec,"Donor-level exact permutation + Treat expression gate + CellChat (NicheNet prior evaluated; support=False)","donor_diff",diff,"exact perm P="+perm,"primary_candidate=True","03_ligand_consensus/tables/table_LR_top_consensus_v4.csv",note,"primary = CellChat + donor perm + Treat expr gate; NicheNet did not support any primary; immunomodulatory axis")
for subtype,direction,pair,diff,perm,note in [
 ("SCC","sender_to_macrophage","FN1__ITGA5_ITGB1","0.5327","0.10","not treatment-specific"),
 ("ADC","sender_to_macrophage","FN1__ITGA5_ITGB1","0.2138","0.18","not treatment-specific"),
 ("SCC","sender_to_macrophage","SPP1__ITGAV_ITGB1","-0.0982","0.46","not treatment-specific"),
 ("ADC","sender_to_macrophage","SPP1__ITGAV_ITGB1","-0.132","0.13","not treatment-specific"),
 ("ADC","sender_to_macrophage","ANGPTL4__ITGA5_ITGB1","0.0231","0.062","nominal trend only"),
 ("SCC","macrophage_to_epithelial","ANGPTL4__ITGA5_ITGB1","0.0150","0.087","not significant"),
 ("ADC","macrophage_to_epithelial","ANGPTL4__ITGA5_ITGB1","0.0072","0.105","not significant"),
 ("SCC","sender_to_macrophage","CSF1__CSF1R","-0.0151","0.70","negative; v3 P=0.659"),
 ("ADC","sender_to_macrophage","CSF1__CSF1R","0.0009","1.0","negative")]:
    add("v4 P0-C LR ECM-integrin/CSF1R","%s"%subtype,pair.split("__")[0],direction,pair.split("__")[1],"Donor-level exact permutation","donor_diff",diff,"exact perm P="+perm,"not primary","03_ligand_consensus/tables/table_LR_ECM_integrin_focus_v4.csv",note,"cannot claim Treatment-specific ECM-integrin or CSF1-CSF1R validation")
add("v4 P0-C LR stable ECM-integrin","ADC macrophage->epithelial","SPP1","macrophage","ITGAV_ITGB1 / CD44","CellChat Treat/Control sig + Treat expression gate","stable_present_both","True","CellChat sig Treat/Control","donor perm not significant","03_ligand_consensus/tables/table_LR_stable_ECM_integrin_v4.csv","stable present; not Treatment-specific; Treat expr gate uses any-subunit detection","constitutive microenvironment background")

# P0-D docking
for rec,lig,aff in [("JAK2_6VN8","baricitinib","-9.142"),("JAK2_6VN8","filgotinib","-10.068"),("JAK2_6VN8","AZD1480","-8.29"),("JAK1_4P7E","baricitinib","-8.538"),("JAK1_4P7E","filgotinib","-10.182"),("JAK1_4P7E","AZD1480","-7.90")]:
    add("v4 P0-D docking","JAK1/JAK2 kinase domain",lig,rec,lig,"AutoDock Vina 1.2.5","best affinity (kcal/mol)",aff,"exhaustiveness=32; box 24 A","positive-control docking only","05_drug_md/docking_results/docking_scores.csv","baricitinib/filgotinib/AZD1480; do not dock baricitinib to ITGB1/ARPC1B","red line: no direct ITGB1/ARPC1B targeting claim")
add("v4 P0-D redocking","JAK2 6VN8","baricitinib","crystal 3JW","docked top pose","Redocking RMSD","heavy-atom RMSD (A)","1.985","top pose mode1; mode3 0.985","<2 A threshold","05_drug_md/tables/redocking_rmsd.csv","passes top-pose threshold barely","JAK2–baricitinib redocking OK")
add("v4 P0-D redocking","JAK1 4P7E","filgotinib","crystal 2HB","docked top pose","Redocking RMSD","heavy-atom RMSD (A)","2.382","mode2 1.205; top2 delta 0.09 kcal/mol","top1 not <2 A; mode2 1.205 A","05_drug_md/tables/redocking_rmsd.csv","top-2 near-degenerate; top1 fails <2 A; partial pass","partial pass; report honestly")
# DepMap
for gene,med,mean,mn,n05,pct05,n10,panmed,panpct,p,pfdr in [
 ("ITGB1","-0.060","-0.177","-1.260","2","11.1%","1","-0.118","14.2%","0.775","0.856"),
 ("ARPC1B","-0.066","-0.059","-0.187","0","0%","0","-0.033","0.1%","0.179","0.298"),
 ("ACTR2","-1.086","-1.069","-1.551","18","100%","10","-1.267","97.7%","0.014","0.047"),
 ("JAK1","-0.117","-0.160","-0.489","0","0%","0","-0.047","1.7%","0.0089","0.039"),
 ("JAK2","+0.124","+0.123","+0.0036","0","0%","0","+0.108","0.6%","0.478","0.656")]:
    add("v4 P0-D DepMap CRISPR","cervical cancer cell lines (n=18)",gene,"DepMap 24Q2 CRISPRGeneEffect","gene effect (Chronos)","Proliferation dependency","median gene effect",med,f"mean={mean}; min={mn}; < -0.5: {n05} ({pct05}); < -1: {n10}","Mann-Whitney cervical vs non-cervical pan-cancer P=%s; FDR=%s"%(p,pfdr),"04_external_validation/tables/table_DepMap_cervical_gene_summary.csv",f"pan-cancer median={panmed} (includes cervical); pan %<-0.5={panpct}; 18/25 cervical models matched; test excludes cervical models","negative external evidence against selective proliferation dependency" if gene in ("ITGB1","ARPC1B") else ("broad essentiality; not cervical-selective" if gene=="ACTR2" else "no proliferation dependency"))

# P0-E MD from summary table if exists
md_sum_path = os.path.join(v4, "05_drug_md", "tables", "table_MD_summary.csv")
if os.path.exists(md_sum_path):
    md = pd.read_csv(md_sum_path)
    for _, r in md.iterrows():
        add("v4 P0-E MD (50 ps short implicit)","JAK1/JAK2 kinase domain",str(r["ligand"]),str(r["complex"]),str(r["ligand"]),"OpenMM 8.2 CPU, amber14+GBN2+OpenFF2.2.0/Gasteiger, 50 ps prod+5 ps equil","ligand heavy-atom RMSD (A)",str(r["ligand_rmsd_mean"]),f"median={r['ligand_rmsd_median']}; final={r['ligand_rmsd_final']}; max={r['ligand_rmsd_max']}; frames<2A={r['pct_frames_lt2A']}%","exploratory; no FEP/MM-PBSA","05_drug_md/tables/table_MD_summary.csv","short implicit-solvent MD; do not compare quantitatively with literature","short exploratory MD; docking pose stability only")

# Wet-lab design summary rows
for eid,obj,cl,pert,readout,expect,rule in [
 ("E1","knockdown validation","SiHa;CaSki;HeLa","si-ITGB1#1/#2; si-ARPC1B#1/#2; si-ACTR2#1; si-NC","qRT-PCR 48h; Western blot 72h","mRNA>=70%, protein>=60% knockdown","optimize or replace siRNA before functional assays"),
 ("E2","macropinocytosis uptake","SiHa;CaSki;HeLa","si-ITGB1; si-ARPC1B; si-ACTR2; si-NC; +/- EIPA 30 uM","FITC-dextran 70 kDa flow MFI and % positive; 37C 4h",">=30% reduction (P<0.05); EIPA >=50%","primary endpoint; if negative report honestly and shift to JAK/microenvironment"),
 ("E3","migration/wound healing","SiHa;CaSki","si-ITGB1; si-ARPC1B; si-ACTR2; si-NC","wound closure 0/24/48h; transwell 24h",">=25% reduction with CCK-8 no toxicity","supports migration/focal adhesion phenotype"),
 ("E4","focal adhesion/JAK-STAT signaling","SiHa;CaSki;HeLa","si-ITGB1; si-ARPC1B; si-NC; baricitinib 0.1/0.3/1 uM 24h","p-FAK Y397; p-SRC Y416; p-STAT1 Y701; p-STAT3 Y705 western blot","si-ITGB1 reduces p-FAK/p-SRC; baricitinib reduces p-STAT1/3",">=30% reduction supports integrin-FAK/SRC or drug effect"),
 ("E5","JAK inhibitor dose-response","SiHa;CaSki;HeLa","baricitinib 0.1/0.3/1/3/10 uM; optional filgotinib/AZD1480","CCK-8 24/48h; FITC-dextran uptake at subtoxic dose","ADC >=30% uptake reduction at subtoxic dose","if only ADC: supports ADC JAK/STAT dependency; if none: baricitinib not direct macropinocytosis inhibitor"),
 ("E6","viability/toxicity control","SiHa;CaSki;HeLa","si-ITGB1; si-ARPC1B; si-ACTR2; si-NC; baricitinib gradient","CCK-8 24/48/72h","si-ITGB1/ARPC1B <=15% viability change expected","if toxicity, reduce siRNA/time and adjust; CCK-8 is not primary positive endpoint")]:
    add("v4 design wet-lab","SiHa/Ca Ski/HeLa",pert.split(";")[0].strip(),eid,obj,"Minimal 2-3 week cell-line validation design (not executed)",readout,expect,"design only","not executed","06_integration/tables/table_cell_line_experiment_design.csv",rule,"wet-lab design only; not executed; no results claimed")

newdf = pd.DataFrame(rows)
out = pd.concat([base, newdf], ignore_index=True)
out.to_csv(os.path.join(outdir, "edge_evidence_table_v4.csv"), index=False, encoding="utf-8-sig", quoting=1)
print("saved", len(out), "rows; v3", len(base), "new", len(newdf))
print(out["layer"].value_counts().tail(15).to_string())
