# 02_map_brd_names.py
# Map DrugReflector BRD IDs to Broad Drug Repurposing Hub compound annotations.
import os, re, glob
import pandas as pd

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up = os.path.join(root, "多组学整合_巨胞饮", "upgrade_261")
in_dir = os.path.join(up, "optimization_v3", "07_misc", "inputs")
src_dir = os.path.join(up, "optimization_v2", "04_drugreflector_clean", "tables")
out_dir = os.path.join(up, "optimization_v3", "02_brd_mapping")
tab_dir = os.path.join(out_dir, "tables"); os.makedirs(tab_dir, exist_ok=True)

samples = pd.read_csv(os.path.join(in_dir, "repurposing_samples_20200324.txt"), sep="\t", comment="!", dtype=str)
drugs = pd.read_csv(os.path.join(in_dir, "repurposing_drugs_20200324.txt"), sep="\t", comment="!", dtype=str)
print("samples cols:", list(samples.columns), "rows:", len(samples))
print("drugs cols:", list(drugs.columns), "rows:", len(drugs))

samples["broad_base"] = samples["broad_id"].astype(str).str.extract(r"^(BRD-[A-Z]\d+)")
samples["compound_name_raw"] = samples["pert_iname"].astype(str).str.strip()
# Collapse multiple sample vials per base ID: prefer first non-empty name/PubChem CID/InChIKey
def first_nonempty(s):
    s = s.dropna().astype(str).str.strip()
    s = s[s != ""]
    return s.iloc[0] if len(s) else ""
agg = samples.groupby("broad_base", as_index=False).agg({
    "compound_name_raw": first_nonempty,
    "pubchem_cid": first_nonempty,
    "InChIKey": first_nonempty,
    "vendor": first_nonempty,
    "broad_id": "first",
    "pert_iname": lambda x: ";".join(sorted(set(str(v) for v in x if str(v).strip())))
})
agg = agg.rename(columns={"compound_name_raw": "pert_iname_match", "pubchem_cid": "pubchem_cid_match",
                          "InChIKey": "inchi_key_match", "vendor": "vendor_match",
                          "broad_id": "example_broad_id", "pert_iname": "pert_iname_all"})

drugs = drugs.rename(columns={"pert_iname": "pert_iname_match"})
drugs = drugs.drop_duplicates("pert_iname_match", keep="first")
brd = agg.merge(drugs, on="pert_iname_match", how="left")

# normalize case for fallback matching
brd["_key"] = brd["pert_iname_match"].str.lower()
drugs["_key"] = drugs["pert_iname_match"].str.lower()
dr2 = drugs.drop_duplicates("_key", keep="first").set_index("_key")
missing_ann = brd["clinical_phase"].isna()
for col in ["clinical_phase", "moa", "target", "disease_area", "indication"]:
    brd.loc[missing_ann, col] = brd.loc[missing_ann, "_key"].map(dr2[col]).values
brd = brd.drop(columns=["_key"])
brd["mapped"] = brd["pert_iname_match"].notna() & (brd["pert_iname_match"].astype(str).str.len() > 0)

cols_out = ["broad_base", "pert_iname_match", "clinical_phase", "moa", "target", "disease_area", "indication",
            "pubchem_cid_match", "inchi_key_match", "vendor_match", "example_broad_id", "pert_iname_all", "mapped"]
brd = brd[cols_out]
brd.to_csv(os.path.join(tab_dir, "brd_id_to_compound_annotation.csv"), index=False)
print("Unique base BRDs in Broad 2020 samples:", len(brd), "mapped:", int(brd["mapped"].sum()))

src_files = sorted(glob.glob(os.path.join(src_dir, "clean_drug_top*.csv")))
summ = []
all_ids = set()
for f in src_files:
    df = pd.read_csv(f, index_col=0)
    df.index = df.index.astype(str).str.extract(r"^(BRD-[A-Z]\d+)")[0]
    df.index.name = "brd_id"
    df = df.reset_index()
    if "rank" not in df.columns:
        df["rank"] = range(len(df))
    m = df.merge(brd, left_on="brd_id", right_on="broad_base", how="left")
    m["mapped"] = m["mapped"].fillna(False).astype(bool)
    m["compound_name"] = m["pert_iname_match"]
    m["compound_name"] = m["compound_name"].fillna("UNMAPPED")
    out_name = os.path.basename(f).replace(".csv", "_mapped.csv")
    m.to_csv(os.path.join(tab_dir, out_name), index=False)
    all_ids.update(m["brd_id"].dropna().tolist())
    top = m.sort_values("rank").head(10)
    summ.append({
        "file": os.path.basename(f), "n_total": len(m), "n_mapped": int(m["mapped"].sum()),
        "mapped_pct": round(100.0 * m["mapped"].mean(), 1),
        "top10_mapped": int(top["mapped"].sum()),
        "top1_brd": top["brd_id"].iloc[0], "top1_name": top["compound_name"].iloc[0],
        "top1_logit": float(top["logit"].iloc[0]),
        "top1_phase": top["clinical_phase"].iloc[0] if pd.notna(top["clinical_phase"].iloc[0]) else "",
        "top1_moa": top["moa"].iloc[0] if pd.notna(top["moa"].iloc[0]) else "",
        "top1_target": top["target"].iloc[0] if pd.notna(top["target"].iloc[0]) else "",
    })
    print("\n", os.path.basename(f), f"mapped {summ[-1]['n_mapped']}/{len(m)} ({summ[-1]['mapped_pct']}%)")
    print(top[["rank", "brd_id", "compound_name", "logit", "clinical_phase", "moa", "target"]].to_string(index=False))

summ_df = pd.DataFrame(summ)
summ_df.to_csv(os.path.join(tab_dir, "clean_drug_mapping_coverage.csv"), index=False)
# unique union annotation table ordered by frequency of appearance
presence = {}
for f in src_files:
    df = pd.read_csv(f, index_col=0)
    ids = df.index.astype(str).str.extract(r"^(BRD-[A-Z]\d+)")[0].dropna().unique()
    for i in ids:
        presence[i] = presence.get(i, 0) + 1
u = pd.DataFrame({"brd_id": list(presence.keys()), "n_signature_lists": [presence[k] for k in presence.keys()]})
u = u.merge(brd, left_on="brd_id", right_on="broad_base", how="left")
u["compound_name"] = u["pert_iname_match"].fillna("UNMAPPED")
u["mapped"] = u["mapped"].fillna(False).astype(bool)
u = u.sort_values(["n_signature_lists", "brd_id"], ascending=[False, True])
u.to_csv(os.path.join(tab_dir, "brd_union_annotation.csv"), index=False)
print("\nUnion unique BRDs:", len(u), "mapped:", int(u["mapped"].sum()), f"({100*u['mapped'].mean():.1f}%)")
print("Unmapped union IDs:", int((~u["mapped"]).sum()))