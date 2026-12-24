# -*- coding: utf-8 -*-
"""Parse HPA JSON/HTML for ITGB1/ARPC1B/ACTR2:
- pathology IHC annotations & counts
- normal cervix IHC table
- ProteinTalks CESC proteome tumor vs adjacent
- subcellular ICC/IF locations
- TCGA CESC prognostic statement
- download representative images
Outputs: HPA_protein_evidence_table.csv, HPA_ProteinTalks_pairs.csv, HPA_IHC_patient_annotations.csv
"""
import os, re, json, time
import requests
import pandas as pd
from bs4 import BeautifulSoup

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal"
HPA = os.path.join(ROOT, "data", "hpa")
TAB = os.path.join(ROOT, "06_integration", "tables")
FIG = os.path.join(ROOT, "06_integration", "figures")
IMG = os.path.join(HPA, "images")
os.makedirs(TAB, exist_ok=True); os.makedirs(FIG, exist_ok=True); os.makedirs(IMG, exist_ok=True)

GENES = {"ITGB1": "ENSG00000150093", "ARPC1B": "ENSG00000130429", "ACTR2": "ENSG00000138071"}
H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}

def soup_of(fn):
    return BeautifulSoup(open(os.path.join(HPA, fn), encoding="utf-8", errors="ignore").read(), "lxml")

AB_BY_PREFIX = {
    "ITGB1": {"59297": "HPA059297", "69003": "HPA069003", "3434": "CAB003434"},
    "ARPC1B": {"4832": "HPA004832"},
    "ACTR2": {"5083": "CAB005083", "15050": "HPA015050"},
}

def parse_title(t):
    if not t: return {}
    s = re.sub(r"<[^>]+>", " ", t)
    s = re.sub(r"\s+", " ", s)
    out = {}
    for k, pat in [("patient_id", r"Patient id:\s*(\d+)"),
                   ("age", r"age\s*(\d+)"),
                   ("staining", r"Antibody staining:\s*(.*?)(?=\s+(?:Intensity|Quantity|Location):|$)"),
                   ("intensity", r"Intensity:\s*(.*?)(?=\s+(?:Quantity|Location):|$)"),
                   ("quantity", r"Quantity:\s*(.*?)(?=\s+Location:|$)"),
                   ("location", r"Location:\s*(.*)$")]:
        m = re.search(pat, s)
        out[k] = m.group(1).strip() if m else ""
    out["squamous"] = "Squamous cell carcinoma" in s
    out["adeno"] = "Adenocarcinoma" in s
    out["normal_like"] = "Normal tissue" in s
    return out

def table_has(tag, *kws):
    tx = tag.get_text(" ", strip=True)
    return all(k in tx for k in kws)

def parse_cancer(g):
    soup = soup_of(f"{g}.cancer_cervical.html")
    text = soup.get_text("\n", strip=True)
    # survival statement
    prog = ""
    for line in text.split("\n"):
        if "Cervical Squamous Cell Carcinoma" in line and "prognostic" in line.lower():
            prog = line.strip(); break
    # ProteinTalks
    detected = ""
    tvn = ""
    m = re.search(r"Detected in\s*\n?\s*([0-9]+/[0-9]+ tumors, [0-9]+/[0-9]+ non-tumors)", text)
    if m: detected = m.group(1)
    # direct line from text (could have tabs)
    pt_soup = None
    for t in soup.find_all("table"):
        tx = t.get_text(" ", strip=True)
        if "ProteinTalks DB, CESC" in tx and "Detected in" in tx:
            pt_soup = t
            rows = t.find_all("tr")
            for r in rows:
                rt = r.get_text(" ", strip=True)
                if rt.startswith("Detected in"):
                    detected = rt.replace("Detected in", "").strip()
                if rt.startswith("Tumor vs non-tumor"):
                    tvn = rt.replace("Tumor vs non-tumor", "").strip()
            break
    # parse paired protein values
    pairs = []
    if pt_soup is not None:
        for r in pt_soup.find_all("tr"):
            cells = [c.get_text(" ", strip=True) for c in r.find_all(["td", "th"])]
            if len(cells) >= 3 and re.match(r"^CESC_\d+$", cells[0]):
                try:
                    tumor = float(cells[1]); normal = float(cells[2])
                    pairs.append({"gene": g, "patient_id": cells[0], "tumor_log2": tumor, "nontumor_log2": normal})
                except Exception:
                    pass
    # IHC annotations: iterate rows, track antibody
    rows_out = []
    for r in soup.find_all("tr"):
        for img in r.find_all("img"):
            ttl = img.get("title") or ""
            if "Patient id:" not in ttl:
                continue
            d = parse_title(ttl)
            if not d.get("staining"): continue
            src = img.get("src", "")
            mdir = re.search(r"images\.proteinatlas\.org/(\d+)/", src)
            ab = AB_BY_PREFIX.get(g, {}).get(mdir.group(1), "") if mdir else ""
            d.update({"gene": g, "antibody": ab, "src": src, "histology": "Squamous" if d["squamous"] else ("Adenocarcinoma" if d["adeno"] else "Other")})
            rows_out.append(d)
    # dedupe by antibody + patient (annotation identical across images)
    df = pd.DataFrame(rows_out)
    if len(df):
        df = df.drop_duplicates(subset=["gene", "antibody", "patient_id", "histology"], keep="first")
        # sometimes same patient has two histologies (mixed); keep both
    return prog, detected, tvn, pairs, df

def parse_tissue(g):
    soup = soup_of(f"{g}.tissue_cervix.html")
    out = {}
    for t in soup.find_all("table"):
        rows = t.find_all("tr")
        ab_cols = {}
        for r in rows:
            cells = [c.get_text(" ", strip=True) for c in r.find_all(["th", "td"])]
            for idx, c in enumerate(cells):
                m = re.match(r"Antibody\s+(HPA\d+|CAB\d+)", c)
                if m and len(c) < 40:
                    ab_cols[idx] = m.group(1)
        if not ab_cols:
            continue
        for r in rows:
            cells = [c.get_text(" ", strip=True) for c in r.find_all(["th", "td"])]
            if not cells:
                continue
            label = cells[0]
            if label not in ("Glandular cells", "Squamous epithelial cells"):
                continue
            out[label] = {ab: (cells[idx] if idx < len(cells) else "") for idx, ab in ab_cols.items()}
    # images
    imgs = []
    for img in soup.find_all("img"):
        src = img.get("src", "")
        if "images.proteinatlas.org" in src and ("_medium.jpg" in src or "_thumb.jpg" in src):
            imgs.append(src)
    return out, sorted(set(imgs))

def get_img(url, fn):
    if url.startswith("//"): url = "https:" + url
    try:
        r = requests.get(url, headers=H, timeout=45)
        if r.status_code == 200 and len(r.content) > 2000:
            open(fn, "wb").write(r.content)
            return True
    except Exception as e:
        print("IMG ERR", url, e)
    return False

evidence = []
all_annot = []
all_pairs = []
for g, ens in GENES.items():
    j = json.load(open(os.path.join(HPA, f"{g}.json"), encoding="utf-8"))
    prog, detected, tvn, pairs, df = parse_cancer(g)
    tissue, timgs = parse_tissue(g)
    if len(df):
        all_annot.append(df)
    if pairs: all_pairs.extend(pairs)
    # summarize IHC per antibody
    ihc_summary = ""
    ab_list = []
    if len(df):
        for ab, sub in df.groupby("antibody"):
            vc = sub["staining"].value_counts().to_dict()
            ab_list.append(f"{ab}: high={vc.get('High',0)}, medium={vc.get('Medium',0)}, low={vc.get('Low',0)}, not_detected={vc.get('Not detected',0)} (n={len(sub)})")
        ihc_summary = "; ".join(ab_list)
    # choose cancer image: highest staining, prefer Squamous
    cand = df.copy() if len(df) else pd.DataFrame()
    cancer_img = ""
    if len(cand):
        rank = {"High": 4, "Medium": 3, "Low": 2, "Not detected": 1}
        cand["rank"] = cand["staining"].map(lambda x: rank.get(x, 0))
        cand["pref"] = cand["histology"].map(lambda x: 1 if x == "Squamous" else 0)
        sc = cand.sort_values(["rank", "pref"], ascending=False).iloc[0]
        src = sc["src"].replace("_thumb.jpg", "_medium.jpg")
        fn = os.path.join(IMG, f"HPA_{g}_cervical_cancer_IHC_{sc['antibody']}_{sc['staining'].replace(' ','')}.jpg")
        if get_img(src, fn):
            cancer_img = os.path.relpath(fn, ROOT).replace("\\", "/")
        print(g, "cancer IHC pick:", sc["antibody"], sc["staining"], sc["patient_id"], sc["histology"], "->", cancer_img)
    # normal cervix image: pick first available (medium); map filename
    normal_img = ""
    for u in timgs:
        fn = os.path.join(IMG, f"HPA_{g}_normal_cervix_IHC_{os.path.basename(u).split('_')[0] if False else 'representative'}.jpg")
        # avoid overwrite: use basename
        fn = os.path.join(IMG, f"HPA_{g}_normal_cervix_IHC_{os.path.basename(u)}")
        if get_img(u, fn):
            normal_img = os.path.relpath(fn, ROOT).replace("\\", "/"); break
    # IF selected image
    if_img = ""
    u = ""
    m = re.search(r"//images\.proteinatlas\.org/\d+/if_selected_medium\.jpg", open(os.path.join(HPA, f"{g}.subcellular.html"), encoding="utf-8", errors="ignore").read())
    if m: u = m.group(0)
    if u:
        fn = os.path.join(IMG, f"HPA_{g}_IF_selected.jpg")
        if get_img(u, fn): if_img = os.path.relpath(fn, ROOT).replace("\\", "/")
    ev = {
        "gene": g, "ensembl": ens,
        "protein_class": "; ".join(j.get("Protein class", []) or []),
        "subcellular_main": "; ".join(j.get("Subcellular main location", []) or []),
        "subcellular_additional": "; ".join(j.get("Subcellular additional location", []) or []),
        "antibody": "; ".join(j.get("Antibody", []) or []),
        "reliability_IH": j.get("Reliability (IH)", ""), "reliability_IF": j.get("Reliability (IF)", ""),
        "TCGA_CESC_prognostic_statement": prog,
        "TCGA_CESC_prognostic_p_in_HPA_JSON": (j.get("Cancer prognostics - Cervical Squamous Cell Carcinoma and Endocervical Adenocarcinoma (TCGA)", {}) or {}).get("p_val", ""),
        "ProteinTalks_detected": detected,
        "ProteinTalks_tumor_vs_nontumor": tvn,
        "IHC_cancer_counts_by_antibody": ihc_summary,
        "IHC_normal_cervix_table": json.dumps(tissue, ensure_ascii=False),
        "image_cancer_IHC": cancer_img, "image_normal_cervix_IHC": normal_img, "image_IF": if_img,
        "source_cancer_page": f"https://www.proteinatlas.org/{ens}-{g}/cancer/cervical+cancer",
        "source_tissue_page": f"https://www.proteinatlas.org/{ens}-{g}/tissue/cervix",
        "source_subcellular_page": f"https://www.proteinatlas.org/{ens}-{g}/subcellular",
    }
    evidence.append(ev)

ev = pd.DataFrame(evidence)
ev.to_csv(os.path.join(TAB, "HPA_protein_evidence_table.csv"), index=False, encoding="utf-8-sig")
if all_annot:
    ann = pd.concat(all_annot, ignore_index=True)
    ann.to_csv(os.path.join(TAB, "HPA_IHC_patient_annotations.csv"), index=False, encoding="utf-8-sig")
if all_pairs:
    pp = pd.DataFrame(all_pairs)
    # paired stats per gene
    stats = []
    for g, sub in pp.groupby("gene"):
        diff = sub["tumor_log2"] - sub["nontumor_log2"]
        try:
            from scipy.stats import wilcoxon
            w = wilcoxon(sub["tumor_log2"], sub["nontumor_log2"])
            p = w.pvalue
        except Exception:
            p = float("nan")
        stats.append({"gene": g, "n_pairs": len(sub), "mean_tumor_log2": sub["tumor_log2"].mean(), "mean_nontumor_log2": sub["nontumor_log2"].mean(),
                      "paired_mean_diff_log2": diff.mean(), "median_diff_log2": diff.median(), "wilcoxon_p": p,
                      "n_tumor_gt_normal": int((diff > 0).sum())})
    pp.to_csv(os.path.join(TAB, "HPA_ProteinTalks_pairs.csv"), index=False, encoding="utf-8-sig")
    pd.DataFrame(stats).to_csv(os.path.join(TAB, "HPA_ProteinTalks_paired_stats.csv"), index=False, encoding="utf-8-sig")
    print(pd.DataFrame(stats).to_string(index=False))

print("\n=== HPA evidence table ===")
pd.set_option("display.max_colwidth", 200)
print(ev[["gene", "TCGA_CESC_prognostic_statement", "ProteinTalks_detected", "ProteinTalks_tumor_vs_nontumor", "IHC_cancer_counts_by_antibody", "subcellular_main"]].to_string(index=False))
print("\n=== normal cervix table ===")
for e in evidence: print(e["gene"], e["IHC_normal_cervix_table"])
print("images:", [(e["gene"], e["image_cancer_IHC"], e["image_normal_cervix_IHC"], e["image_IF"]) for e in evidence])