# -*- coding: utf-8 -*-
"""Fetch HPA pages for ITGB1 / ARPC1B / ACTR2 using verified Ensembl IDs.
Exploratory dump: save JSON/html and print key text snippets + image srcs.
"""
import os, re, json, time
import requests
from bs4 import BeautifulSoup

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal"
OUT = os.path.join(ROOT, "data", "hpa")
os.makedirs(OUT, exist_ok=True)

GENES = {
    "ITGB1": "ENSG00000150093",
    "ARPC1B": "ENSG00000130429",
    "ACTR2": "ENSG00000138071",
}
HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}

def get(url, suffix):
    r = requests.get(url, headers=HEADERS, timeout=45)
    print(suffix, r.status_code, len(r.content))
    r.raise_for_status()
    return r

for g, ens in GENES.items():
    # JSON summary
    jr = get(f"https://www.proteinatlas.org/{ens}.json", f"{g}.json")
    with open(os.path.join(OUT, f"{g}.json"), "wb") as f:
        f.write(jr.content)
    # HTML pages
    pages = {
        "cancer_cervical": f"https://www.proteinatlas.org/{ens}-{g}/cancer/cervical+cancer",
        "tissue_cervix": f"https://www.proteinatlas.org/{ens}-{g}/tissue/cervix",
        "subcellular": f"https://www.proteinatlas.org/{ens}-{g}/subcellular",
        "single_cell": f"https://www.proteinatlas.org/{ens}-{g}/single+cell",
    }
    for key, url in pages.items():
        try:
            hr = get(url, f"{g}.{key}.html")
            fn = os.path.join(OUT, f"{g}.{key}.html")
            with open(fn, "wb") as f:
                f.write(hr.content)
            soup = BeautifulSoup(hr.content, "lxml")
            title = soup.title.get_text(strip=True) if soup.title else ""
            text = soup.get_text("\n", strip=True)
            # image srcs
            srcs = []
            for tag in soup.find_all(["img", "source"]):
                for attr in ["src", "data-src", "srcset"]:
                    v = tag.get(attr)
                    if v and ("image" in v.lower() or "ihc" in v.lower() or "if" in v.lower()):
                        srcs.append(v)
            srcs = sorted(set(srcs))
            print(f"[{g} {key}] title={title}")
            print(f"  n_src={len(srcs)} first={srcs[:6]}")
            # protein/antibody relevant snippets
            lines = [x for x in text.split("\n") if x.strip()]
            for kw in ["Antibody", "Cervical", "cervix", "Staining", "Immunohistochemistry", "Subcellular", "Kaplan"]:
                hits = [x for x in lines if kw.lower() in x.lower()]
                if hits:
                    print(f"  KW {kw}: " + " || ".join(hits[:6])[:900])
        except Exception as e:
            print(f"ERR {g} {key}: {e}")
        time.sleep(0.4)