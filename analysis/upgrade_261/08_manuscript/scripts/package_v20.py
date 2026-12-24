# -*- coding: utf-8 -*-
import os, zipfile
BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v20_high_density'
OUT = os.path.join(BASE, 'v20_high_density_package.zip')
files = [
    'Cervical_Cancer_Macropinocytosis_Biomolecules_v20_strict.docx',
    'Supplementary_Materials_v20.docx',
    'Supplementary_Tables_v20.xlsx',
    'Table_S4_MP110_gene_set.csv',
    'README_v20.md',
]
figdir = os.path.join(BASE, 'figures_main')
for fn in sorted(os.listdir(figdir)):
    if fn.lower().endswith(('.png', '.pdf')):
        files.append('figures_main/' + fn)
with zipfile.ZipFile(OUT, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for rel in files:
        path = os.path.join(BASE, rel.replace('/', os.sep))
        assert os.path.exists(path), path
        z.write(path, rel)
print('Saved:', OUT, os.path.getsize(OUT))
print('Entries:', len(files))