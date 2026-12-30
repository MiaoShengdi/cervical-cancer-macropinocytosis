# -*- coding: utf-8 -*-
"""Copy the v47 supplementary workbook to the v48 filename.

The v48 revision is a presentational figure-style revision; the workbook
tables and their values are unchanged from v47.
"""
import os
import shutil

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript'
SRC = os.path.join(BASE, 'v47_high_density', 'Supplementary_Tables_v47.xlsx')
DST = os.path.join(BASE, 'v48_high_density', 'Supplementary_Tables_v48.xlsx')
shutil.copy2(SRC, DST)
print('copied workbook ->', DST)
