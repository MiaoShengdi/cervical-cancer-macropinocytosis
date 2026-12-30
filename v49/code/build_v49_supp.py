# -*- coding: utf-8 -*-
"""Copy the v48 supplementary workbook to the v49 filename.

The v49 revision is a presentational figure-style revision; the workbook
tables and their values are unchanged from v48.
"""
import os
import shutil

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript'
SRC = os.path.join(BASE, 'v48_high_density', 'Supplementary_Tables_v48.xlsx')
DST = os.path.join(BASE, 'v49_high_density', 'Supplementary_Tables_v49.xlsx')
shutil.copy2(SRC, DST)
print('copied workbook ->', DST)
