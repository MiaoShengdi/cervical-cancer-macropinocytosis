# -*- coding: utf-8 -*-
"""Recreate the overlap weights used by the transcriptome-wide random-set null (seed-free)."""
import os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
OUT = os.path.join(BASE, "08_manuscript", "v46_high_density", "source_tables", "v46_spot_weights.csv")

spots = pd.read_csv(os.path.join(IND, "ind_spatial_spots.csv"))
is_mal = (spots["SpotType"] == "Malignant").values
logc = np.log1p(spots["nCount"].values.astype(float))
logf = np.log1p(spots["nFeature"].values.astype(float))
Xcov = np.column_stack([logc, logf])
Xcov = (Xcov - Xcov.mean(0)) / Xcov.std(0)
Xdesign = np.column_stack([Xcov, Xcov[:, 0] ** 2, Xcov[:, 1] ** 2, Xcov[:, 0] * Xcov[:, 1]])
clf = LogisticRegression(C=1.0, max_iter=5000, solver="lbfgs").fit(Xdesign, is_mal.astype(int))
p = clf.predict_proba(Xdesign)[:, 1]
w = np.where(is_mal, 1.0 - p, p)
pd.DataFrame({"spot_id": spots["spot_id"], "w": w}).to_csv(OUT, index=False)
print("saved", OUT, "rows", len(w))