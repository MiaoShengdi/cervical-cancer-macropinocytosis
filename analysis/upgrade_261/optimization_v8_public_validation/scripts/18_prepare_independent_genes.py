# Prepare the nine-compartment reference, marker gene list and candidate/MP gene list
# for the independent CSCC Stereo-seq section (Science Data Bank 10.57760/sciencedb.11624).
import os
import numpy as np
import pandas as pd

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
PREV = os.path.join(V8, 'results', 'spatial_deconv')
OUT = os.path.join(V8, 'results', 'spatial_independent_validation')
DATA = os.path.join(V8, 'data', 'independent_spatial', 'scidb11624')
os.makedirs(OUT, exist_ok=True)

TYPES9 = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']

def load_pb(fn):
    return pd.read_csv(os.path.join(PREV, fn), index_col='gene')

pb_cscc = load_pb('pseudobulk_CSCC.csv.gz')
pb_adc = load_pb('pseudobulk_ADC_treat.csv.gz')
pb_ctrl = load_pb('pseudobulk_HSIL_Control.csv.gz')
pb_hsil = load_pb('pseudobulk_HSIL_Treat.csv.gz')
n_cscc = pd.read_csv(os.path.join(PREV, 'ncells_CSCC.csv')).set_index('cell_type')['n_cells']
n_adc = pd.read_csv(os.path.join(PREV, 'ncells_ADC_treat.csv')).set_index('cell_type')['n_cells']
n_ctrl = pd.read_csv(os.path.join(PREV, 'ncells_HSIL.csv')).query("Sample=='Control'").set_index('cellType')['n_cells']
n_hsil = pd.read_csv(os.path.join(PREV, 'ncells_HSIL.csv')).query("Sample=='HSIL'").set_index('cellType')['n_cells']

def merge_epi(pb, n):
    pb = pb.copy()
    if 'Normal epithelium' in pb.columns or 'Malignant' in pb.columns:
        wn = float(n.get('Normal epithelium', 0)); wm = float(n.get('Malignant', 0))
        if wn + wm > 0:
            a = pb['Normal epithelium'] if 'Normal epithelium' in pb.columns else 0.0
            b = pb['Malignant'] if 'Malignant' in pb.columns else 0.0
            pb['Epithelial'] = (a * wn + b * wm) / (wn + wm)
    return pb

stages_pb = {
    'Normal': merge_epi(pb_ctrl, n_ctrl),
    'HSIL': merge_epi(pb_hsil, n_hsil),
    'CSCC': merge_epi(pb_cscc, n_cscc),
    'ADC': merge_epi(pb_adc, n_adc),
}
genes = sorted(set.intersection(*[set(pb.index) for pb in stages_pb.values()]))
S9 = pd.DataFrame(index=genes, columns=TYPES9, dtype=float)
for t in TYPES9:
    vals = []
    for s, pb in stages_pb.items():
        if t in pb.columns and pb[t].notna().any() and float(pb[t].abs().sum()) > 0:
            vals.append(pb.loc[genes, t].astype(float))
    S9[t] = pd.concat(vals, axis=1).mean(axis=1)
S9 = S9.dropna(how='any')
print('S9 reference:', S9.shape)
S9.to_csv(os.path.join(OUT, 'reference_9comp_pseudobulk.csv.gz'), compression='gzip')

mk_cscc = pd.read_csv(os.path.join(PREV, 'markers_CSCC.csv'))
mk_adc = pd.read_csv(os.path.join(PREV, 'markers_ADC_treat.csv'))
mk_hsil = pd.read_csv(os.path.join(PREV, 'markers_HSIL_Treat.csv')).rename(columns={'cluster': 'raw_cluster'})
mk_hsil['cell_type'] = mk_hsil['broad']
mk = pd.concat([mk_cscc[['cell_type','gene','avg_log2FC']],
                mk_adc[['cell_type','gene','avg_log2FC']],
                mk_hsil[['cell_type','gene','avg_log2FC']]], ignore_index=True)
mk['cell_type'] = mk['cell_type'].replace({'Normal epithelium':'Epithelial','Malignant':'Epithelial'})
mk = mk[mk['cell_type'].isin(TYPES9)]
mk_top = mk.groupby(['cell_type','gene'], as_index=False)['avg_log2FC'].max()
mk_top = mk_top.sort_values(['cell_type','avg_log2FC'], ascending=[True, False]).groupby('cell_type').head(120)
marker_genes = sorted(set(mk_top['gene']) & set(S9.index))
print('marker genes:', len(marker_genes))

mp = [x.strip().upper() for x in open(os.path.join(BASE, 'optimization_v5_hic', 'inputs', 'MP110_genes.txt'), encoding='utf-8') if x.strip()]
mp = sorted(set(g for g in mp if g in set(S9.index)))
print('MP genes in S9:', len(mp))

needed = sorted(set(marker_genes) | set(mp) | {'ITGB1','ARPC1B','ACTR2'})
# Housekeeping/compartment markers used only for QC of the external annotations.
qc_markers = ['CD68','C1QA','C1QB','COL1A1','COL3A1','DCN','LUM','EPCAM','KRT5','KRT14','KRT17','ACTA2','RGS5','PECAM1','VWF','CD3D','CD3E','CD8A','MS4A1','IGKC','JCHAIN','TPSAB1','S100A8','S100A9','CSF3R','MKI67']
needed = sorted(set(needed) | set(qc_markers))
pd.Series(needed).to_csv(os.path.join(DATA, 'needed_genes.txt'), index=False, header=False)
pd.Series(marker_genes).to_csv(os.path.join(DATA, 'deconv_marker_genes.txt'), index=False, header=False)
pd.Series(qc_markers).to_csv(os.path.join(DATA, 'qc_marker_genes.txt'), index=False, header=False)
pd.Series(mp).to_csv(os.path.join(OUT, 'MP_genes_present_in_reference.txt'), index=False, header=False)
print('needed genes written:', len(needed))
print('Done prep')