import os, pandas as pd, numpy as np, openpyxl
OUT=r"C:\Users\miaos\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\v38_work\extref_tables"
mc=pd.read_csv(os.path.join(OUT,"v38_ind_external_niche_matched.csv"))
# load v37 marker module matched p
p=r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v37_high_density\Supplementary_Tables_v37.xlsx"
wb=openpyxl.load_workbook(p, read_only=True, data_only=True)
ws=wb["S18_MarkerModule_Matched"]
hdr=[c.value for c in next(ws.iter_rows(min_row=1,max_row=1))]
rows=list(ws.iter_rows(min_row=2,values_only=True))
m18=pd.DataFrame(rows,columns=hdr)
keep18=["candidate","module","n_controls","observed_diff","control_mean","control_q025","control_q975","empirical_p_greater","empirical_p_less","empirical_p_two_sided","bh_q_within_module_12","empirical_p_two_sided_abs_zero_legacy","bh_q_within_module_12_abs_zero_legacy","bh_q_across_27_matched_controls","bh_q_two_sided_across_51_spatial_matched_controls"]
# load s10 four-stage p
ws10=wb["S10_Spatial_Controls"]; hdr10=[c.value for c in next(ws10.iter_rows(min_row=1,max_row=1))]; s10=pd.DataFrame(list(ws10.iter_rows(min_row=2,values_only=True)),columns=hdr10)
def bh(pv):
    pv=np.asarray(pv,float); n=len(pv); order=np.argsort(pv); q=np.empty(n); prev=1.0
    for rank in range(n-1,-1,-1):
        i=order[rank]; prev=min(prev,pv[i]*n/(rank+1)); q[i]=prev
    return np.clip(q,0,1)
p_deconv=mc['empirical_p_two_sided'].values
p_marker=m18['empirical_p_two_sided'].values
p27=np.concatenate([p_deconv,p_marker])
q27=bh(p27)
q27_deconv=q27[:15]; q27_marker=q27[15:]
p24=s10['empirical_p_two_sided_equal_tailed'].values
p51=np.concatenate([p24,p27]); q51=bh(p51)
q51_deconv=q51[24:39]; q51_marker=q51[39:]
mc['bh_q_across_27_matched_controls']=q27_deconv
mc['bh_q_two_sided_across_51_spatial_matched_controls']=q51_deconv
mc.to_csv(os.path.join(OUT,"v38_S16_Independent_Niche_Matched.csv"),index=False)
# update marker module q columns
m18['bh_q_within_module_12']=bh(m18['empirical_p_two_sided'].values)
m18['bh_q_across_27_matched_controls']=q27_marker
m18['bh_q_two_sided_across_51_spatial_matched_controls']=q51_marker
# drop legacy abs-zero columns for clean supplement
m18=m18.drop(columns=['bh_q_within_module_12_legacy','empirical_p_two_sided_abs_zero_legacy','bh_q_within_module_12_abs_zero_legacy'])
# reorder
m18.to_csv(os.path.join(OUT,"v38_S18_MarkerModule_Matched.csv"),index=False)
# update S10 51 q column with new q51 for 24 four-stage rows
s10['bh_q_two_sided_across_51_spatial_matched_controls']=q51[:24]
s10.to_csv(os.path.join(OUT,"v38_S10_Spatial_Controls.csv"),index=False)
print("deconv p<0.05:", mc.loc[mc.empirical_p_two_sided<0.05,['candidate','neighbor_type','observed_diff','empirical_p_two_sided','bh_q_across_27_matched_controls']].to_string(index=False))
print("marker p<0.05:", m18.loc[m18.empirical_p_two_sided<0.05,['candidate','module','observed_diff','empirical_p_two_sided','bh_q_across_27_matched_controls']].to_string(index=False))
print("27 min q",q27.min(),"51 min q",q51.min())
print("51 q first 24",s10['bh_q_two_sided_across_51_spatial_matched_controls'].min())
print(mc[['candidate','neighbor_type','observed_diff','control_q025','control_q975','empirical_p_two_sided','bh_q_across_27_matched_controls']].round(4).to_string(index=False))
