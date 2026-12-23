"""Verify the archived mutation panels, time-dependent AUCs and revision tables."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pymupdf as pdf
root,fig,sup=map(Path,sys.argv[1:])
def risk(stem):
    return pd.read_csv(root/f'04_riskScore1/03.riskScore_{stem}_riskScore.csv',index_col=0)
tr,te=risk('train_data'),risk('test')
def auc(x,day):
    times=x['OS.time'].values
    event=x.OS.values
    score=x.riskScore.values
    cases=(times<=day)&(event==1)
    controls=times>day
    G=1.
    weights=np.ones(len(x))
    for t in sorted(set(times[times<=day])):
        weights[times==t]=1/G
        G*=1-((times==t)&(event==0)).sum()/(times>=t).sum()
    d=score[cases,None]-score[controls]
    return np.average(((d>0)+.5*(d==0)).mean(axis=1),weights=weights[cases])
for x,expected in [(tr,[.630,.699,.659]),(te,[.653,.645,.661])]:
    v=[auc(x,365*y) for y in (1,3,5)]
    print('AUC',v)
    assert np.allclose(v,expected,atol=.0005)
maf=pd.read_csv(root/'00_rawdata/TCGA-CESC/02_TCGA-CESC.maf',comment='#',sep='\t',usecols=['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification'])
maf['id']=maf.Tumor_Sample_Barcode.str[:16]
maf=maf[maf.Variant_Classification.isin('Frame_Shift_Del Frame_Shift_Ins Splice_Site Translation_Start_Site Nonsense_Mutation Nonstop_Mutation In_Frame_Del In_Frame_Ins Missense_Mutation'.split())]
for hi,letter,expected in [(True,'E',(49,38,13,12)),(False,'F',(108,94,33,37))]:
    p=pdf.open(fig/f'Figure 5/Figure 5{letter}.pdf')
    labels=p[0].get_text().splitlines()
    genes=labels[labels.index('TMB')+1:labels.index('TMB')+16]
    m=maf[maf.id.isin(tr.index[(tr.riskScore>-7.39560973925627)==hi])]
    v=(m.id.nunique(),m[m.Hugo_Symbol.isin(genes)].id.nunique(),*[m[m.Hugo_Symbol==k].id.nunique() for k in ('PIK3CA','TTN')])
    print(letter,v)
    assert v==expected
def table(i):
    return pd.read_excel(sup/f'Supplementary Table S{i}.xlsx',header=1)
for i,n in enumerate([35,33,30,43,16],2):
    t=table(i)
    assert (t.Selected=='Yes').sum()==n
    assert ((t.padj<.05)&(t.NES.abs()>1)).sum()==n
t=table(7)
assert len(t)==t.feature.nunique()==177 and sum(t.BH<.05)==67
assert sum((t.BH<.05)&(t.LOO_MSE<t.null_MSE))==48
t=table(8)
assert len(t)==215 and 'UBA52' in t.gene.values and ((t.Z.abs()>1)&(t['p.adj']<.05)).all()
t=table(9)
assert len(t)==63 and t.cells.sum()==48046 and t[t.type=='Fibroblasts'].cells.sum()==8985
assert len(table(10))==32
print("Revision checks passed")
geo=pd.read_excel(sup/'Supplementary Table S10.xlsx',sheet_name='GEO',header=1)
assert list(np.select([geo.Wilcoxon_BH4<.001,geo.Wilcoxon_BH4<.01,geo.Wilcoxon_BH4<.05],[3,2,1],0))==[3,1,3,3,2,1,2,2]
print("Figure 2 expression significance checks passed")
