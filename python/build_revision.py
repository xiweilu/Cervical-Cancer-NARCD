"""Build revision panels and supplementary tables from recalculated summaries."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import pymupdf as pdf
import openpyxl as xl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

root,src,original,main,supp=map(Path,sys.argv[1:])
for d in (main,supp): d.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'pdf.fonttype':42,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlecolor':'#173754'})
red,blue='#BC3C29','#0072B5'
def read(key):return pd.read_csv(src/(key+'.csv'))
def risk(key):
    return pd.read_csv(root/f'04_riskScore1/03.riskScore_{key}_riskScore.csv',index_col=0).sort_values('riskScore')
tr,te=risk('train_data'),risk('test')
cut=-7.39560973925627
assert sum(te.riskScore<=cut)==65 and sum(tr.riskScore<=cut)==118
def save(f,name):
    target=supp/('Supplementary Figure '+name+'.pdf') if name.startswith('S') else src/(name+'.pdf')
    f.savefig(target,dpi=600)
    plt.close(f)
def book(i,items):
    w=xl.Workbook()
    w.remove(w.active)
    for name,desc,t in items:
        sh=w.create_sheet(name)
        sh.append([desc])
        n=len(t.columns)
        sh.merge_cells(start_row=1,start_column=1,end_row=1,end_column=n)
        sh.append(list(t.columns))
        for row in t.itertuples(index=False,name=None):
            sh.append([None if pd.isna(v) else v for v in row])
        sh.freeze_panes='B3'
        sh.auto_filter.ref=f'A2:{get_column_letter(n)}{len(t)+2}'
        for j,col in enumerate(t,1):
            sh.column_dimensions[get_column_letter(j)].width=max(17,min(62,4+max([len(col)]+[len(v) for v in t[col] if isinstance(v,str)])))
            for k in range(3,len(t)+3):
                c=sh.cell(k,j)
                if isinstance(c.value,float):c.number_format='0.00000E+00' if abs(c.value)<0.001 else '0.000000'
                if k%2:c.fill=PatternFill('solid',fgColor='EDF5FA')
        for k in (1,2):
            sh.row_dimensions[k].height=60 if k==1 else 25
            for c in sh[k]:
                c.font=Font(name='Calibri',size=12 if k==1 else 11,color='FFFFFF',bold=True)
                c.fill=PatternFill('solid',fgColor='193857' if k==1 else '137877')
                c.alignment=Alignment(vertical='center',wrap_text=True)
    w.save(supp/f'Supplementary Table S{i}.xlsx')
def heat(ax,t):
    m=((t-t.mean())/t.std()).T
    im=ax.imshow(m,aspect='auto',vmin=-2,vmax=2,cmap='RdBu_r',interpolation='nearest')
    ax.set(yticks=range(len(m)),yticklabels=m.index,xticks=[])
    bar=ax.inset_axes([0,1.015,1,.034])
    bar.imshow([(te if len(t)==113 else tr).loc[t.index,"riskScore"].gt(cut).astype(int).values],cmap=ListedColormap([blue,red]),aspect='auto',interpolation='nearest')
    bar.axis('off')
    return im
genes=['SIAH2','CDO1','CIRBP','UBA52']
f,ax=plt.subplots(figsize=(8,3.6))
f.subplots_adjust(left=.13,bottom=.18,top=.76,right=.97)
im=heat(ax,te[genes])
ax.set_xlabel('Internal test set in ascending risk order')
f.colorbar(im,ax=ax,label='Gene z score',pad=.035)
f.text(.14,.86,'Low risk   n = 65',color=blue,weight='bold')
f.text(.54,.86,'High risk   n = 48',color=red,weight='bold')
save(f,'S2E')
sc=read('sample_summary')
for key,name in zip(['percent','CIRBP','CDO1','SIAH2','UBA52'],['6E','S4A','S4B','S4C','S4D']):
    f,ax=plt.subplots(figsize=(10,4.5))
    f.subplots_adjust(left=.21,bottom=.15,top=.88,right=.96)
    types=list(sc.type.unique())
    for h,(group,color) in enumerate([('Control',blue),('CC',red)]):
        for i,ct in enumerate(types):
            v=sc.loc[(sc.type==ct)&(sc.group==group),key].dropna()
            y=i+(h-.5)*.36
            ax.scatter(v,y+np.linspace(-.075,.075,len(v)),s=40,c=color,alpha=.82,label=group if not i else None)
            ax.plot(np.median(v),y,'|',ms=14,mew=2,c='black')
    ax.set(yticks=range(9),yticklabels=types,xlabel='Recovered cells per tissue (%)' if key=='percent' else 'log₂(1 + counts per million)')
    ax.set_title('Cell composition by tissue' if key=='percent' else key+' expression by tissue',loc='left',pad=12)
    ax.legend(ncol=2,frameon=False,loc='lower right',bbox_to_anchor=(1,1))
    ax.invert_yaxis()
    ax.grid(axis='x',alpha=.18)
    save(f,name)
screen=[]
for path in sorted((root/'12_SC/04_kc').glob('04.*wilcox_res.csv')):
    t=pd.read_csv(path)[['cell_type','n1','n2','p']]
    t.insert(0,'gene',path.name.split('_')[1].split('wilcox')[0])
    screen.append(t)
screen=pd.concat(screen)
assert len(screen)==34
chat=[]
for label in ['CC','Control']:
    x=pd.read_csv(root/f'12_SC/06_CellChat/{label}/00_cell_cell_communication.csv')
    x=x[(x.pval<.05)&(x.source!=x.target)]
    for role in ['source','target']:
        v=x.loc[x[role]=='Fibroblasts','prob']
        chat.append([label,role,len(v),v.sum()])
assert [r[2] for r in chat]==[58,35,66,26]
book(9,[('Tissue','S9. Percent of recovered cells per tissue. Each gene column contains log2(1 + gene UMIs × 1,000,000 / all UMIs) by tissue and cell type. Blank indicates no recovered cells.',sc),
('Screen','Original descriptive cell screen only. Nominal cell-level P values (n1 CC, n2 control) ignore clustering by sample. Do not use for tissue-level inference.',screen),
('Communication','Fibroblast links to other cell types. Counts and summed probabilities for exported CellChat rows with P < 0.05.',pd.DataFrame(chat,columns=['Group','Role','Rows','SumProbability']))])
xt=read('cell_tests')
book(10,[('Cox','S10. Training set univariate Cox models. PH gives the proportional hazards test P value. BH adjusts the 32 nominal association tests.',read('cox')),
('Scores','Training subset of archived raw xCell enrichment scores. Group medians and rank-sum tests with BH adjustment.',xt),
('Pairs','Spearman correlations within selected cell types. BH adjustment across six pairs.',read('cell_pairs')),
('Genes','Spearman correlations with expression. BH adjustment across 16 pairs.',read('cell_gene')),
('GEO','Four selected genes. Reference groups are normal cervix in GSE9750 and complete responders in GSE56363. limma_BH adjusts across each array. Wilcoxon_BH4 adjusts the four selected gene comparisons within each cohort.',pd.concat([read('GSE9750'),read('GSE56363')]))])
scores=pd.read_csv(root/'07_xcell/00.XCELL_score.csv',index_col=0).T.loc[tr.index,xt.feature]
f,axs=plt.subplots(1,2,figsize=(15,7.8))
f.subplots_adjust(left=.16,right=.985,wspace=.48,bottom=.13,top=.89)
for i,ax in enumerate(axs):
    im=heat(ax,scores.iloc[:,32*i:32*i+32])
    ax.tick_params(labelsize=10)
f.colorbar(im,cax=f.add_axes([.33,.06,.42,.021]),orientation='horizontal',label='Raw enrichment score standardized within cell type')
f.text(.18,.957,'Low risk   n = 118',color=blue,weight='bold',size=14)
f.text(.66,.957,'High risk   n = 52',color=red,weight='bold',size=14)
save(f,'5A')
sel=xt[xt.BH<.05]
assert len(sel)==4
f,axs=plt.subplots(1,4,figsize=(12,4),layout='constrained')
for ax,row in zip(axs,sel.itertuples()):
    for j,(v,color) in enumerate([(scores[row.feature][:118],blue),(scores[row.feature][118:],red)]):
        ax.boxplot(v,positions=[j],widths=.55,patch_artist=True,boxprops={'facecolor':color,'alpha':.65},medianprops={'color':'black'})
    ax.set(xticks=[0,1],xticklabels=['Low','High'])
    ax.set_title(f'{row.feature}\nBH = {row.BH:.4f}')
axs[0].set_ylabel('Raw enrichment score')
save(f,'5B')
for name,key in [('5C','cell_pairs'),('5D','cell_gene')]:
    z=pd.DataFrame(np.eye(4) if name=='5C' else np.zeros((4,4)),index=sel.feature,columns=sel.feature if name=='5C' else genes)
    for a,b,r,p,q in read(key).values:
        z.loc[a,b]=r
        if name=='5C':z.loc[b,a]=r
    f,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
    im=ax.imshow(z,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
    for i,j in np.ndindex(4,4):ax.text(j,i,f'{z.iloc[i,j]:.2f}',ha='center',va='center',color='white' if z.iloc[i,j]>.7 else 'black',size=14)
    ax.set(yticks=range(4),yticklabels=z.index,xticks=range(4))
    ax.set_xticklabels(z.columns,rotation=20,ha='right')
    f.colorbar(im,ax=ax,label='Spearman ρ')
    save(f,name)

for i,key in enumerate(genes+['Risk'],2):
    t=read(key)
    assert len(t)==(185 if key=='CDO1' else 186)
    t['Selected']=((t.padj<.05)&(t.NES.abs()>1)).map({True:'Yes',False:'No'})
    t.loc[t.padj.isna(),'Selected']='Unavailable'
    desc='High vs low risk, training set' if key=='Risk' else 'Spearman ranking for '+key+' in 283 tumors, excluding itself'
    book(i,[(key,f'S{i}. {desc}. KEGG Legacy. Selection requires |NES| > 1 and BH P < 0.05. Blanks indicate unavailable estimates. Leading-edge genes are slash-separated.',t)])
    z=t[t.Selected=='Yes']
    for side in ([1,-1] if key=='Risk' else [0]):
        v=z.head(6) if not side else z[z.NES*side>0]
        title=key if not side else ('High risk' if side>0 else 'Low risk')
        f,ax=plt.subplots(figsize=(8,3 if not side else 4.6),layout='constrained')
        labels=[k[5:].replace('_',' ').capitalize().replace('Ecm ','ECM ').replace('Dna ','DNA ').replace('P450','P450').replace('p450','P450') for k in v.pathway]
        ax.barh(range(len(v)),v.NES,color=np.where(v.NES>0,red,blue),height=.65)
        ax.set(yticks=range(len(v)),yticklabels=labels,xlabel='Normalized enrichment score')
        ax.invert_yaxis()
        ax.axvline(0,c='black',lw=.7)
        ax.set_title(title,loc='left')
        save(f,'4'+('F' if side<0 else 'ABCDE'[i-2]))
def compose(n,rows):
    doc=pdf.open()
    page=doc.new_page(width=1100,height=sum(h for h,_ in rows)+10)
    y=5
    for height,items in rows:
        width=1090/len(items)
        for j,key in enumerate(items):
            x=5+j*width
            code=str(n)+key
            p=src/(code+'.pdf')
            if n==6 and key!='E' or code in ['4G','5E','5F']:
                k=8 if n==6 else n
                p=original/f'Figure {k}/Figure {k}{key}.pdf'
            with pdf.open(p) as panel:
                clip=None
                if code=='4G':
                    clip=pdf.Rect()
                    for _,bounds in panel[0].get_bboxlog():clip.include_rect(bounds)
                    clip=(clip+(-6,-6,6,6)) & panel[0].rect
                page.show_pdf_page(pdf.Rect(x+23,y+7,x+width-6,y+height-8),panel,0,clip=clip)
            page.insert_text((x+3,y+21),key,fontname='hebo',fontsize=20)
        y+=height
    doc.save(main/f'Figure {n}.pdf',garbage=4,deflate=True)
    doc.close()
compose(4,[(215,'AB'),(215,'CD'),(315,'EF'),(670,'G')])
compose(6,[(364,'AB'),(385,'CD'),(425,'E')])
drug=read('drug_tests')
book(7,[('Response','S7. Exploratory predictions by GDSC2 screen ID. High and low denote group medians in model units. Wilcoxon rank-sum P and BH across evaluable screens. LOO_MSE gives tuning error and null_MSE uses the remaining lines’ mean. No patient response was measured.',drug)])
assert sum(drug.BH<.05)==67
f,axs=plt.subplots(1,2,figsize=(12,3.6),layout='constrained')
for keep,color,lab in [(True,blue,'Lower tuning error'),(False,red,'No improvement')]:
    t=drug[(drug.LOO_MSE<drug.null_MSE)==keep]
    for ax,x in zip(axs,[t.high-t.low,t.LOO_MSE/t.null_MSE]):
        ax.scatter(x,-np.log10(t.BH),label=lab,s=20,c=color,alpha=.7)
for ax,x,title in zip(axs,[0,1],['Median prediction difference (high − low)','Tuning MSE / mean-only MSE']):
    ax.axvline(x,ls=':',c='gray')
    ax.axhline(-np.log10(.05),ls='--',c='gray')
    ax.set(xlabel=title,ylabel='−log₁₀(BH-adjusted P)')
axs[0].legend(frameon=False,fontsize=9,loc='lower center',bbox_to_anchor=(.5,1),ncol=2)
save(f,'5G')
compose(5,[(532,'A'),(288,'B'),(328,'CD'),(347,'EF'),(296,'G')])
