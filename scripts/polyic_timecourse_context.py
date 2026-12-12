import pandas as pd,numpy as np,pathlib,itertools
from scipy.stats import spearmanr
P=pathlib.Path("out")
def matrix(p):
 d=pd.read_csv(p,index_col=0);d.index=d.index.astype(str).str.upper().str.strip();return d[~d.index.duplicated()]
def readde(p):
 d=pd.read_csv(p);d=d.rename(columns={'symbol':'gene'}).dropna(subset=['gene','t','logFC','AveExpr']);d.gene=d.gene.astype(str).str.upper().str.strip()
 return d.sort_values('AveExpr',ascending=False).drop_duplicates('gene').set_index('gene')
a=matrix(P/'gene_expression.csv')
# Full Liu author matrix, no filter on KD for rank comparison. Symbols with multiple rows: choose highest average expression across controls only.
raw=pd.read_csv('liu/source.tsv.gz',sep='\t')
lm=pd.read_csv('liu/out/sample_map.csv')
assert len(lm)==6 and lm.GSM.nunique()==6
b=raw.set_index('Gene Symbol')[lm.column].copy();b.columns=lm.GSM;b.index=b.index.astype(str).str.upper().str.strip()
ctl=lm.loc[lm.title.str.startswith('CTLi'),'GSM'].tolist();kd=lm.loc[lm.title.str.startswith('ZNF750i'),'GSM'].tolist();assert len(ctl)==len(kd)==3
b=b.loc[b.index.str.fullmatch(r'[A-Z0-9][A-Z0-9.-]*')];b=b.iloc[np.argsort(-b[ctl].mean(axis=1).to_numpy(),kind='stable')];b=b[~b.index.duplicated()]
sm=pd.read_csv(P/'sample_map.csv')
assert set(sm.gsm)==set(a.columns)
info=pd.concat([sm.assign(study='GSE21260',group=sm.time)[['gsm','study','group','culture']],pd.DataFrame({'gsm':ctl+kd,'study':'GSE248486','group':['CTLi_PIC4']*3+['ZNF750i_PIC4']*3,'culture':'unverified'})],ignore_index=True)
m=pd.read_csv('meng/expression.csv');m=m.dropna(subset=['symbol']);m.symbol=m.symbol.astype(str).str.upper().str.strip();mc=[c for c in m.columns if c.startswith('GSM')];m=m.iloc[np.argsort(-m[mc].mean(axis=1).to_numpy(),kind='stable')].drop_duplicates('symbol').set_index('symbol')[mc]
mm=pd.read_csv('meng/metadata.csv');mg=mm.set_index('geo_accession').loc[mc,'title'];info=pd.concat([info,pd.DataFrame({'gsm':mc,'study':'GSE129346','group':np.where(mg.str.startswith('Control'),'Meng_zero','Meng_PIC2'),'culture':'label_'+mg.str.extract(r'([123])$')[0].to_numpy()})],ignore_index=True)
panels={'differentiation':['KRT1','KRT10','FLG','IVL','LOR','DSG1','TGM1','SPINK5','ZNF750','KLF4'],'basal':['KRT5','KRT14','TP63'],'IFN':['IFIT1','IFIT2','IFIT3','ISG15','MX1','OAS1','OAS3','STAT1','STAT2','IRF7','RSAD2','CXCL10'],'PRR':['TLR3','IFIH1','DDX58','EIF2AK2'],'NFkB_targets':['NFKBIA','TNFAIP3','IL6','CXCL8','CCL20','CXCL1','CXCL2','CCL5','IL36G','TNF','ICAM1','PTGS2'],'ISR':['ATF4','DDIT3','ASNS','TRIB3','CHAC1','ATF3','SLC7A11','PSAT1','PHGDH','PPP1R15A'],'IL36_IL23':['IL36G','IL36A','IL36B','IL36RN','IL1RL2','IL23A','IL12B','IL12A']}
genes=sorted(set(sum(panels.values(),[])+['GSN','IFNB1','PPP1R15B','PPP1R12C','KDM1A','IL1B','DEFB4A','S100A7','S100A8','S100A9']))
scores=[];ranks=[];coverage=[]
for name,matrices in [('Karim_Liu',[a,b]),('Karim_Liu_Meng',[a,b,m])]:
 u=sorted(set.intersection(*(set(x.index) for x in matrices)));(P/(name+'_universe.txt')).write_text('\n'.join(u)+'\n')
 d=pd.concat([x.loc[u] for x in matrices],axis=1).rank(axis=0,pct=True)*100
 for pn,gs in panels.items():
  g=sorted(set(gs)&set(u));coverage.append(dict(universe=name,panel=pn,n=len(g),included=';'.join(g),missing=';'.join(sorted(set(gs)-set(g)))))
  if len(g)<3:continue
  for sample,v in d.loc[g].mean().items():scores.append(dict(universe=name,gsm=sample,panel=pn,mean_percentile=v))
 for g in genes:
  if g in d.index:
   for sample,v in d.loc[g].items():ranks.append(dict(universe=name,gsm=sample,gene=g,percentile=v))
for name,data in [('sample_panel_ranks',scores),('sample_gene_ranks',ranks)]:
 df=pd.DataFrame(data).merge(info,on='gsm',validate='many_to_one');df.to_csv(P/(name+'.csv'),index=False)
 idx='panel' if name=='sample_panel_ranks' else 'gene'
 df.groupby(['universe','study','group',idx]).agg(mean=(df.columns[3],'mean'),median=(df.columns[3],'median'),min=(df.columns[3],'min'),max=(df.columns[3],'max'),n=('gsm','size')).reset_index().to_csv(P/(name+'_summary.csv'),index=False)
pd.DataFrame(coverage).to_csv(P/'panel_coverage.csv',index=False)
D={k:readde(p) for k,p in {'Karim4':P/'h4_all.csv','Karim24':P/'h24_all.csv','Karim24vs4':P/'h24_vs_h4_all.csv','Liu_KD_under_PIC':'liu/out/primary_all.csv','Meng2':'meng/primary_all.csv','Meng2_labelmatched':'meng/label_matched_sensitivity_all.csv'}.items()}
targets=[];co=[]
for k,d in D.items():
 for g in genes:
  if g in d.index:
   r=d.loc[g];targets.append(dict(context=k,gene=g,effect=r.logFC,FDR=r.get('adj.P.Val'),p=r.get('P.Value'),t=r.t,CI_L=r.get('CI.L'),CI_R=r.get('CI.R'),scale='VST' if k.startswith('Karim') else 'log2 expression'))
  else:targets.append(dict(context=k,gene=g))
for k,l in itertools.combinations(D,2):
 j=D[k][['logFC','t']].join(D[l][['logFC','t']],lsuffix='_a',rsuffix='_b',how='inner')
 for p,g in [('genome',list(j.index))]+list(panels.items()):
  z=j.loc[j.index.intersection(g)]
  if len(z)>=3:co.append(dict(a=k,b=l,panel=p,n=len(z),rho=spearmanr(z.logFC_a,z.logFC_b).statistic,same_sign=(np.sign(z.logFC_a)==np.sign(z.logFC_b)).mean()))
pd.DataFrame(targets).to_csv(P/'cross_study_targets.csv',index=False);pd.DataFrame(co).to_csv(P/'contrast_concordance.csv',index=False)
print(pd.DataFrame(targets).pivot(index='gene',columns='context',values='effect').round(3).to_string())
print(pd.read_csv(P/'sample_panel_ranks_summary.csv').to_string(index=False))
(P/'LIMITATIONS.txt').write_text('GSE21260: non-HPV vaginal/foreskin undifferentiated cultures, 4 paired cultures; VST differences not guaranteed log2 fold changes. Liu CTLi already stimulated and lacks untreated CTLi in RNA-seq; not a within-study stimulation contrast. Percentile ranks compare relative expression only, not absolute abundance or activity; platform, source, dose, differentiation and study fully confounded. No cross-study p-values, no causal claim. Meng label pairing unverified.\n')
