import pandas as pd,numpy as np,gseapy as gp,pathlib,itertools
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
P=pathlib.Path("out")
def load(p):
 d=pd.read_csv(p).dropna(subset=['gene','t','logFC','AveExpr'])
 d.gene=d.gene.astype(str).str.upper().str.strip()
 d=d[d.gene.str.fullmatch(r'[A-Z0-9][A-Z0-9.-]*')&~d.gene.str.fullmatch(r'[0-9]+')]
 return d.sort_values('AveExpr',ascending=False).drop_duplicates('gene').set_index('gene')
D={k:load(p) for k,p in {'cGSN_OE':'old/inputs/refit/cGSN_OE_refit_all.csv','ZNF750_KD':'old/inputs/refit/ZNF750_KD_refit_all.csv','KLF4_KD':'old/inputs/refit/KLF4_KD_all.csv','ZNF750_KD_polyIC':'out/primary_all.csv','ZNF750_KD_polyIC_sensitivity':'out/sensitivity_all.csv'}.items()}
u=set.intersection(*(set(d.index) for d in D.values()))
sets={a[0]:a[2:] for a in (l.split('\t') for l in pathlib.Path('hallmark.gmt').read_text().splitlines())};assert len(sets)==50
panels={'IFN_ISG':'IFIT1 IFIT2 IFIT3 ISG15 MX1 OAS1 OAS2 OAS3 RSAD2 STAT1 STAT2 IRF7 CXCL10'.split(),'RNA_sensing':'TLR3 IFIH1 DDX58 EIF2AK2 MAVS TICAM1 TBK1 IRF3'.split(),'ATF4_ISR':'ATF4 DDIT3 ASNS TRIB3 CHAC1 ATF3 SLC7A11 PSAT1 PHGDH PPP1R15A'.split(),'NFkB_targets':'NFKBIA TNFAIP3 IL6 CXCL8 CCL20 CXCL1 CXCL2 CCL5 IL36G TNF ICAM1 PTGS2'.split(),'PP1_regulators':'PPP1R12C PPP1R12A PPP1R12B PPP1R15A PPP1R15B PPP1CA PPP1CB PPP1CC EIF2S1 EIF2AK2 EIF2AK3 EIF2AK4 EIF2AK1 EIF2B1 EIF2B2 EIF2B3 EIF2B4 EIF2B5'.split()}
rows=[];targets=[]
for k,d in D.items():
 for family,ss in [('Hallmark',sets),('targeted',panels)]:
  gs={n:sorted(set(v)&u) for n,v in ss.items()};gs={n:v for n,v in gs.items() if len(v)>=5}
  r=gp.prerank(rnk=d.loc[sorted(u),'t'].sort_values(ascending=False).reset_index(),gene_sets=gs,min_size=5,max_size=500,permutation_num=2000,seed=20261213,threads=2,outdir=None,verbose=False).res2d
  r['context']=k;r['family']=family;r['universe_n']=len(u);rows.extend(r.to_dict('records'))
 for g in sorted(set(sum(panels.values(),[])+['GSN','ZNF750','KLF4','KDM1A','IFNB1','KRT1','KRT10','FLG','IVL','LOR','DSG1','HSPA5','XBP1','ATF6','IL1B','IL23A','IL36A','IL36B'])):
  if g in d.index:
   r=d.loc[g];targets.append(dict(context=k,gene=g,logFC=r.logFC,FDR=r.get('adj.P.Val'),p=r.get('P.Value'),t=r.t,CI_L=r.get('CI.L'),CI_R=r.get('CI.R')))
  else:targets.append(dict(context=k,gene=g))
pd.DataFrame(rows).to_csv(P/'harmonized_gsea.csv',index=False);pd.DataFrame(targets).to_csv(P/'cross_context_targets.csv',index=False)
co=[]
for a,b in itertools.combinations(D,2):
 j=D[a][['logFC','t']].join(D[b][['logFC','t']],lsuffix='_a',rsuffix='_b',how='inner')
 for n,gs in [('genome',list(j.index))]+list(panels.items()):
  z=j.loc[j.index.intersection(gs)]; 
  if len(z)>=3:co.append(dict(a=a,b=b,panel=n,n=len(z),rho=spearmanr(z.logFC_a,z.logFC_b).statistic,sign_agreement=(np.sign(z.logFC_a)==np.sign(z.logFC_b)).mean()))
pd.DataFrame(co).to_csv(P/'concordance.csv',index=False)
(P/'common_universe.txt').write_text('\n'.join(sorted(u))+'\n')
print(pd.DataFrame(rows).loc[lambda x:x.Term.str.contains('INTERFERON|TNFA|INFLAMMATORY|UNFOLDED|ATF4_ISR|RNA_sensing') ,['context','Term','NES','FDR q-val']].to_string(index=False))
print(pd.DataFrame(targets).pivot(index='gene',columns='context',values='logFC').round(3).to_string())
