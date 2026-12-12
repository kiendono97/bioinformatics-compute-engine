import pathlib, json, hashlib, itertools, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import gseapy as gp
from statsmodels.stats.multitest import multipletests
P=pathlib.Path('context_results');P.mkdir(exist_ok=True)
I=pathlib.Path('inputs')
def locate(folder,name):
    hits=list((I/folder).rglob(name));assert len(hits)==1,(folder,name,hits);return hits[0]
def read(folder,name):return pd.read_csv(locate(folder,name))
def write(x,name):pd.DataFrame(x).to_csv(P/name,index=False)
def tidy(d,g):
    d=d.rename(columns={g:'gene'}).dropna(subset=['gene','logFC','t','AveExpr'])
    d=d[np.isfinite(d.t)&np.isfinite(d.logFC)&np.isfinite(d.AveExpr)].copy()
    d.gene=d.gene.astype(str).str.strip().str.upper()
    d=d[d.gene.str.fullmatch(r'[A-Z0-9][A-Z0-9.-]*')&~d.gene.str.fullmatch(r'[0-9]+')]
    return d.sort_values(['AveExpr','gene'],ascending=[False,True],kind='stable').drop_duplicates('gene').set_index('gene')
panels={
'RNA_sensing':['TLR3','IFIH1','DDX58','EIF2AK2','MAVS','TICAM1','TBK1','IRF3'],
'IFN_ISG':['IFIT1','IFIT2','IFIT3','ISG15','MX1','OAS1','OAS2','OAS3','RSAD2','STAT1','STAT2','IRF7','CXCL10'],
'ATF4_ISR':['ATF4','DDIT3','ASNS','TRIB3','CHAC1','ATF3','SLC7A11','PSAT1','PHGDH','PPP1R15A'],
'IRE1_XBP1':['ERN1','XBP1','DNAJB9','EDEM1','EDEM2','SEC61A1','PDIA6'],
'ATF6_chaperones':['ATF6','HSPA5','HSP90B1','CALR','CANX','PDIA4','HERPUD1'],
'PPP1_regulators':['PPP1R12C','PPP1R12A','PPP1R12B','PPP1R15A','PPP1R15B','PPP1CA','PPP1CB','PPP1CC','EIF2S1','EIF2AK2','EIF2AK3','EIF2AK4','EIF2AK1','EIF2B1','EIF2B2','EIF2B3','EIF2B4','EIF2B5'],
'actin':['ACTB','ACTG1','CFL1','CFL2','PFN1','PFN2','CAPG','CAPZA1','CAPZB','LIMK1','LIMK2','SSH1','SSH2','ARPC2','VASP','DSTN'],
'differentiation':['KRT1','KRT10','IVL','FLG','LOR','TGM1','DSG1','SPINK5','ZNF750','KLF4']}
D={'cGSN_OE':tidy(read('oe','DE_all.csv'),'gene'),'ZNF750_KD':tidy(read('znf','primary_all.csv'),'symbol'),'polyIC':tidy(read('pic','primary_all.csv'),'symbol')}
D['polyIC_labelmatched']=tidy(read('pic','label_matched_sensitivity_all.csv'),'symbol')
if (I/'refit').exists():
    for path in sorted((I/'refit').glob('*_all.csv')):
        D[path.stem.removesuffix('_all')]=tidy(pd.read_csv(path),'gene')
# Fixed primary universe and identical Hallmark sets; no mixing sample matrices across studies.
primary=['cGSN_OE','ZNF750_KD','polyIC']
universe=sorted(set.intersection(*(set(D[k].index) for k in primary)))
(P/'common_universe.txt').write_text('\n'.join(universe)+'\n')
gmt=pathlib.Path('hallmark.gmt');sets={}
for l in gmt.read_text().splitlines():
    a=l.split('\t');sets[a[0]]=a[2:]
assert len(sets)==50
(P/'hallmark_sha256.txt').write_text(hashlib.sha256(gmt.read_bytes()).hexdigest())
def enrich(d,sets,univ,name,family):
    rank=d.loc[d.index.intersection(univ),'t'].sort_values(ascending=False)
    gs={k:sorted(set(v)&set(rank.index)) for k,v in sets.items()}
    gs={k:v for k,v in gs.items() if 5<=len(v)<=500}
    if not gs:return []
    res=gp.prerank(rnk=rank.reset_index(),gene_sets=gs,min_size=5,max_size=500,permutation_num=2000,seed=20261213,threads=2,outdir=None,verbose=False).res2d
    res['context']=name;res['family']=family;res['rank_universe_n']=len(rank);res['gene_set_n']=res.Term.map(lambda x:len(gs[x]))
    return res.to_dict('records')
gsea=[]
for k,d in D.items():
    u=universe if set(universe).issubset(d.index) else sorted(set(universe)&set(d.index))
    gsea+=enrich(d,sets,u,k,'Hallmark_common_or_intersection')
    gsea+=enrich(d,panels,u,k,'Targeted_common_or_intersection')
    if k in primary:gsea+=enrich(d,sets,d.index,k,'Hallmark_full_native_sensitivity')
write(gsea,'gsea.csv')
# Comparison descriptive, never gene-wise independent p-values. All intersections recorded.
co=[];tg=[]
for a,b in itertools.combinations(D,2):
    j=D[a][['logFC','t']].join(D[b][['logFC','t']],lsuffix='_a',rsuffix='_b',how='inner').dropna()
    for pn,gs in [('genome',list(j.index))]+list(panels.items()):
        z=j.loc[j.index.intersection(gs)];n=len(z)
        if n<3:continue
        co.append(dict(a=a,b=b,panel=pn,n=n,rho_logFC=spearmanr(z.logFC_a,z.logFC_b).statistic,rho_t=spearmanr(z.t_a,z.t_b).statistic,same_direction=(np.sign(z.logFC_a)==np.sign(z.logFC_b)).mean(),scope='descriptive across genes; correlated genes; no naive correlation p'))
write(co,'concordance.csv')
for k,d in D.items():
    for g in sorted(set(sum(panels.values(),[])+['GSN','IFNB1','KDM1A','RCOR1','YBX1'])):
        if g in d.index:
            r=d.loc[g];tg.append(dict(context=k,gene=g,logFC=r.logFC,t=r.t,p=r.get('P.Value'),FDR=r.get('adj.P.Val'),AveExpr=r.AveExpr))
        else:tg.append(dict(context=k,gene=g,scope='not observed/eligible'))
write(tg,'targets.csv')
# Clone sensitivity on saved target-expression matrix, genome-wide if refit provides it.
x=read('oe','target_expression.csv').set_index('gsm')
if (I/'refit'/'clone_expression.csv').exists():
    x=pd.read_csv(I/'refit'/'clone_expression.csv',index_col=0)
    x=x.T
g=x.index.str.startswith('clone');assert g.sum()==4 and (~g).sum()==2
loo=[];panel_loo=[]
for gene in x:
    y=x[gene].astype(float);full=y[g].mean()-y[~g].mean()
    for i,clone in enumerate(x.index):
        ok=np.arange(len(x))!=i
        eff=y[g&ok].mean()-y[(~g)&ok].mean()
        loo.append(dict(gene=gene,removed=clone,full_logFC=full,loo_logFC=eff,same_direction=np.sign(eff)==np.sign(full)))
write(loo,'clone_loo.csv')
for p,gs in panels.items():
    genes=x.columns.intersection(gs)
    if len(genes)<3:continue
    z=x[genes].apply(lambda y:(y-y.mean())/y.std(ddof=1)).mean(axis=1)
    for i,clone in enumerate(['none']+list(x.index)):
        ok=np.ones(len(x),dtype=bool) if i==0 else np.arange(len(x))!=i-1
        panel_loo.append(dict(panel=p,n_genes=len(genes),removed=clone,mean_difference=z[g&ok].mean()-z[(~g)&ok].mean()))
write(panel_loo,'clone_panel_loo.csv')
# Six samples: no high-dimensional model, no claimed interaction. Pair labels explicitly sensitivity only.
iso=read('iso','sample_table.csv')
assert len(iso)==6 and iso.gsm.nunique()==6
iso['pair']=iso.title.str.extract(r'([123])$')
assert (pd.crosstab(iso.pair,iso.group)==1).all().all()
iso['ratio_low_support']=(iso.c_reads<10)|(iso.p_reads<10)
effects=[];assoc=[]
for eps in [.01,.1,1]:
    iso['ratio']=np.log2((iso.cGSN+eps)/(iso.pGSN+eps))
    for v in ['cGSN','pGSN','total','P0','P1','ratio']:
        z=iso[v] if v=='ratio' else np.log2(iso[v]+eps)
        for out in ['IFN_score','PRR_score','ISR_score','diff_score','IFNB1','PPP1R12C']:
            if out not in iso:continue
            y=iso[out] if out.endswith('_score') else np.log2(iso[out]+.1)
            for subset,mask in [('all',np.ones(len(iso),dtype=bool)),('adequate_ratio_support',~iso.ratio_low_support.to_numpy())]:
                if mask.sum()<3:continue
                a=z.to_numpy()[mask];b=y.to_numpy()[mask]
                if not np.all(np.isfinite(a+b)) or np.std(a)==0 or np.std(b)==0:continue
                rho=spearmanr(a,b).statistic
                X=np.column_stack([np.ones(mask.sum()),(iso.group=='polyIC').to_numpy()[mask],iso.diff_score.to_numpy()[mask]])
                df=mask.sum()-np.linalg.matrix_rank(X)
                adj=np.nan
                if df>=3 and out!='diff_score':
                    u=a-X@np.linalg.lstsq(X,a,rcond=None)[0];w=b-X@np.linalg.lstsq(X,b,rcond=None)[0]
                    if np.std(u)>1e-8 and np.std(w)>1e-8:adj=spearmanr(u,w).statistic
                assoc.append(dict(eps=eps,variable=v,outcome=out,subset=subset,n=mask.sum(),rho=rho,adjusted_rho=adj,residual_df=df,scope='exploratory; n=6, treatment and differentiation confounded; no p or interaction'))
        for pair,s in iso.groupby('pair'):
            ind=s.index; t=ind[s.group=='polyIC'][0];c=ind[s.group=='control'][0]
            effects.append(dict(eps=eps,pair=pair,variable=v,log2_difference=z.loc[t]-z.loc[c],low_support=bool(s.ratio_low_support.any())))
write(assoc,'isoform_associations.csv');write(effects,'isoform_label_matched_effects.csv')
write(iso,'isoform_qc.csv')
(P/'LIMITATIONS.txt').write_text('GSE36588: 4 OE, 2 vector clones, 11 arrays; omit-one-control leaves one control, descriptive only. GSEA gene-set permutation on moderated t rankings; not phenotype permutation, FDR per family/run, low p can be reported as <1/2000 not zero. Representative probe highest AveExpr, not strongest p. Gene-level vs isoform expression distinct. GSE129346 donor pairing by label only, no formal interaction; small residual df, no predictive comparison. Cross-study correlation is descriptive, no causal inference. IFN signatures do not demonstrate IFN secretion; phosphatase transcript abundance does not demonstrate activity.\n')
print(pd.DataFrame(co).query("panel == 'genome'").to_string(index=False))
print(pd.DataFrame(gsea)[['context','family','Term','NES','FDR q-val']].to_string(index=False))
