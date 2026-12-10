"""Study-local exploratory expression models. Never pool raw TPM across studies."""
import sys,json,pathlib,itertools,os
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'codex_eight_geo_20261210'))
from common import *
a=sys.argv[1];out=pathlib.Path('report');out.mkdir(exist_ok=True);cfg=config(a)
raw_genes=json.load(open('reference/genes.json'))
aliases={'LORICRIN':'LOR'} # NCBI Gene 4014 / HGNC:6663; GENCODE v47 ENST00000368742.4.
genes={t:aliases.get(g,g) for t,g in raw_genes.items()}
required=set(CANDIDATES+MARKERS+['FOXC1','GSN']);assert required<=set(genes.values()),'Requested feature absent from annotation: '+str(required-set(genes.values()))
save(dict(aliases=aliases,source='https://www.ncbi.nlm.nih.gov/gene/4014/',requested_features={g:[t for t,x in genes.items() if x==g] for g in sorted(required)},note='A missing symbol is an error, never silently reported as zero. LORICRIN retains requested output label LOR.'),out/'gene_annotation_audit.json')
cls=dict(l.strip().split('\t') for l in open('reference/classification.tsv'))
rows=[];qcs=[];missing=[];tx=[]
for s in cfg['samples']:
 matches=list(pathlib.Path('samples').glob('**/'+s['gsm']+'/quant/quant.sf'))
 if len(matches)!=1:missing.append(s['gsm']);continue
 f=matches[0];q=pd.read_csv(f,sep='\t');assert abs(q.TPM.sum()-1e6)<5
 q['gene']=q.Name.map(genes);q['class']=q.Name.map(cls);q['gsm']=s['gsm']
 tx.append(q.loc[q['class'].notna()]);rec={k:v for k,v in s.items() if k not in ['srx','characteristics']}
 for measure,column in [('TPM','TPM'),('counts','NumReads')]:
  vals=q.groupby('gene')[column].sum();isos=q.groupby('class')[column].sum()
  for gene in CANDIDATES+MARKERS+['FOXC1','GSN']:rec[gene+'_'+measure]=vals.get(gene,0.)
  for iso in ISO:rec[iso+'_'+measure]=isos.get(iso,0.)
 assert np.isclose(sum(rec[i+'_TPM'] for i in ISO),rec['GSN_TPM'])
 rows.append(rec);qc=json.load(open(f.parent.parent/'qc.json'));meta=qc['salmon']
 qcs.append(dict(gsm=s['gsm'],percent_mapped=meta['percent_mapped'],num_processed=meta['num_processed'],num_mapped=meta['num_mapped'],library_types=str(meta.get('library_types')),low_mapping=qc['low_mapping'],low_depth=qc['low_depth'],layout=qc['layout'],GSN_TPM=rec['GSN_TPM']))
# Keep report-level QC self-contained; full fastp JSON/HTML remain in sample artifacts.
for item in qcs:
 f=next(pathlib.Path('samples').glob('**/'+item['gsm']+'/qc.json'));raw=json.load(open(f));metrics=raw.get('raw_qc',[])
 bases=sum(x['total_bases'] for x in metrics)
 item.update(raw_reads=sum(x['total_reads'] for x in metrics) if metrics else np.nan,raw_bases=bases if metrics else np.nan,
 q20_rate=sum(x['q20_bases'] for x in metrics)/bases if bases else np.nan,q30_rate=sum(x['q30_bases'] for x in metrics)/bases if bases else np.nan,
 gc_rate=sum(x['gc_content']*x['total_bases'] for x in metrics)/bases if bases else np.nan,
 declared_layout=raw.get('declared_layout',raw['layout']),archive_layout_mismatch=raw.get('archive_layout_mismatch',False),
 single_end_fragment_distribution=raw.get('single_end_fragment_distribution',''))
# Audit actual encoded quality profiles; preserve encoded rates without overstating instrument quality.
quality_audits=[]
for item in qcs:
 folder=next(pathlib.Path('samples').glob('**/'+item['gsm']+'/qc.json')).parent;issues=[];profiles=[]
 for fp in folder.glob('*.fastp.json'):
  fq=json.load(open(fp));summary=fq['summary']['before_filtering']
  for name in ['read1_before_filtering','read2_before_filtering']:
   if name not in fq:continue
   curve=fq[name]['quality_curves']['mean'];low=min(curve);high=max(curve)
   profiles.append(dict(file=fp.name,read=name,mean_quality_min=low,mean_quality_max=high))
   if high>50:issues.append('encoded mean quality exceeds expected Illumina range; encoding unresolved')
   if abs(low-30)<1e-4 and abs(high-30)<1e-4 and summary['q30_rate']>.999999:issues.append('near-uniform Q30 profile; empirical base quality is not recoverable from these values')
 if not profiles:issues.append('per-cycle quality profile unavailable')
 item['encoded_q20_rate']=item['q20_rate'];item['encoded_q30_rate']=item['q30_rate']
 item['quality_scores_interpretable']=not issues;item['quality_score_status']='; '.join(sorted(set(issues))) or 'no encoding anomaly detected by this audit'
 if issues:item['q20_rate']=item['q30_rate']=np.nan
 quality_audits.append(dict(gsm=item['gsm'],issues=sorted(set(issues)),profiles=profiles,note='Encoding/shape audit is not proof of instrument calibration. Uniform values do not by themselves identify SRA Lite.'))
save(quality_audits,out/'quality_encoding_audit.json')
d=pd.DataFrame(rows);assert len(d)>0,'No sample quantifications available'
if a=='GSE76647':d['cell_group']=d['group']+'_'+d['treatment']
d.to_csv(out/'expression_TPM_estimated_counts.csv',index=False);pd.concat(tx).to_csv(out/'GSN_transcripts.csv',index=False)
qc=pd.DataFrame(qcs);qc.to_csv(out/'sample_QC.csv',index=False)
features=ISO+CANDIDATES+MARKERS+['FOXC1','GSN']
expr=np.log2(d[[x+'_TPM' for x in features]].astype(float).values+.1)
if len(d)>2:
 centered=expr-expr.mean(0);u,sv,v=np.linalg.svd(centered,full_matrices=False)
 pd.DataFrame(dict(gsm=d.gsm,PC1=u[:,0]*sv[0],PC2=u[:,1]*sv[1])).to_csv(out/'PCA.csv',index=False)
 dist=np.sqrt(np.sum(centered**2,axis=1));med=np.median(dist);mad=np.median(abs(dist-med))
 pd.DataFrame(dict(gsm=d.gsm,distance=dist,robust_outlier=dist>med+3*max(mad,1e-8))).to_csv(out/'outlier_flags.csv',index=False)
# Correlation subsets preserve tissue and RNA fraction. Repeated donor conditions are never independent n.
subsets=[]
if a=='GSE107871':
 for tissue in sorted(d.tissue.unique()):
  for disease in ['PP','PN']:subsets.append((tissue+'_'+disease+'_NN',d[(d.tissue==tissue)&d.group.isin([disease,'NN'])],True,['group']))
elif a=='GSE110014':
 for frac in ['total','polysome']:subsets.append((frac,d[d.fraction==frac],False,['treatment']))
else:subsets=[('all',d,a not in ['GSE201094','GSE73305','GSE35468'],['cell_group'] if a=='GSE76647' else ['group'])]
cor=[];lodo=[];rng=np.random.default_rng(20261210)
def ci_r(r,n,k=0):
 if n-k<=3 or not np.isfinite(r) or abs(r)>=1:return (np.nan,np.nan)
 z=np.arctanh(r);delta=1.96/np.sqrt(n-k-3);return tuple(np.tanh([z-delta,z+delta]))
def relation(x,y,method):
 if min(np.std(x),np.std(y))<1e-10:return np.nan,np.nan
 r,p=(stats.pearsonr(x,y) if method=='Pearson' else stats.spearmanr(x,y));return float(r),float(p)
for label,z,infer,covs in subsets:
 n=len(z);X=np.ones((n,1))
 for c in covs:
  v=pd.get_dummies(z[c],drop_first=True,dtype=float).values
  if v.size:X=np.column_stack([X,v])
 rank=np.linalg.matrix_rank(X) if n else 0;df=n-rank-1
 for iso,tf in itertools.product(ISO,CANDIDATES):
  x=np.log2(z[iso+'_TPM'].astype(float).values+.1);y=np.log2(z[tf+'_TPM'].astype(float).values+.1)
  for method in ['Pearson','Spearman']:
   r,p=relation(x,y,method) if n>=3 else (np.nan,np.nan)
   ok=infer and n>=6;lo,hi=ci_r(r,n) if ok and method=='Pearson' else (np.nan,np.nan)
   if ok and method=='Spearman' and np.isfinite(r):
    idx=rng.integers(0,n,(1000,n));bx=stats.rankdata(x[idx],axis=1);by=stats.rankdata(y[idx],axis=1)
    bx-=bx.mean(axis=1,keepdims=True);by-=by.mean(axis=1,keepdims=True)
    denom=np.sqrt((bx*bx).sum(axis=1)*(by*by).sum(axis=1));valid=denom>0
    bs=(bx[valid]*by[valid]).sum(axis=1)/denom[valid]
    if len(bs)>500:lo,hi=np.quantile(bs,[.025,.975])
   cor.append(dict(subset=label,isoform=iso,candidate=tf,method=method,n=n,df=n-2,r=r,p=p if ok else np.nan,ci_low=lo,ci_high=hi,inference='sample-level exploratory' if ok else 'descriptive: nonindependent or insufficient n'))
  if infer and df>=5 and np.isfinite(x).all() and np.isfinite(y).all():
   xr=x-X@np.linalg.lstsq(X,x,rcond=None)[0];yr=y-X@np.linalg.lstsq(X,y,rcond=None)[0];r,_=relation(xr,yr,'Pearson');p=2*stats.t.sf(abs(r)*np.sqrt(df/max(1-r*r,1e-15)),df) if np.isfinite(r) else np.nan
   lo,hi=ci_r(r,n,rank-1)
   cor.append(dict(subset=label,isoform=iso,candidate=tf,method='partial_Pearson',n=n,df=df,r=r,p=p,ci_low=lo,ci_high=hi,covariates=','.join(covs),inference='sample-level exploratory'))
  else:cor.append(dict(subset=label,isoform=iso,candidate=tf,method='partial_Pearson',n=n,df=df,r=np.nan,p=np.nan,reason='requires independent units and residual df >= 5'))
  donors=[x for x in z.donor.unique() if x]
  if len(donors)>=3:
   for donor in donors:
    zz=z[z.donor!=donor];r,_=relation(np.log2(zz[iso+'_TPM'].astype(float)+.1),np.log2(zz[tf+'_TPM'].astype(float)+.1),'Pearson')
    lodo.append(dict(subset=label,omitted_donor=donor,isoform=iso,candidate=tf,r=r,n=len(zz),inference='descriptive sensitivity'))
c=pd.DataFrame(cor);c['BH_FDR']=np.nan
for _,idx in c.groupby(['subset','method']).groups.items():
 ix=[i for i in idx if np.isfinite(c.loc[i,'p'])]
 if ix:c.loc[ix,'BH_FDR']=multipletests(c.loc[ix,'p'],method='fdr_bh')[1]
c.to_csv(out/'correlations.csv',index=False);pd.DataFrame(lodo).to_csv(out/'leave_one_donor_out_correlations.csv',index=False)
# Contrasts in log2(TPM+.1); paired contrasts use identified donor, unknown donor never invented.
effects=[];sens=[]
def contrast(label,z,ref,test,field='group',paired=False,infer=True):
 for feature in features+['cGSN_usage','pGSN_usage']:
  if feature.endswith('_usage'):
   iso=feature.removesuffix('_usage');total=sum(z[k+'_TPM'].astype(float) for k in ISO)
   vals=np.log2((z[iso+'_TPM'].astype(float)+.1)/(total-z[iso+'_TPM'].astype(float)+.1));scale='log2 isoform odds; pseudocount .1'
  else:vals=np.log2(z[feature+'_TPM'].astype(float)+.1);scale='log2(TPM+.1)'
  zz=z.assign(value=vals);xx=zz[zz[field]==ref];yy=zz[zz[field]==test];p=lo=hi=se=np.nan
  if not len(xx) or not len(yy):continue
  if paired:
   m=xx[['donor','value']].merge(yy[['donor','value']],on='donor',validate='one_to_one');delta=m.value_y-m.value_x;n=len(m);df=n-1;effect=delta.mean()
   if infer and n>=3:
    se=delta.std(ddof=1)/np.sqrt(n);lo,hi=effect+np.array([-1,1])*stats.t.ppf(.975,df)*se;p=stats.ttest_1samp(delta,0).pvalue
   for donor in m.donor:
    sens.append(dict(contrast=label,feature=feature,omitted_donor=donor,effect=delta[m.donor!=donor].mean(),n_pairs=len(m)-1,paired=True,inference='descriptive'))
  else:
   x=xx.value.values;y=yy.value.values;effect=y.mean()-x.mean();df=np.nan
   if infer and min(len(x),len(y))>=2:
    vx=x.var(ddof=1)/len(x);vy=y.var(ddof=1)/len(y);se=np.sqrt(vx+vy)
    if se>0:
     df=(vx+vy)**2/(vx*vx/(len(x)-1)+vy*vy/(len(y)-1));lo,hi=effect+np.array([-1,1])*stats.t.ppf(.975,df)*se;p=stats.ttest_ind(y,x,equal_var=False).pvalue
  if not paired:
   known=[v for v in zz.donor.unique() if v]
   if len(known)>=3:
    for donor in known:
     xr=xx.loc[xx.donor!=donor,'value'];yt=yy.loc[yy.donor!=donor,'value']
     if len(xr) and len(yt):sens.append(dict(contrast=label,feature=feature,omitted_donor=donor,effect=yt.mean()-xr.mean(),n_reference=len(xr),n_test=len(yt),paired=False,inference='descriptive'))
  effects.append(dict(contrast=label,feature=feature,reference=ref,test=test,n_reference=len(xx),n_test=len(yy),paired=paired,effect=effect,scale=scale,ci_low=lo,ci_high=hi,p=p,df=df,inference='exploratory sample-level model' if np.isfinite(p) else 'descriptive'))
if a=='GSE201094':contrast('diff_vs_basal',d,'basal','diff',paired=True)
elif a in ['GSE73305','GSE35468']:
 ref='UD' if a=='GSE73305' else 'd0'
 for t in d.group.unique():
  if t!=ref:contrast(t+'_vs_'+ref,d,ref,t,infer=False)
elif a=='GSE228631':
 for t in d.group.unique():
  if t!='Basal':contrast(t+'_vs_Basal',d,'Basal',t)
elif a=='GSE107871':
 for tissue in d.tissue.unique():
  z=d[d.tissue==tissue]
  for t in ['PP','PN']:contrast(tissue+'_'+t+'_vs_NN',z,'NN',t)
  contrast(tissue+'_PP_vs_PN_paired',z,'PN','PP',paired=True)
elif a=='GSE76647':
 for group in d.group.unique():contrast(group+'_FOXC1_KD',d[d.group==group],'control','FOXC1_KD',field='treatment')
 for treatment in d.treatment.unique():contrast(treatment+'_differentiation',d[d.treatment==treatment],'basal','diff')
elif a=='GSE110014':
 for frac in d.fraction.unique():contrast(frac+'_YBX1_KD',d[d.fraction==frac],'control','YBX1_KD',field='treatment',infer=False)
e=pd.DataFrame(effects,columns=['contrast','feature','reference','test','n_reference','n_test','paired','effect','scale','ci_low','ci_high','p','df','inference']);e['BH_FDR']=np.nan
for _,idx in e.groupby('contrast').groups.items():
 ix=[i for i in idx if np.isfinite(e.loc[i,'p'])]
 if ix:e.loc[ix,'BH_FDR']=multipletests(e.loc[ix,'p'],method='fdr_bh')[1]
e.to_csv(out/'effects_and_usage.csv',index=False);pd.DataFrame(sens).to_csv(out/'leave_one_donor_out_effects.csv',index=False)
limits=['TPM models are exploratory, not negative-binomial count DE or proof of transcriptional causation. Counts are Salmon estimated fragment counts.','Strict protein matching retains alternate protein/coding/noncoding transcripts as unclassified. RNA expression does not establish secretion or protein concentration.','No raw TPM pooled between studies. Salmon full-transcriptome index has no genome decoys; low mapping and isoform ambiguity require caution.','FDR families: all 30 candidate/isoform tests within subset and method; effects across reported features within contrast.','Spearman CI uses seeded 1000-resample percentile bootstrap; Pearson and partial CI use Fisher approximation.','Encoded Q20/Q30 are kept separately; uninterpretable high or uniform quality profiles are flagged and valid-rate fields left missing. No automatic outlier removal; QC flags accompany all primary estimates. PCA/outlier distances use only the reported candidate, isoform and marker feature panel, not a genome-wide matrix.','Unknown donor identity prevents donor-level population claims and leave-one-donor-out. Replicate labels are not donor labels.']
if a=='GSE201094':limits+=['Effective single-read archive: original paired FASTQs are listed, but public normalized SRA lacks usable mate association. Estimated counts and junction counts use archived read identifiers; both original ends may count separately.','Only 3 donor pairs. Paired t CI/p values are fragile; across-condition correlations and LODO descriptive. Usage uses log2 isoform odds with .1 pseudocount, not dedicated DTU.']
if a=='GSE228631':limits+=['Pooled neonatal cells; experimental replicate is not a named donor. Partial correlations adjust categorical treatment/time group, minimum residual df 5.']
if a=='GSE76647':limits+=['Deposited BAM-derived sequences may already be aligned/preprocessed and do not establish completeness of the original raw library. Short reads and unresolved encoded qualities limit isoform certainty. Shuffled FASTA input is used for sequence-based Salmon inference.','Partial correlations adjust the four group-by-FOXC1-treatment cell groups, including their interaction; minimum residual df 5.']
if a=='GSE110014':limits+=['One total-RNA library per condition, two polysome libraries; all perturbation effects descriptive, no translational-efficiency significance.']
if a in ['GSE73305','GSE35468']:limits+=['One library per timepoint; timepoints do not supply biological replication. No inferential p values or confidence intervals.']
junction_missing=[s['gsm'] for s in cfg['samples'] if (a=='GSE201094' or os.environ.get('REQUIRE_JUNCTIONS')=='true') and not list(pathlib.Path('samples').glob('**/'+s['gsm']+'/junction_read_support.json'))]
status=dict(junction_missing=junction_missing,accession=a,expected=len(cfg['samples']),observed=len(d),missing=missing,low_mapping_samples=qc.loc[qc.low_mapping,'gsm'].tolist(),status='complete' if not missing and not junction_missing else 'partial',limitations=limits)
save(status,out/'status.json')
(out/'BAO_CAO_VI.md').write_text(f'# {a}\n\nĐã định lượng {len(d)}/{len(cfg["samples"])} mẫu. Trạng thái: {status["status"]}.\n\nCác bảng expression, QC, effects, correlations và độ nhạy kèm theo là kết quả thực của từng nghiên cứu. Cần đọc cột inference và QC trước khi diễn giải.\n\n'+ '\n'.join('- '+l for l in limits)+'\n')
print(json.dumps(status),flush=True)
if missing or junction_missing:sys.exit(2)
