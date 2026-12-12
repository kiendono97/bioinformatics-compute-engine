import csv,gzip,json,os,pathlib,re,subprocess,sys,urllib.parse,urllib.request,hashlib,time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
P=pathlib.Path('out');P.mkdir(exist_ok=True)
IDS=['GSE248486','GSE78725','GSE201094','GSE129346','GSE228631']
C={'ENST00000373823.7':'cGSN_P0','ENST00000432226.7':'cGSN_P1','ENST00000373818.8':'pGSN_P2'}
PANELS={'IFN':['IFIT1','IFIT2','IFIT3','ISG15','MX1','OAS1','OAS2','OAS3','RSAD2','STAT1','IRF7','CXCL10'],'PRR':['TLR3','IFIH1','DDX58','EIF2AK2'],'ISR':['ATF4','ASNS','DDIT3','TRIB3','CHAC1','PSAT1','PHGDH','PPP1R15A','ATF3','SLC7A11'],'diff':['KRT1','KRT10','IVL','FLG','LOR','TGM1','DSG1','SPINK5'],'actin':['CFL1','PFN1','CAPG','ACTB','ACTG1','LIMK1','SSH1','PPP1R12C','PPP1CA','PPP1CB','PPP1CC']}
def get(url):
 for attempt in range(5):
  try:
   with urllib.request.urlopen(url,timeout=120) as response: return response.read()
  except (OSError, urllib.error.URLError):
   if attempt==4: raise
   time.sleep(5*2**attempt)
def call(args): subprocess.run(args,check=True)
def classify(a,t):
 t=t.lower()
 if a=='GSE248486': return ('KD' if t.startswith('znf750i') else 'control' if t.startswith('ctli') else '', '')
 if a=='GSE78725': return ('progenitor' if 'progenitor' in t else 'differentiated' if 'differentiated' in t else '', '')
 if a=='GSE201094': return ('progenitor' if 'progenitor' in t else 'differentiated' if 'differentiated' in t else '',t.split(',')[1].strip() if len(t.split(','))==3 else '')
 if a=='GSE129346': return ('control' if t.startswith('control') else 'polyIC' if t.startswith('plc') else '', '')
 if a=='GSE228631': return ('basal' if t.endswith('_basal') else re.search(r'diff_(24|48|92)hs',t).group(1)+'h' if re.search(r'diff_(24|48|92)hs',t) else '', '')
def manifest():
 rows=[]; problems=[]
 for a in IDS:
  if a=='GSE129346': continue # completed in run 48984377144; preserve existing artifacts
  try:
   s=gzip.decompress(get(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/soft/{a}_family.soft.gz')).decode()
   subset=[]
   for b in s.split('^SAMPLE = ')[1:]:
    gsm=b.splitlines()[0];title=re.search(r'!Sample_title = (.*)',b).group(1);g,donor=classify(a,title)
    if not g: 
     if a=='GSE228631' and 'noepi' in title.lower(): continue
     raise ValueError('Unclassified '+gsm+' '+title)
    sr=sorted(set(re.findall(r'SRX\d+',b)));assert len(sr)==1,(gsm,sr)
    url='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode(dict(accession=sr[0],result='read_run',fields='run_accession,library_strategy,library_layout,fastq_ftp,fastq_bytes,fastq_md5',format='tsv'))
    r=list(csv.DictReader(get(url).decode().splitlines(),delimiter='\t'));assert r and all(x['library_strategy']=='RNA-Seq' for x in r)
    assert len(set(x['library_layout'] for x in r))==1
    assert all(x['fastq_ftp'] and x['fastq_md5'] and x['fastq_bytes'] for x in r)
    size=sum(int(n) for x in r for n in x['fastq_bytes'].split(';'))
    assert size<15e9,('sample exceeds runner budget',gsm,size)
    subset.append(dict(accession=a,gsm=gsm,title=title,group=g,donor=donor,runs=r,bytes=size))
   expected={'GSE248486':6,'GSE78725':6,'GSE201094':6,'GSE129346':6,'GSE228631':12}[a]
   assert len(subset)==expected,(a,len(subset),expected)
   assert len({x['gsm'] for x in subset})==len(subset)
   rows+=subset
  except Exception as e:problems.append(dict(accession=a,error=repr(e)))
 (P/'manifest.json').write_text(json.dumps(rows,indent=2));(P/'blockers.json').write_text(json.dumps(problems,indent=2))
 print('MANIFEST',json.dumps([{k:v for k,v in r.items() if k!='runs'} for r in rows]),'BLOCKERS',problems,flush=True)
 with open(os.environ['GITHUB_OUTPUT'],'a') as f:f.write('matrix='+json.dumps({'include':[{'gsm':r['gsm'],'accession':r['accession']} for r in rows]})+'\n');f.write('n='+str(len(rows))+'\n')
def quant(gsm):
 r=next(x for x in json.load(open('manifest/manifest.json')) if x['gsm']==gsm)
 ref='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.transcripts.fa.gz'
 call(['curl','-fL','--retry','5','--retry-all-errors',ref,'-o','transcripts.fa.gz'])
 mapping={}
 with gzip.open('transcripts.fa.gz','rt') as f:
  for l in f:
   if l.startswith('>'):
    z=l[1:].strip().split('|');mapping[z[0]]=z[5]
 assert all(mapping.get(x)=='GSN' for x in C),{x:mapping.get(x) for x in C}
 call(['salmon','index','-t','transcripts.fa.gz','-i','index','-p','2','--gencode'])
 R=[[],[]]
 for run in r['runs']:
  urls=run['fastq_ftp'].split(';');md5=run['fastq_md5'].split(';')
  assert len(urls)==len(md5)==(2 if run['library_layout']=='PAIRED' else 1)
  for i,(url,h) in enumerate(zip(urls,md5)):
   p=run['run_accession']+f'_{i}.fq.gz'
   call(['curl','-fL','--retry','5','--retry-all-errors','https://'+url,'-o',p])
   subprocess.run(['md5sum','-c'],input=f'{h}  {p}\n',text=True,check=True);R[i].append(p)
 args=['salmon','quant','-i','index','-l','A','-p','2','--validateMappings','--seqBias','--numBootstraps','20','-o','quant']
 args+=['--gcBias','-1']+R[0]+['-2']+R[1] if R[1] else ['-r']+R[0]
 call(args)
 q=pd.read_csv('quant/quant.sf',sep='\t');assert set(C).issubset(q.Name)
 q['gene']=q.Name.map(mapping);assert q.gene.notna().mean()>.99
 gene=q.groupby('gene').TPM.sum();gene.to_csv(P/'gene_tpm.csv',header=['TPM'])
 z=q[q.gene=='GSN'].copy();z['class']=z.Name.map(C).fillna('unclassified');z.to_csv(P/'gsn_transcripts.csv',index=False)
 meta=json.load(open('quant/aux_info/meta_info.json'));r['qc']={k:meta.get(k) for k in ['num_processed','num_mapped','percent_mapped','library_types']}
 (P/'sample.json').write_text(json.dumps(r,indent=2))
 print('QC',r['qc'],'GSN',z[['Name','TPM','NumReads','class']].to_string(index=False))
def summary():
 manifest=json.load(open('manifest/manifest.json'));rows=[];effects=[];cors=[];models=[];coverage=[]
 for a in IDS:
  expected=[x for x in manifest if x['accession']==a];found=[]
  for r in expected:
   f=pathlib.Path('samples')/('iso-'+r['gsm'])
   if not (f/'sample.json').exists():continue
   z=pd.read_csv(f/'gsn_transcripts.csv');q=json.load(open(f/'sample.json'));t=pd.read_csv(f/'gene_tpm.csv',index_col=0).TPM
   iso=z.groupby('class').TPM.sum();counts=z.groupby('class').NumReads.sum()
   c=iso.get('cGSN_P0',0)+iso.get('cGSN_P1',0);p=iso.get('pGSN_P2',0);tot=z.TPM.sum()
   row=dict(accession=a,gsm=r['gsm'],group=r['group'],donor=r['donor'],title=r['title'],cGSN=c,pGSN=p,total=tot,unclassified=iso.get('unclassified',0),P0=iso.get('cGSN_P0',0),P1=iso.get('cGSN_P1',0),c_reads=counts.get('cGSN_P0',0)+counts.get('cGSN_P1',0),p_reads=counts.get('pGSN_P2',0),mapped=q['qc']['percent_mapped'])
   row.update({g:t.get(g,np.nan) for g in sorted(set(sum(PANELS.values(),[])+['IFNB1','ZNF750','KLF4','KDM1A','MAVS','TBK1','IRF3']))})
   found.append(row)
  coverage.append(dict(accession=a,expected=len(expected),completed=len(found),status='complete' if expected and len(expected)==len(found) else 'incomplete_or_blocked'))
  if not found:continue
  d=pd.DataFrame(found);d['ratio']=np.log2((d.cGSN+.1)/(d.pGSN+.1));d['ratio_eps01']=np.log2((d.cGSN+.01)/(d.pGSN+.01));d['ratio_eps1']=np.log2((d.cGSN+1)/(d.pGSN+1))
  for panel,gs in PANELS.items():
   x=np.log2(d[gs]+.1);sd=x.std();d[panel+'_score']=((x-x.mean())/sd.replace(0,np.nan)).mean(axis=1)
  d['ratio_low_support']=(d.c_reads<10)|(d.p_reads<10)
  rows.extend(d.to_dict('records'))
  if len(found)!=len(expected) or len(d)<4:continue
  d=d[d.mapped>=50].copy()
  if len(d)!=len(expected):continue
  # Do not treat paired donors as independent inferential observations. Descriptive effect and direction only.
  base={'GSE248486':'control','GSE78725':'progenitor','GSE201094':'progenitor','GSE129346':'control','GSE228631':'basal'}[a]
  for group in sorted(set(d.group)-{base}):
   for var in ['cGSN','pGSN','total','P0','P1','ratio','IFN_score','PRR_score','ISR_score','diff_score','PPP1R12C','IFNB1']:
    v=d[var] if var=='ratio' or var.endswith('_score') else np.log2(d[var]+.1)
    x=v[d.group==base];y=v[d.group==group]
    effects.append(dict(accession=a,group=group,reference=base,variable=var,mean_difference=y.mean()-x.mean(),n_ref=len(x),n_test=len(y),scope='descriptive log2 TPM or score difference'))
  for var in ['cGSN','pGSN','total','ratio','ratio_eps01','ratio_eps1','P0','P1']:
   for outcome in ['IFN_score','PRR_score','ISR_score','PPP1R12C','IFNB1']:
    x=d[var].to_numpy();y=d[outcome].to_numpy()
    if not np.all(np.isfinite(x+y)) or np.std(x)==0 or np.std(y)==0:continue
    rho=spearmanr(x,y).statistic
    # group and differentiation adjusted association descriptive only, no naive p-value
    X=pd.get_dummies(d.group,drop_first=True,dtype=float).to_numpy();X=np.column_stack([np.ones(len(d)),X,d.diff_score])
    if a=='GSE201094':X=np.column_stack([X,pd.get_dummies(d.donor,drop_first=True,dtype=float).to_numpy()])
    adj=np.nan
    if len(d)-np.linalg.matrix_rank(X)>=3 and np.isfinite(X).all():
     xx=np.log2(x+.1) if not var.startswith('ratio') else x
     u=xx-X@np.linalg.lstsq(X,xx,rcond=None)[0];v=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
     if np.std(u)>1e-8 and np.std(v)>1e-8:adj=spearmanr(u,v).statistic
    cors.append(dict(accession=a,variable=var,outcome=outcome,n=len(d),rho=rho,adjusted_rho=adj,low_support=int(d.ratio_low_support.sum()),scope='exploratory association; condition and differentiation adjusted where residual df>=3; no causal inference'))
  # compare ratio vs abundance with condition-aware held-out prediction only if enough independent samples; no cross-study pooling.
  if a=='GSE228631' and len(d)>=12 and not d.ratio_low_support.any():
   # all samples pooled-donor cultures; predictive performance not donor generalization
   for var in ['cGSN','pGSN','total','ratio','both']:
    z=d[['cGSN','pGSN']].to_numpy() if var=='both' else d[[var]].to_numpy()
    if var!='ratio':z=np.log2(z+.1)
    X=np.column_stack([np.ones(len(d)),pd.get_dummies(d.group,drop_first=True,dtype=float).to_numpy(),d.diff_score,z]);y=d.IFN_score.to_numpy()
    pred=[]
    for i in range(len(d)):
     k=np.arange(len(d))!=i;pred.append(float(X[i]@np.linalg.lstsq(X[k],y[k],rcond=None)[0]))
    models.append(dict(accession=a,model=var,loo_rmse=float(np.sqrt(np.mean((y-pred)**2))),scope='exploratory sample LOO, pooled-donor cultures; not independent donor validation'))
 for name,r in [('sample_table',rows),('effects',effects),('correlations',cors),('model_comparison',models),('coverage',coverage)]:pd.DataFrame(r).to_csv(P/(name+'.csv'),index=False)
 print(pd.DataFrame(coverage).to_string(index=False));print(pd.DataFrame(effects).to_string(index=False));print(pd.DataFrame(cors).to_string(index=False))
if sys.argv[1]=='manifest':manifest()
elif sys.argv[1]=='quant':quant(sys.argv[2])
else:summary()
