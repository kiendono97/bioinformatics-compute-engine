import sys,glob,json,os,gzip,urllib.request,csv,subprocess
def download(url,path):
 subprocess.run(['curl','-fL','--retry','8','--retry-all-errors','--connect-timeout','30',url,'-o',path],check=True)
import pandas as pd,numpy as np
from scipy.stats import pearsonr,ttest_ind
from statsmodels.stats.multitest import multipletests
os.makedirs('out',exist_ok=True)
mode=sys.argv[1]
cls=dict(line.strip().split('\t') for line in open('aggregate/classification.tsv'))
files={next(x[7:] for x in p.split('/') if x.startswith('salmon-')):p for p in glob.glob('samples/**/quant.sf',recursive=True)}
assert len(files)==20
if mode=='qc':
 rows=[]
 for run,p in files.items():
  q=pd.read_csv(p,sep='\t'); g=q[q.Name.isin(cls)].copy();g['class']=g.Name.map(cls);g['run']=run;g.to_csv('out/'+run+'.csv',index=False)
  m=glob.glob(os.path.dirname(p)+'/**/meta_info.json',recursive=True)
  meta=json.load(open(m[0])) if m else {}
  rows.append(dict(run=run,**{k:meta.get(k) for k in ['num_processed','num_mapped','percent_mapped','library_types','num_decoy_fragments']},gsn_reads=g.NumReads.sum(),gsn_tpm=g.TPM.sum()))
 pd.DataFrame(rows).to_csv('out/qc.csv',index=False)
elif mode=='tf':
 download('https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.transcripts.fa.gz','transcripts.gz')
 genes={}
 for l in gzip.open('transcripts.gz','rt'):
  if l.startswith('>'):
   a=l[1:].strip().split('|');genes[a[0]]=a[5]
 # curated human TF list, Lambert et al.
 download('https://humantfs.ccbr.utoronto.ca/download/v_1.01/TF_names_v_1.01.txt','tf.txt')
 tfs=set(open('tf.txt').read().split())
 rows=[]
 for run,p in files.items():
  q=pd.read_csv(p,sep='\t');q['gene']=q.Name.map(genes);q['iso']=q.Name.map(cls)
  rows.append(pd.concat([q.groupby('gene').TPM.sum(),q.groupby('iso').TPM.sum()]).rename(run))
 d=pd.DataFrame(rows);d.to_csv('out/expression.csv')
 assert len(tfs.intersection(d.columns))>500
 ids=['SRR'+str(i) for i in range(1528586,1528594)]
 z=d.loc[ids];X=np.column_stack([np.ones(8),[0]*4+[1]*4,[0,2,4,7]*2])
 def residual(v):
  v=np.log2(np.asarray(v)+0.1);return v-X@np.linalg.lstsq(X,v,rcond=None)[0]
 out=[]
 from scipy.stats import t as student
 for iso in ['cGSN','pGSN']:
  for tf in sorted(tfs.intersection(d.columns)):
   if (z[tf]>=1).sum()<4:continue
   a,b=residual(z[iso]),residual(z[tf])
   if min(np.std(a),np.std(b))<1e-10:continue
   r=pearsonr(a,b).statistic;p=2*student.sf(abs(r)*np.sqrt(4/max(1-r*r,1e-15)),4)
   out.append(dict(iso=iso,tf=tf,r=r,p=p,n=8,qc_pending=True))
 o=pd.DataFrame(out);o['fdr']=o.groupby('iso').p.transform(lambda x:multipletests(x,method='fdr_bh')[1]);o.sort_values('p').to_csv('out/tf.csv',index=False)
 for label,a,b in [('KD',range(26923740,26923743),range(26923737,26923740)),('diff',range(3192719,3192722),range(3192722,3192725))]:
  results=[]
  for k in ['cGSN','pGSN','unclassified']:
   x=d.loc[['SRR'+str(i) for i in a],k];y=d.loc[['SRR'+str(i) for i in b],k]
   results.append(dict(iso=k,control=x.mean(),treated=y.mean(),log2fc=np.log2(y.mean()/x.mean()),p=ttest_ind(np.log2(x+.1),np.log2(y+.1),equal_var=False).pvalue,n=3))
  pd.DataFrame(results).to_csv('out/'+label+'.csv',index=False)
else:
 download('https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz','annotation.gz')
 ex={}
 for l in gzip.open('annotation.gz','rt'):
  if l.startswith('#'):continue
  a=l.split('\t')
  if a[2]!='exon' or 'gene_name "GSN"' not in a[8]:continue
  t=a[8].split('transcript_id "')[1].split('"')[0]
  ex.setdefault(t,[]).append((a[0],int(a[3]),int(a[4]),a[6]))
 j={}
 for t,e in ex.items():
  e=sorted(e)
  for a,b in zip(e,e[1:]):j.setdefault((a[0],a[2],b[1],a[3]),set()).add(t)
 rows=[]
 for k,ts in j.items():
  c={cls.get(t,'unclassified') for t in ts}
  rows.append(dict(chrom=k[0],left=k[1],right=k[2],strand=k[3],classes=';'.join(sorted(c)),transcripts=';'.join(sorted(ts)),specific=len(c)==1))
 pd.DataFrame(rows).to_csv('out/junction_targets.csv',index=False)
 # annotation only: no read-level validation claimed
