"""Synthetic positive controls for model compatibility; never biological results."""
import csv,json,math,pathlib,random,subprocess,sys
base=pathlib.Path(__file__).resolve().parent
cfgroot=base.parent/'codex_eight_geo_20261210'
rng=random.Random(20261210)
for acc in ['GSE201094','GSE228631','GSE76647','GSE107871']:
 p=pathlib.Path('SYNTHETIC_COUNT_VALIDATION')/acc;p.mkdir(parents=True,exist_ok=True)
 for name in ['reference','report']:(p/name).mkdir(exist_ok=True)
 cfg=json.loads((cfgroot/(acc+'.json')).read_text());meta=[]
 mapping={f'tx{i}':f'gene{i}' for i in range(2000)};mapping.update(tc='GSN',tp='GSN',tu='GSN')
 (p/'reference/genes.json').write_text(json.dumps(mapping));(p/'reference/classification.tsv').write_text('tc\tcGSN\ntp\tpGSN\ntu\tunclassified\n')
 baseline={t:rng.uniform(60,3000) for t in mapping}
 for idx,s in enumerate(cfg['samples']):
  sm={k:v for k,v in s.items() if k not in ['characteristics','srx']};sm['gsm']=f'SYNTHETIC_{idx}';meta.append(sm)
  factor=1.
  if acc=='GSE201094':factor=4 if s['group']=='diff' else 1
  if acc=='GSE228631':factor=1 if s['group']=='Basal' else 4
  if acc=='GSE76647':factor=(4 if s['treatment']=='FOXC1_KD' else 1)*(2 if s['group']=='diff' else 1)
  if acc=='GSE107871':factor={'NN':1,'PN':2,'PP':4}[s['group']]
  lib=rng.uniform(.8,1.3);values={t:baseline[t]*lib*math.exp(rng.gauss(0,.12))*(factor if t=='tc' else 1) for t in mapping}
  q=p/'samples'/sm['gsm']/'quant';q.mkdir(parents=True,exist_ok=True);den=sum(values.values())
  with (q/'quant.sf').open('w') as f:
   w=csv.writer(f,delimiter='\t');w.writerow(['Name','Length','EffectiveLength','TPM','NumReads'])
   for t,v in values.items():w.writerow([t,1000,800,1e6*v/den,v])
 with (p/'report/expression_TPM_estimated_counts.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(meta[0]));w.writeheader();w.writerows(meta)
 subprocess.run(['Rscript',str(base/'count_models.R'),acc],cwd=p,check=True)
 rows=list(csv.DictReader((p/'count_report/DESeq2_candidate_isoform_marker_results.csv').open()))
 controls=[x for x in rows if x['feature']=='cGSN'];assert controls
 for x in controls:
  assert float(x['log2FoldChange'])>.4,(acc,x)
  assert float(x['ci_low'])<float(x['log2FoldChange'])<float(x['ci_high'])
  assert 0<=float(x['pvalue'])<=float(x['padj'])<=1
 print('SYNTHETIC MODEL POSITIVE CONTROLS PASS',acc,len(controls),flush=True)
pathlib.Path('SYNTHETIC_COUNT_VALIDATION/NOT_BIOLOGICAL_RESULTS.txt').write_text('All values here are synthetic compatibility controls. Do not interpret as GEO analysis results.\n')
