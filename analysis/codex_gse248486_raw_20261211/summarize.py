import pathlib,json,csv,collections,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *
out=pathlib.Path('report');out.mkdir(exist_ok=True);rows=[];qcs=[];junctions=[];txs=[]
for s in samples():
    p=pathlib.Path('samples')/s['sample_alias'];qc=json.load(open(p/'qc.json'));q=pd.read_csv(p/'quant/quant.sf',sep='\t');mapping=pd.read_csv('reference/tx2gene.tsv',sep='\t').set_index('transcript')
    assert len(q)==len(mapping)and set(q.Name)==set(mapping.index)
    q['symbol']=q.Name.map(mapping.symbol);gsn=q[q.symbol=='GSN'].copy();gsn['endpoint']=gsn.Name.map(mapping.endpoint);gsn['sample']=s['sample_alias'];gsn['condition']=s['condition'];txs.append(gsn)
    z=dict(sample=s['sample_alias'],run=s['run_accession'],condition=s['condition'])
    for ep,g in gsn.groupby('endpoint'):
        z[ep+'_TPM']=float(g.TPM.sum());z[ep+'_estimated_counts']=float(g.NumReads.sum())
    z['cGSN_total_TPM']=z['cGSN_P0_TPM']+z['cGSN_P1_TPM'];z['total_GSN_TPM']=float(gsn.TPM.sum());assert np.isclose(z['total_GSN_TPM'],sum(z[ep+'_TPM']for ep in ['cGSN_P0','cGSN_P1','pGSN_P2','unclassified']))
    rows.append(z);qcs.append(dict(sample=s['sample_alias'],condition=s['condition'],raw_pairs=int(s['read_count']),read1_mean_length=qc['raw']['read1_mean_length'],read2_mean_length=qc['raw']['read2_mean_length'],q30_rate=qc['raw']['q30_rate'],salmon_mapping=qc['salmon']['percent_mapped'],genome_unique_pair_names=qc['whole_genome_unique_pair_names'],genome_unique_fraction=qc['whole_genome_unique_pair_names']/int(s['read_count']),library_types=';'.join(qc['salmon'].get('library_types',[])),bootstrap_replicates=qc['salmon'].get('num_bootstraps')))
    for x in json.load(open(p/'GSN_junction_support.json')):junctions.append(dict(sample=s['sample_alias'],condition=s['condition'],**{k:(';'.join(v)if isinstance(v,list)else v)for k,v in x.items()}))
d=pd.DataFrame(rows).sort_values('sample');d.to_csv(out/'sample_promoter_TPM_estimated_counts.csv',index=False);pd.DataFrame(qcs).to_csv(out/'sample_QC.csv',index=False);pd.concat(txs).to_csv(out/'GSN_all_transcripts.csv',index=False);pd.DataFrame(junctions).to_csv(out/'GSN_junction_support_all_samples.csv',index=False)
fig,axs=plt.subplots(1,4,figsize=(13,4.3))
for ax,ep in zip(axs,['cGSN_P0','cGSN_P1','pGSN_P2','cGSN_total']):
    for i,condition in enumerate(['control','ZNF750_KD']):
        y=d.loc[d.condition==condition,ep+'_TPM'];ax.scatter(np.linspace(i-.08,i+.08,len(y)),y,color=['#2563eb','#dc2626'][i],s=40);ax.hlines(y.mean(),i-.17,i+.17,color='black')
    ax.set_title(ep);ax.set_xticks([0,1],['Control','ZNF750 KD']);ax.set_ylabel('TPM');ax.spines[['top','right']].set_visible(False)
fig.suptitle('GSE248486 | complete raw read pairs | 3 libraries/group, donor pairing unknown');fig.tight_layout();fig.savefig(out/'GSN_promoter_expression.png',dpi=180);plt.close(fig)
effect=pd.read_csv(out/'GSN_planned_endpoint_effects.csv');j=pd.read_csv(out/'GSN_junction_effects.csv');a=json.load(open('reference/reference_audit.json'))
lines=['# GSE248486: raw-read promoter and junction reanalysis','', 'Nomenclature: cGSN_P0=ENST00000373823.7; cGSN_P1=ENST00000432226.7 (NM_198252-like); pGSN_P2=ENST00000373818.8 (NM_000177-like). Previous operational P1/P2 names are retired.','', 'Alignment/quantification: GRCh38, GENCODE v47. hg19 promoter coordinates and GENCODE19 version differences are documented in the analysis source. All paired reads were processed; no subsampling.','', 'Design: 3 control and 3 ZNF750 KD libraries, all poly(I:C)-treated. Donor identities are not established; no invented donor pairing.','', '## Estimated RNA abundance changes','', '|Endpoint|log2FC|95% CI|p|BH FDR, planned five endpoints|','|---|---:|---|---:|---:|']
for _,x in effect.iterrows():lines.append(f"|{x.feature}|{x.log2FoldChange:.4g}|[{x.CI95_low:.4g}, {x.CI95_high:.4g}]|{x.pvalue:.4g}|{x.FDR_planned_five_endpoints:.4g}|")
lines+=['','Wald CI/p/FDR are conditional on estimated counts and length offsets; Salmon allocation uncertainty is not propagated. Missing inferential p/FDR remains missing. TPM is relative abundance, not absolute RNA per cell.','', '## Read evidence and limits','', 'Strict endpoint-specific junctions are defined against all 16 GSN transcript models. Origin-family junctions can be shared with unclassified proteins and are not canonical-protein-specific validation. Counts use whole-genome primary NH=1 MAPQ>=20 alignments and anchors>=8, union across paired query names; no molecular/PCR deduplication. All-zero observed junction counts are genuine counts from complete alignment, not missing assays.','', 'The independent junction model uses a genome-wide junction universe and group-blind count filter. RNA FDR and junction FDR are separate families; do not substitute one for the other.','', 'No result alone establishes direct ZNF750 binding, absolute promoter activity, secretion or a Hub3 contact. Low P0/P1 read support can leave promoter use unresolved despite estimated transcript abundance.','', '![Expression](GSN_promoter_expression.png)']
(out/'REPORT.md').write_text('\n'.join(lines)+'\n')
save(dict(sample_count=len(d),junction_sample_count=len(set(x['sample']for x in junctions)),RNA_reference=a['reference'],strict_junctions=a['strict_junction_counts'],all_samples_complete=True,no_raw_read_subsampling=True,read_level_validation_scope='annotation-specific splice junctions; not full-length transcript/protein phasing',complete=True),out/'completion.json')
manifest=[]
for p in sorted(out.rglob('*')):
    if p.is_file()and p.name!='checksums.json':manifest.append(dict(path=str(p),bytes=p.stat().st_size,sha256=digest(p)))
save(manifest,out/'checksums.json');print('REPORT_COMPLETE',len(d),flush=True)
