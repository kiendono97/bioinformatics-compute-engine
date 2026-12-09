import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

out=Path('results/ahr')
def table(name):
    return list(csv.DictReader((out/name).open(),delimiter='\t'))
reads=table('fastq_samples.tsv')
skin=table('skin_junction_totals.tsv')
colors={'cGSN':'#006c73','pGSN':'#a1461b'}
fig,axes=plt.subplots(1,3,figsize=(13,4.4),gridspec_kw={'width_ratios':[1.18,1,1.15]})
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dedede',linewidth=.7)
for ax,study,title in zip(axes,['E-MTAB-17266','GSE315350'],['NHEK · E-MTAB-17266','KC + C. acnes · GSE315350']):
    samples=sorted([r for r in reads if r['study']==study],key=lambda r:(r['group'],r['sample']))
    for i,r in enumerate(samples):
        for feature,offset in [('cGSN',-.11),('pGSN',.11)]:
            ax.scatter(i+offset,float(r[feature+'_per_million']),color=colors[feature],s=34)
    names=[r['sample'].split(':')[-1] for r in samples] if study=='E-MTAB-17266' else ['ACNE 1','ACNE 2','ACNE 3','TAPI 1','TAPI 2','TAPI 3']
    ax.set_xticks(range(len(names)),names,rotation=42,ha='right')
    ax.set_ylim(bottom=0)
    ax.set_title(title,fontsize=11,loc='left',fontweight='bold')
    ax.set_ylabel('Junction-positive fragments / million',fontsize=9)
ax=axes[-1]
d=defaultdict(dict)
for r in skin:
    if r['tissue']=='Lesion' and r['feature']=='cGSN':
        d[r['donor']][r['treatment']]=(int(r['support'])+.5)/int(r['mapped'])
for i,(donor,values) in enumerate(sorted(d.items())):
    a,b=[math.log2(values[tr]/values['Culture/DMSO']) for tr in ['Agonist','Antagonist']]
    ax.plot([0,1],[a,b],color='#b2b4bc',linewidth=.85,zorder=1)
    ax.scatter([0,1],[a,b],color=colors['cGSN'],s=23)
ax.axhline(0,color='#484848',linewidth=.8)
ax.set_xlim(-.28,1.28)
ax.set_xticks([0,1],['FICZ','CH-223191'])
ax.set_ylabel('cGSN junction signal, log₂ change vs DMSO',fontsize=9)
ax.set_title('Lesional skin · GSE47944',fontsize=11,loc='left',fontweight='bold')
fig.legend(handles=[Line2D([],[],marker='o',linestyle='',color=c,label=k) for k,c in colors.items()],loc='lower left',ncol=2,bbox_to_anchor=(.035,-.003),frameon=False)
fig.subplots_adjust(left=.058,right=.987,bottom=.26,top=.90,wspace=.38)
plt.rcParams['svg.fonttype']='none'
plt.rcParams['svg.hashsalt']='ahr-cgsn'
fig.savefig(out/'isoform_evidence.svg',metadata={'Date':None})
