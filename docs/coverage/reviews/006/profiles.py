from pathlib import Path
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
base=Path('tasks/d1_tiera_006/data/repeat')
samples=pd.read_csv(base/'samples.csv')
events=pd.read_csv(base/'doses.csv')
samples['elapsed']=samples.actual_h-24*(samples.day-1)
for day,part in samples.groupby('day'):
 g=part.groupby('subject')
 print(day, g.ng_ml.max().describe()[['min','50%','max']].to_dict(),part.loc[g.ng_ml.idxmax()].elapsed.median(),part.loc[part.nominal_h==0,'ng_ml'].median() if day>1 else 'BLQ')
for log in [False,True]:
 fig,axes=plt.subplots(6,6,figsize=(15,12),sharex=True,sharey=True)
 for ax,(name,part) in zip(axes.flat,samples.groupby('subject')):
  for day,col in [(1,'#0c709a'),(7,'#b64226')]:
   z=part[part.day==day]
   ax.plot(z.elapsed,z.ng_ml if log else z.ng_ml.fillna(0),'.-',lw=1.15,ms=3,color=col)
  miss=events[(events.subject==name)&(events.status!='GIVEN')]
  label=name+('  missed day '+str(miss.day.iloc[0]) if len(miss) else '')
  ax.set_title(label,loc='left',fontsize=9)
  ax.grid(axis='y',alpha=.18)
  ax.set_xticks([0,6,12,18,24])
  ax.spines[['top','right']].set_visible(False)
  ax.tick_params(labelsize=8)
  if log:ax.set_yscale('log')
  else:ax.set_ylim(0, samples.ng_ml.max()*1.08)
 if log: axes.flat[0].set_ylim(samples.ng_ml.min()*.8, samples.ng_ml.max()*1.25)
 fig.suptitle('Repeat oral course   /   Observed concentrations' + ('   /   log scale' if log else ''),x=.055,ha='left',fontsize=16)
 fig.legend([Line2D([0],[0],color=c) for c in ['#0c709a','#b64226']],['Day 1','Day 7'],loc='upper right',bbox_to_anchor=(.97,.99),ncol=2,frameon=False)
 fig.supxlabel('Hours from index dose',fontsize=12)
 fig.supylabel('Concentration (ng/mL)',fontsize=12)
 fig.tight_layout(rect=(.015,.02,.998,.975))
 fig.savefig('docs/coverage/reviews/006_'+('log' if log else 'linear')+'.png',dpi=100)
