"""Regenerate Figure 3 from the archived six-search summary; no new docking."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[3]
rows=list(csv.DictReader((root/'docs/validation/adk/summary.csv').open()))
fig,axes=plt.subplots(3,1,figsize=(8.5,8),layout='constrained')
for rec,color,marker in [('1AKE','#007c91','o'),('4AKE','#b74816','s')]:
    records=sorted((r for r in rows if r['receptor']==rec),key=lambda r:int(r['seed']))
    for ax,key in zip(axes,['top_score_kcal_mol','top_rmsd_angstrom','best_rmsd_angstrom']):
        ax.plot(range(3),[float(r[key]) for r in records],marker+'-',label=rec,color=color,lw=1.2)
        ax.set_xticks(range(3),[r['seed'] for r in records]);ax.set_xlabel('Search seed')
for ax,label,title in zip(axes,['Vina score (kcal/mol)','Heavy-atom RMSD (Å)','Heavy-atom RMSD (Å)'],['A  Top-ranked score','B  Top-ranked pose','C  Best returned pose']):
    ax.set_ylabel(label);ax.set_title(title);ax.spines[['top','right']].set_visible(False)
for ax in axes[1:]:ax.axhline(2,color='#777777',linestyle='--',lw=1,label='2 Å criterion (1AKE only)')
axes[0].legend();axes[2].legend(fontsize=8)
fig.suptitle('Ap5A pilot: closed-state redocking and open-state comparison')
for ext in ['png','svg']:fig.savefig(root/f'docs/paper/figures/docking_summary.{ext}',dpi=220)
