"""Render Figure 1 from its independently checked aggregate coordinates.

Run with Python, pandas and matplotlib. No measurements or model fitting required.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

ROOT=Path(__file__).resolve().parent
a=pd.read_csv(ROOT/'figure1a_verified.csv')
b=pd.read_csv(ROOT/'figure1b_verified.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none','pdf.fonttype':42})
fig,axes=plt.subplots(2,1,figsize=(7.5,8.4),layout='constrained')
styles={'HDBSCAN':('#3b74a5','s','HDBSCAN EOM'),'HDBSCAN_leaf':('#4c98ce','s','HDBSCAN leaf'),
        'OPTICS':('#8970b7','^','OPTICS'),'SCAN':('#188b82','o','Graph SCAN'),
        'FINCH':('#65707a','x','FINCH'),'ADP':('#bd4c8d','P','ADP'),
        'Hou':('#8c8a10','v','Hou DBSCAN-DPC'),'CTCEHC':('#96613e','p','CTCEHC third-party')}
for method,(color,marker,label) in styles.items():
    part=a[a.method==method]
    for known,q in part.groupby('reference_count_supplied'):
        opts=dict(s=27,marker=marker,linewidths=.9,zorder=3)
        if known:opts.update(facecolors='none',edgecolors=color,label='CTCEHC known K (diagnostic)')
        elif method=='HDBSCAN_leaf':opts.update(facecolors='none',edgecolors=color,label=label)
        else:opts.update(color=color,label=label)
        axes[0].scatter(q.single_fidelity*100,q.rare_iou,**opts)

def decorate(ax,data,title,coverage_note):
    ax.set_title(title,loc='left',fontweight='bold',pad=48)
    ax.set_xlim(-2,103);ax.set_ylim(-.035,1.04)
    ax.set_xlabel('Strict single-cluster fidelity (%)')
    ax.set_ylabel('Mean rare-cluster IoU')
    ax.grid(color='#dbe3e8',linewidth=.7,zorder=0)
    for spine in ['top','right']:ax.spines[spine].set_visible(False)
    ax.text(.02,.96,coverage_note,transform=ax.transAxes,va='top',fontsize=8,color='#52606b')
    front=data[data.front].sort_values('single_fidelity')
    ax.step(front.single_fidelity*100,front.rare_iou,where='pre',color='#263947',ls='--',lw=1,zorder=2)
    ax.scatter(front.single_fidelity*100,front.rare_iou,s=80,facecolors='none',edgecolors='#263947',lw=1.0,zorder=4)

decorate(axes[0],a,'(a) Original coordinate protocol','108 settings without a supplied count + 1 known-K diagnostic')
for config in ['archive','specialist']:
    r=a[(a.method=='IDP')&(a.config==config)].iloc[0]
    axes[0].scatter(r.single_fidelity*100,r.rare_iou,c='#b84c0a',marker='D',s=39,zorder=5)
    offset=(-10,14) if config=='archive' else (9,7)
    axes[0].annotate(f'IDP {config.capitalize()}\n{r.single_fidelity*100:.2f}%, {r.rare_iou:.3f}',
                     (r.single_fidelity*100,r.rare_iou),xytext=offset,textcoords='offset points',
                     ha='right' if config=='archive' else 'left',color='#b84c0a')
axes[0].annotate('ADP Z = 5\n100%, 0',(100,0),xytext=(91,.16),ha='right',fontsize=8,color='#bd4c8d',arrowprops={'arrowstyle':'-','color':'#bd4c8d'})
axes[0].legend(loc='lower left',bbox_to_anchor=(0,1.015),ncol=3,frameon=False,fontsize=7.7,columnspacing=1.1,handletextpad=.4)

for prefix,color,marker,label in [('G_','#2387a0','o','DVIOC-R G'),('N_','#7c62a8','s','DVIOC-R N')]:
    q=b[(b.method=='DVIOC_reconstruction')&b.config.str.startswith(prefix)]
    axes[1].scatter(q.single_fidelity*100,q.rare_iou,color=color,marker=marker,s=27,edgecolors='white',linewidths=.4,label=label,zorder=3)
decorate(axes[1],b,'(b) Min-max protocol (IDP seed 0)','68 reconstructed settings + 2 frozen IDP policies\nIndependent reconstructions; author calibration not fully reproduced')
for config in ['archive','specialist']:
    r=b[(b.method=='IDP')&(b.config==config)].iloc[0]
    axes[1].scatter(r.single_fidelity*100,r.rare_iou,c='#b84c0a',marker='D',s=39,zorder=5)
    offset=(-9,14) if config=='archive' else (9,7)
    axes[1].annotate(f'IDP {config.capitalize()}\n{r.single_fidelity*100:.2f}%, {r.rare_iou:.3f}',
                     (r.single_fidelity*100,r.rare_iou),xytext=offset,textcoords='offset points',
                     ha='right' if config=='archive' else 'left',color='#b84c0a')
axes[1].annotate('DVIOC-R N\n100%, 0',(100,0),xytext=(94,.16),ha='right',fontsize=8,color='#7c62a8',arrowprops={'arrowstyle':'-','color':'#7c62a8'})
axes[1].legend(loc='lower left',bbox_to_anchor=(0,1.015),ncol=2,frameon=False,fontsize=8)
fig.savefig(ROOT/'figure1_verified.svg')
fig.savefig(ROOT/'figure1_verified.pdf')
fig.savefig(ROOT/'figure1_verified_preview.png',dpi=180)
plt.close(fig)
print('Figure 1 written as SVG, PDF and preview PNG')
