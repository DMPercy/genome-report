"""Genome report Fig 2b (final): repeat-class density along the 26 chromosomes of both species, 1-Mb windows, from CY's
RepeatMasker .out files (hap2).  Stacked: Gypsy, Copia, other classified (other LTR, LINE/SINE, DNA, RC, simple), unclassified.
Genome-wide totals from the RepeatMasker .tbl summaries are printed for the text."""
import re, pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#8a8f98','axes.labelcolor':'#22262c','xtick.color':'#5b6068','ytick.color':'#5b6068'})
VIS,FOL='#2a78d6','#eb6834'; INK,MUTED,GRID='#22262c','#6b7078','#e6e8eb'
C={'Gypsy':'#4a3aa7','Copia':'#1baf7a','other classified':'#f0a070','unclassified':'#d2d6dc'}
out='/mnt/user-data/outputs/figures/'
d=pd.read_csv('syn/repeat_density_1Mb.tsv',sep='\t').fillna(0); d['n']=d.chr.str.replace('hap2_chr','').astype(int)
d=d[d.n_bases>=500000].copy(); d['mb']=d.window_start/1e6+d.n_bases/2e6
d['other classified']=d[['LTR_other','LINE_SINE','DNA','Simple_Satellite','other']].sum(axis=1); d['unclassified']=d['Unknown_other']
# per-window class fractions can slightly exceed the masked fraction (overlapping annotations); rescale rows that sum > 1
tot=d[list(C)].sum(axis=1); f=np.where(tot>1,1/tot,1.0)
for k in C: d[k]=d[k]*f
# genome-wide totals from the .tbl files
def tbl(fn):
    t=open(fn).read(); g=lambda k: float(re.search(k+r'.*?([\d.]+) %',t).group(1))
    return dict(masked=g(r'bases masked'),Gypsy=g(r'Gypsy/DIRS1'),Copia=g(r'Ty1/Copia'),LTR=g(r'LTR elements'),LINE=g(r'LINEs'),DNA=g(r'DNA transposons'),unclassified=g(r'Unclassified'),interspersed=g(r'Total interspersed'),simple=g(r'Simple repeats'),size=float(re.search(r'total length:\s+(\d+)',t).group(1))/1e6)
T={'fol':tbl('syn/fol_hap2.tbl'),'vis':tbl('syn/vis_hap2.tbl')}
rep=open('syn/repeat_report.txt','w')
for sp,t in T.items(): s=f"{sp}: {t['size']:.0f} Mb, masked {t['masked']:.1f} %, interspersed {t['interspersed']:.1f} %: LTR {t['LTR']:.1f} (Gypsy {t['Gypsy']:.1f}, Copia {t['Copia']:.1f}), LINE {t['LINE']:.2f}, DNA {t['DNA']:.2f}, unclassified {t['unclassified']:.1f}, simple {t['simple']:.2f}"; print(s); rep.write(s+'\n')
for sp,g in d.groupby('species'):
    peri=g[g.masked_frac>0.8]; arm=g[g.masked_frac<0.5]
    s=f"{sp}: pericentromeric windows (>80 % masked, n={len(peri)}): Gypsy {peri.Gypsy.mean()*100:.0f} %, Copia {peri.Copia.mean()*100:.0f} %, unclassified {peri.unclassified.mean()*100:.0f} %; arm windows (<50 %, n={len(arm)}): Gypsy {arm.Gypsy.mean()*100:.1f} %, Copia {arm.Copia.mean()*100:.1f} %, unclassified {arm.unclassified.mean()*100:.0f} %"
    print(s); rep.write(s+'\n')
rep.close()
fig,axes=plt.subplots(4,13,figsize=(13,8.2),sharey=True)
for r in range(4):
    sp='fol' if r<2 else 'vis'
    for c in range(13):
        n=(r%2)*13+c+1; ax=axes[r,c]; ax.grid(color=GRID,lw=0.4); ax.set_axisbelow(True)
        s=d[(d.species==sp)&(d.n==n)].sort_values('mb')
        ax.stackplot(s.mb,[s[k] for k in C],colors=[C[k] for k in C],lw=0)
        ax.plot(s.mb,s.masked_frac,color=INK,lw=0.5,alpha=0.6)
        ax.set_title(f'chr{n}',fontsize=7.5,color=FOL if sp=='fol' else VIS,pad=1.5)
        ax.set_ylim(0,1.0); ax.set_xlim(0,35); ax.set_xticks([0,15,30]); ax.tick_params(labelsize=6)
        if c: ax.tick_params(labelleft=False)
        if r<3: ax.tick_params(labelbottom=False)
for r,lab in ((0,'A. foliolosus\nhap2'),(2,'A. viscosus\nhap2')):
    axes[r,0].text(-0.75,1.0,lab,transform=axes[r,0].transAxes,fontsize=8.5,color=FOL if r==0 else VIS,ha='left',va='bottom',style='italic')
fig.supxlabel('position on the chromosome (Mb)',fontsize=8,color=INK)
fig.supylabel('fraction of the 1-Mb window',fontsize=8,color=INK)
h=[Patch(fc=C[k],label=f'{k}'+(f' ({T["fol"]["Gypsy"]:.1f} | {T["vis"]["Gypsy"]:.1f} %)' if k=='Gypsy' else f' ({T["fol"]["Copia"]:.1f} | {T["vis"]["Copia"]:.1f} %)' if k=='Copia' else f' ({T["fol"]["unclassified"]:.1f} | {T["vis"]["unclassified"]:.1f} %)' if k=='unclassified' else '')) for k in C]+[Line2D([],[],color=INK,lw=0.8,label='total masked')]
fig.legend(handles=h,frameon=False,fontsize=7.5,loc='upper left',bbox_to_anchor=(0.02,0.975),ncol=5)
fig.suptitle(f'b  Repeat classes along the chromosomes (RepeatMasker, 1-Mb windows); genome-wide totals fol | vis: masked {T["fol"]["masked"]:.1f} | {T["vis"]["masked"]:.1f} %',x=0.02,y=1.01,ha='left',fontsize=10,color=INK)
fig.tight_layout(rect=(0.02,0.02,1,0.94))
fig.savefig(out+'FigG2b_repeat_density.png',dpi=300,bbox_inches='tight'); fig.savefig(out+'FigG2b_repeat_density.pdf',bbox_inches='tight'); print('done')
