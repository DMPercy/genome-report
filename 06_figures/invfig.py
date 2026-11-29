"""Fig G2c: inversions between A. viscosus hap2 and A. foliolosus hap2 (SyRI, >= 50 kb) along the foliolosus chromosomes,
filled when confirmed by a HiFi-read inversion (Sniffles2, reciprocal overlap >= 0.5); pericentromeric blocks (> 80 % masked);
triangles = inverted orthologue blocks from the gene-based synteny.  Rewritten 23 Oct 2026 for the final foliolosus assembly
(chr23 0-0.94 Mb reoriented; the former chr23 'inversion' was an assembly orientation error and is gone)."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#8a8f98','axes.labelcolor':'#22262c','xtick.color':'#5b6068','ytick.color':'#5b6068','svg.fonttype':'none'})
HYB,INK,MUTED,GRID='#4a3aa7','#22262c','#6b7078','#e6e8eb'; FOL='#eb6834'
out='/mnt/user-data/outputs/figures/'
rep=pd.read_csv('syn/repeat_density_1Mb.tsv',sep='\t').fillna(0); rep=rep[rep.species=='fol']
sizes=rep.groupby('chr').n_bases.sum().to_dict()
inv=pd.read_csv('/mnt/user-data/outputs/sv_inversions_syri_vs_sniffles.tsv',sep='\t')
cand=pd.read_csv('oct4/sv/synteny_candidates.bed',sep='\t',header=None,names=['chr','s','e','name'])
fig,ax=plt.subplots(figsize=(10,8)); H=0.3
for i in range(1,27):
    c=f'hap2_chr{i}'; y=27-i; L=sizes[c]
    ax.add_patch(Rectangle((0,y-H),L/1e6,2*H,fc='#f1f2f4',ec='#8a8f98',lw=0.8,zorder=1))
    r=rep[(rep.chr==c)]; peri=r[r.masked_frac>0.8]
    if len(peri): ax.add_patch(Rectangle((peri.window_start.min()/1e6,y-H),(peri.window_start+peri.n_bases).max()/1e6-peri.window_start.min()/1e6,2*H,fc='#d2d6dc',ec='none',zorder=2))
    for v in inv[inv.chr==c].itertuples():
        w=max((v.syri_end-v.syri_start)/1e6,0.15)
        if v.confirmed: ax.add_patch(Rectangle((v.syri_start/1e6,y-H-0.05),w,2*H+0.1,fc=HYB,ec='none',zorder=4))
        else: ax.add_patch(Rectangle((v.syri_start/1e6,y-H-0.05),w,2*H+0.1,fc='none',ec='#4b5058',lw=1.4,zorder=4))
    for k in cand[cand.chr==c].itertuples(): ax.plot((k.s+k.e)/2e6,y+H+0.22,marker='v',color=FOL,ms=9,zorder=5,clip_on=False)
ax.set_yticks(range(1,27)); ax.set_yticklabels([f'chr{27-i}' for i in range(1,27)]); ax.set_ylim(0.3,26.9); ax.set_xlim(-0.3,36)
ax.grid(axis='x',color=GRID,lw=0.6); ax.set_axisbelow(True); ax.set_xlabel('position on the A. foliolosus hap2 chromosome (Mb)')
nconf=int(inv.confirmed.sum()); tot=inv.syri_len.sum()/1e6
ax.set_title(f'c  Inversions between A. foliolosus and A. viscosus (viscosus hap2 vs foliolosus hap2, final assemblies): {len(inv)} ≥ 50 kb, {tot:.1f} Mb in total',loc='left',fontsize=10.5,color=INK)
h=[Patch(fc=HYB,label=f'SyRI inversion ≥ 50 kb, confirmed by HiFi-read inversion (n = {nconf})'),Patch(fc='none',ec='#4b5058',lw=1.4,label=f'SyRI inversion ≥ 50 kb, not confirmed by reads (n = {len(inv)-nconf})'),
   Patch(fc='#d2d6dc',label='pericentromeric repeat block (> 80 % masked)'),Line2D([],[],marker='v',color=FOL,ls='none',ms=8,label=f'inverted orthologue block from the gene-based synteny ({len(cand)} candidates)')]
ax.legend(handles=h,frameon=False,fontsize=8.5,loc='upper center',bbox_to_anchor=(0.5,-0.07),ncol=2)
for ext in ('png','pdf','svg'): fig.savefig(out+'FigG2c_inversions.'+ext,dpi=300 if ext=='png' else None,bbox_inches='tight')
print(len(inv),nconf,round(tot,1))
