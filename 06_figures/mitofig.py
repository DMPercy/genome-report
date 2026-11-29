"""Mitogenome comparison A. viscosus (ORTS0416, annotated) vs A. foliolosus (ORTS0410): linear synteny with gene annotation,
the 777-bp inverted repeat and the 97-kb inversion isomer, SNP density, and a dotplot inset."""
import re, numpy as np, mappy as mp, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from matplotlib.lines import Line2D
from Bio import SeqIO
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#8a8f98','axes.labelcolor':'#22262c','xtick.color':'#5b6068','ytick.color':'#5b6068','svg.fonttype':'none'})
VIS,FOL,HYB,INK,MUTED,GRID='#2a78d6','#eb6834','#4a3aa7','#22262c','#6b7078','#e6e8eb'
out='/mnt/user-data/outputs/figures/'
vis=str(next(SeqIO.parse('mito/vis.fa','fasta')).seq).upper(); fol=str(next(SeqIO.parse('mito/fol.fa','fasta')).seq).upper()
gb=list(SeqIO.parse('mito/vis.gb','genbank'))[0]
a=mp.Aligner(seq=vis,preset='asm5',n_threads=4); hits=sorted([h for h in a.map(fol,cs=True) if h.mlen>=500],key=lambda h:h.q_st)
# SNP positions (viscosus coordinates) from cs strings
snps=[]
for h in hits:
    r=h.r_st; q=h.q_st
    for m in re.finditer(r'(:\d+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)',h.cs):
        t=m.group(0)
        if t[0]==':': r+=int(t[1:])
        elif t[0]=='*': snps.append(r); r+=1
        elif t[0]=='-': r+=len(t)-1
snps=np.array(snps)
nsub=len(snps); print('SNPs',nsub,'blocks',[(h.q_st,h.q_en,h.r_st,h.r_en,h.strand) for h in hits])
# genes
COMPLEX={'nad':'#1d5fa8','cox':'#1baf7a','cob':'#1baf7a','atp':'#e0a000','ccm':'#8c6d1f','rps':'#c2185b','rpl':'#c2185b','rrn':'#6b7078','rns':'#6b7078','rnl':'#6b7078','trn':'#9aa0a8','tat':'#8c6d1f','mat':'#8c6d1f'}
genes=[]
for f in gb.features:
    if f.type!='gene': continue
    n=f.qualifiers.get('gene',['?'])[0]
    if n.startswith('orf'): continue
    genes.append((n,int(f.location.start),int(f.location.end),f.location.strand))
def gcol(n): return next((c for k,c in COMPLEX.items() if n.startswith(k)),'#9aa0a8')
L=len(vis); Lf=len(fol)
fig=plt.figure(figsize=(13,7.6)); gs=fig.add_gridspec(3,2,width_ratios=[2.6,1],height_ratios=[1,1.0,1.7],hspace=0.55,wspace=0.12)
ax=fig.add_subplot(gs[:,0]); yv,yf=1.0,0.0; H=0.09
# bars
ax.add_patch(Rectangle((0,yv-H),L,2*H,fc='#eaf1fb',ec=VIS,lw=1,zorder=2)); ax.add_patch(Rectangle((0,yf-H),Lf,2*H,fc='#fdeee6',ec=FOL,lw=1,zorder=2))
# ribbons
for h in hits:
    inv=h.strand==-1; c=HYB if inv else '#c9ccd1'
    if inv: poly=[(h.r_st,yv-H),(h.r_en,yv-H),(h.q_st,yf+H),(h.q_en,yf+H)]
    else: poly=[(h.r_st,yv-H),(h.r_en,yv-H),(h.q_en,yf+H),(h.q_st,yf+H)]
    ax.add_patch(Polygon(poly,closed=True,fc=c,ec='none',alpha=0.35 if not inv else 0.45,zorder=1))
    ax.text((h.r_st+h.r_en)/2,0.38 if inv else 0.68,f'{(h.r_en-h.r_st)/1e3:.0f} kb\n{h.mlen/h.blen*100:.2f} % identity'+('\nopposite orientation\n(predominant isomer\nof each individual)' if inv else ''),ha='center',va='center',fontsize=7.5,color=HYB if inv else MUTED,zorder=3)
# inverted repeat marks (777 bp at the two junctions, both genomes)
for x in (65050,162057): ax.add_patch(Rectangle((x,yv-H-0.03),777,2*H+0.06,fc='#d62728',ec='none',zorder=4))
for x in (65043,162041): ax.add_patch(Rectangle((x,yf-H-0.03),777,2*H+0.06,fc='#d62728',ec='none',zorder=4))
# genes on both bars (foliolosus by transferred coordinates through the blocks)
def to_fol(x):
    for h in hits:
        if h.r_st<=x<=h.r_en: return h.q_st+(x-h.r_st) if h.strand==1 else h.q_en-(x-h.r_st)
    return None
for n,s,e,st in genes:
    c=gcol(n); ax.add_patch(Rectangle((s,yv+(0 if st==1 else -H)),max(e-s,400),H,fc=c,ec='none',zorder=5))
    fs,fe=to_fol(s),to_fol(e)
    if fs is not None and fe is not None:
        inv=any(h.strand==-1 and h.r_st<=s<=h.r_en for h in hits); st2=-st if inv else st
        ax.add_patch(Rectangle((min(fs,fe),yf+(0 if st2==1 else -H)),max(abs(fe-fs),400),H,fc=c,ec='none',zorder=5))
    if not n.startswith('trn') and e-s>600: ax.text((s+e)/2,yv+H+0.03,n,ha='center',va='bottom',fontsize=6,rotation=90,color=INK)
ax.set_xlim(-2000,L+2000); ax.set_ylim(-0.25,1.65); ax.set_yticks([yv,yf]); ax.set_yticklabels(['A. viscosus\n454,624 bp','A. foliolosus\n454,671 bp'],fontsize=9,style='italic')
ax.set_xlabel('position (bp)'); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v/1e3:.0f} kb'))
ax.set_title(f'a  Mitogenomes: identical gene content, {nsub} SNPs + 38 indels in 454 kb (0.045 %); the only structural\n    difference is the orientation of a 98-kb segment between 777-bp inverted repeats, a recombination\n    isomer pair present in both individuals (panel d)',loc='left',fontsize=10,color=INK)
h=[Line2D([],[],color='#c9ccd1',lw=6,alpha=0.6,label='collinear'),Line2D([],[],color=HYB,lw=6,alpha=0.6,label='opposite orientation (isomer)'),Line2D([],[],color='#d62728',lw=6,label='777-bp inverted repeat (identical in both)')]+[Line2D([],[],color=c,lw=6,label=k) for k,c in [('nad (complex I)','#1d5fa8'),('cox / cob','#1baf7a'),('atp','#e0a000'),('ccm / tatC','#8c6d1f'),('rps / rpl','#c2185b'),('rRNA','#6b7078'),('tRNA','#9aa0a8')]]
ax.legend(handles=h,frameon=False,fontsize=7,loc='upper left',bbox_to_anchor=(0,1.0),ncol=5)
# SNP density
ax2=fig.add_subplot(gs[0,1]); ax2.spines['left'].set_visible(True); ax2.grid(color=GRID,lw=0.5); ax2.set_axisbelow(True)
hcount,edges=np.histogram(snps,bins=np.arange(0,L+10000,10000)); ax2.bar((edges[:-1]+edges[1:])/2,hcount,width=10000,color=VIS,ec='none')
ax2.axvspan(65050,162834,color=HYB,alpha=0.1,lw=0); ax2.set_xlabel('position on A. viscosus (kb)'); ax2.set_ylabel('SNPs per 10 kb'); ax2.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v/1e3:.0f}'))
ax2.set_title('b  SNP density (shaded: inversion)',loc='left',fontsize=9.5,color=INK)
# dotplot
ax3=fig.add_subplot(gs[2,1]); ax3.spines['left'].set_visible(True); ax3.grid(color=GRID,lw=0.5); ax3.set_axisbelow(True)
for h in hits:
    if h.strand==1: ax3.plot([h.r_st,h.r_en],[h.q_st,h.q_en],color='#5b6068',lw=1.5)
    else: ax3.plot([h.r_st,h.r_en],[h.q_en,h.q_st],color=HYB,lw=1.5)
ax3.set_xlim(0,L); ax3.set_ylim(0,Lf); ax3.set_xlabel('A. viscosus (kb)'); ax3.set_ylabel('A. foliolosus (kb)'); ax3.set_aspect('equal')
for a_ in (ax3.xaxis,ax3.yaxis): a_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v/1e3:.0f}'))
ax3.set_title('c  Dotplot (minimap2 asm5)',loc='left',fontsize=9.5,color=INK)
# panel d: HiFi reads crossing each 777-bp repeat copy (>= 500 bp flank on both sides): contiguous = assembled configuration, split = alternative isomer
ax4=fig.add_subplot(gs[1,1]); ax4.spines['left'].set_visible(True); ax4.grid(axis='x',color=GRID,lw=0.5); ax4.set_axisbelow(True)
data=[('viscosus\ncopy 1',738,38,VIS),('viscosus\ncopy 2',848,49,VIS),('foliolosus\ncopy 1',648,36,FOL),('foliolosus\ncopy 2',670,27,FOL)]
for i,(lab,c,s,col) in enumerate(data):
    tot=c+s; ax4.barh(i,c/tot*100,color=col,ec='none',height=0.62); ax4.barh(i,s/tot*100,left=c/tot*100,color=HYB,ec='none',height=0.62)
    ax4.text(101,i,f'{s/tot*100:.1f} %  ({s} of {tot} reads)',va='center',fontsize=7,color=INK)
ax4.set_yticks(range(4)); ax4.set_yticklabels([d[0] for d in data],fontsize=7,style='italic'); ax4.invert_yaxis(); ax4.set_xlim(0,100); ax4.set_xlabel('reads crossing the 777-bp repeat (%)',fontsize=8)
ax4.set_title('d  Both orientations coexist in each plant: assembled isomer (colour)\n    vs alternative isomer (purple), HiFi reads',loc='left',fontsize=9.5,color=INK)
for ext in ('png','pdf','svg'): fig.savefig(out+'FigG_S_mitogenome_comparison.'+ext,dpi=300 if ext=='png' else None,bbox_inches='tight')
print('done')
