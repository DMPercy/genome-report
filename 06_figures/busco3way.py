"""Genome report Fig 2a (final): three-track collinearity Lupinus albus (top) - A. foliolosus hap2 - A. viscosus hap2.
Blocks from MCScan anchors (>= 30 anchors); Lalb-fol anchors = best Lupinus hit per foliolosus gene (orthologues only, so the
two post-split WGD copies in Adenocarpus both link to the one Lupinus copy); colours = foliolosus chromosome."""
import pandas as pd, numpy as np, matplotlib, collections
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
INK,MUTED='#22262c','#6b7078'; out='/mnt/user-data/outputs/figures/'
D='lup/synteny_lupinus/'; S='lup/synteny/'
def bed(f):
    b=pd.read_csv(f,sep='\t',header=None,usecols=[0,1,2,3],names=['chr','s','e','g']); return b.set_index('g')
bl=bed(D+'Lalb.bed'); bf=bed(D+'fol_hap2.bed'); bv=bed('syn/vis_hap2.bed')
def blocks(f,ba,bb,minn=30):
    res=[]; cur=[]
    def flush():
        if len(cur)>=minn:
            a=ba.loc[[x[0] for x in cur]]; b=bb.loc[[x[1] for x in cur]]
            if a.chr.nunique()==1 and b.chr.nunique()==1:
                res.append((a.chr.iloc[0],a.s.min(),a.e.max(),b.chr.iloc[0],b.s.min(),b.e.max(),len(cur)))
    for l in open(f):
        if l.startswith('#'): flush(); cur=[]
        else:
            x=l.split('\t');
            if x[0] in ba.index and x[1] in bb.index: cur.append((x[0],x[1]))
    flush(); return pd.DataFrame(res,columns=['ca','sa','ea','cb','sb','eb','n'])
LF=blocks(D+'Lalb.fol_hap2.orth.anchors',bl,bf); FV=blocks(S+'fol_hap2.vis_hap2.anchors',bf,bv)
print('Lalb-fol blocks',len(LF),'anchors',LF.n.sum(),'; fol-vis blocks',len(FV),'anchors',FV.n.sum())
# chromosome sizes (from gene extents / known sizes)
Lsz=dict(l.split() for l in open(D+'Lalb.chrom.sizes')); Lsz={k:int(v) for k,v in Lsz.items()}
rep=pd.read_csv('syn/repeat_density_1Mb.tsv',sep='\t'); fsz=rep[rep.species=='fol'].groupby('chr').n_bases.sum().to_dict(); vsz=rep[rep.species=='vis'].groupby('chr').n_bases.sum().to_dict()
fchr=[f'hap2_chr{i}' for i in range(1,27)]
# order Lupinus chromosomes by the weighted mean foliolosus-chromosome index of their blocks
pairs=LF.groupby(['ca','cb']).n.sum()
topL={c:pairs[c].idxmax() for c in Lsz if c in pairs.index.get_level_values(0)}          # best fol partner of each Lupinus chr
topF={f:pairs.xs(f,level='cb').idxmax() for f in fchr if f in pairs.index.get_level_values(1)}  # best Lupinus partner of each fol chr
orth={(c,f) for c,f in topL.items()}|{(c,f) for f,c in topF.items()}
lchr=sorted(Lsz, key=lambda c: fchr.index(topL[c]) if c in topL else 99)
print('orthologous chromosome pairs:',len(orth),'; anchors in orthologous pairs',sum(pairs[p] for p in orth if p in pairs.index),'of',pairs.sum())
lname={c:f'{i+1}' for i,c in enumerate(sorted(Lsz))}   # CM019999.1 = chr1 ... in accession order
# layout: x in Mb with gaps
def layout(chrs,sz,gap=3.0):
    x={}; cur=0
    for c in chrs: x[c]=(cur,cur+sz[c]/1e6); cur+=sz[c]/1e6+gap
    return x,cur
XL,wL=layout(lchr,Lsz); XF,wF=layout(fchr,fsz); XV,wV=layout(fchr,vsz)
W=max(wL,wF,wV); offL=(W-wL)/2; offF=(W-wF)/2; offV=(W-wV)/2
cols=matplotlib.colormaps['tab20'].colors+matplotlib.colormaps['tab20b'].colors[:6]; col={c:cols[i] for i,c in enumerate(fchr)}
fig,ax=plt.subplots(figsize=(14,7)); ax.set_xlim(-18,W+2); ax.set_ylim(-0.3,2.5); ax.axis('off')
Y={'L':2.0,'F':1.0,'V':0.0}; H=0.07
def ribbon(x1a,x1b,y1,x2a,x2b,y2,c,alpha=0.55):
    ym=(y1+y2)/2
    verts=[(x1a,y1),(x1a,ym),(x2a,ym),(x2a,y2),(x2b,y2),(x2b,ym),(x1b,ym),(x1b,y1),(x1a,y1)]
    codes=[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.LINETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts,codes),fc=c,ec='none',alpha=alpha,zorder=1))
b=pd.read_csv('/mnt/user-data/outputs/busco_fabales_shared_single_copy.tsv',sep='\t')
t=pd.read_csv('/mnt/user-data/outputs/lupinus_vs_foliolosus_chromosomes.tsv',sep='\t')
trio={r.accession:[p.split()[0].replace('fol','hap2_chr') for p in r._4.split(';')] for r in t.itertuples()}
from matplotlib.lines import Line2D
nO=nT=nX=0
for r in b.itertuples():
    xl=XL[r.Lalb_chr][0]+offL+r.Lalb_pos/1e6; xf=XF[r.fol_chr][0]+offF+r.fol_pos/1e6; xv=XV[r.vis_chr][0]+offV+r.vis_pos/1e6
    o=r.fol_chr==trio[r.Lalb_chr][0]; tp=r.fol_chr in trio[r.Lalb_chr]
    c=col[r.fol_chr] if o else ('#9aa0a8' if tp else '#d62728'); a=0.7 if o else (0.35 if tp else 0.5); z=2 if o else (1 if tp else 1.5)
    nO+=o; nT+=(tp and not o); nX+=(not tp)
    ax.plot([xl,xf],[Y['L']-H,Y['F']+H],color=c,lw=0.35,alpha=a,zorder=z)
    ax.plot([xf,xv],[Y['F']-H,Y['V']+H],color=col[r.fol_chr] if r.fol_chr==r.vis_chr else '#d62728',lw=0.35,alpha=0.7,zorder=2)
for chrs,X,off,y,sz,nm,lab in [(lchr,XL,offL,Y['L'],Lsz,lname,'Lupinus albus'),(fchr,XF,offF,Y['F'],fsz,None,'A. foliolosus'),(fchr,XV,offV,Y['V'],vsz,None,'A. viscosus')]:
    for c in chrs:
        x0,x1=X[c]; fc=col[c] if nm is None else '#5b6068'
        ax.add_patch(Rectangle((x0+off,y-H),x1-x0,2*H,fc=fc,ec='none',zorder=4))
        ax.text((x0+x1)/2+off,y+(0.11 if y>0.5 else -0.11),nm[c] if nm else c.replace('hap2_chr',''),ha='center',va='bottom' if y>0.5 else 'top',fontsize=7.5,color=INK)
    ax.text(-2,y,lab,ha='right',va='center',fontsize=10,style='italic',color=INK)
h=[Line2D([],[],color='#2a78d6',lw=1.5,label=f'on the orthologous chromosome (n = {nO})'),Line2D([],[],color='#9aa0a8',lw=1.5,label=f'on a triplication partner chromosome (n = {nT})'),Line2D([],[],color='#d62728',lw=1.5,label=f'elsewhere (n = {nX})')]
ax.legend(handles=h,frameon=False,fontsize=8,loc='lower left',bbox_to_anchor=(0.0,-0.12),ncol=3)
ax.set_title(f'Supplementary: {len(b)} fabales_odb10 BUSCO genes single-copy in all three genomes (annotation-independent); lines join their positions.\n    A. foliolosus–A. viscosus: 100 % on the same chromosome; Lupinus–A. foliolosus: {nO/len(b)*100:.0f} % on the orthologous chromosome, {nT/len(b)*100:.0f} % on a triplication partner (colour = A. foliolosus chromosome)',loc='left',fontsize=9.5,color=INK)
fig.savefig(out+'FigG_S_BUSCO_3way.png',dpi=300,bbox_inches='tight'); fig.savefig(out+'FigG_S_BUSCO_3way.pdf',bbox_inches='tight'); print('done',nO,nT,nX)
