"""Genome report circos (Hirabayashi et al. 2026 Fig. 2 style): A. foliolosus hap2 (right, orange) vs A. viscosus hap2 (left, blue).
Tracks outside-in: ideogram with Mb ticks; gene density (genes per 1 Mb, longest-isoform set); repeat density (Gypsy + Copia + other,
masked fraction per 1 Mb); pericentromeric blocks (> 80 % masked); links = MCScan syntenic blocks (grey) and SyRI inversions >= 50 kb
(purple, dark = confirmed by HiFi reads)."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pycirclize import Circos
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
VIS,FOL,HYB,INK,MUTED='#2a78d6','#eb6834','#4a3aa7','#22262c','#6b7078'
out='/mnt/user-data/outputs/figures/'
rep=pd.read_csv('syn/repeat_density_1Mb.tsv',sep='\t').fillna(0)
sizes={sp: rep[rep.species==sp].groupby('chr').n_bases.sum().to_dict() for sp in ('fol','vis')}
fchr=[f'hap2_chr{i}' for i in range(1,27)]
# sectors: foliolosus 1..26 clockwise on the right, viscosus 26..1 continuing on the left (so chr1 of both meet at the top)
sectors={**{f'F{i}':sizes['fol'][f'hap2_chr{i}'] for i in range(1,27)},**{f'V{i}':sizes['vis'][f'hap2_chr{i}'] for i in range(26,0,-1)}}
bf=pd.read_csv('lup/synteny_lupinus/fol_hap2.bed',sep='\t',header=None,usecols=[0,1,2,3],names=['chr','s','e','g']).set_index('g')
bv=pd.read_csv('syn/vis_hap2.bed',sep='\t',header=None,usecols=[0,1,2,3],names=['chr','s','e','g']).set_index('g')
cls={sp:dict(zip(*[pd.read_csv(f'gs2/{sp}_hap2.classes.tsv',sep='\t',usecols=['gene','cls'])[c].astype(str) for c in ('gene','cls')])) for sp in ('fol','vis')}
def gene_density(b,sz,cm):
    d={}
    k=np.array([cm.get(g,'supported') for g in b.index.str.replace(r'\.t\d+$','',regex=True)])
    for c in sz:
        sel=(b.chr==c).values; g=b[sel]; kk=k[sel]
        edges=np.append(np.arange(0,sz[c],1e6),sz[c]); hs=[np.histogram(g.s[kk==cl].clip(0,sz[c]-1),bins=edges)[0] for cl in ('supported','unsupported','TE-derived')]
        d[c]=(hs,(edges[:-1]+edges[1:])/2,np.diff(edges))
    return d
gd={'fol':gene_density(bf,sizes['fol'],cls['fol']),'vis':gene_density(bv,sizes['vis'],cls['vis'])}
# syntenic blocks from MCScan anchors (fol-vis), >= 10 anchors
blocks=[]; cur=[]
def flush():
    if len(cur)>=10:
        a=bf.loc[[x[0] for x in cur]]; b=bv.loc[[x[1] for x in cur]]
        if a.chr.nunique()==1 and b.chr.nunique()==1: blocks.append((a.chr.iloc[0],a.s.min(),a.e.max(),b.chr.iloc[0],b.s.min(),b.e.max(),len(cur)))
for l in open('lup/synteny/fol_hap2.vis_hap2.anchors'):
    if l.startswith('#'): flush(); cur=[]
    else:
        x=l.split('\t')
        if x[0] in bf.index and x[1] in bv.index: cur.append((x[0],x[1]))
flush(); blocks=pd.DataFrame(blocks,columns=['fc','fs','fe','vc','vs','ve','n']); print('syntenic blocks',len(blocks))
inv=pd.read_csv('/mnt/user-data/outputs/sv_inversions_syri_vs_sniffles.tsv',sep='\t')
bed=pd.read_csv('oct4/sv/syri_inversions_all.bed',sep='\t',header=None,names=['chr','s','e','t','len','q'])
qmap={(r.chr,r.s+1):r.q for r in bed.itertuples()}; qmap.update({(r.chr,r.s):r.q for r in bed.itertuples()})
inv['vis_region']=[qmap.get((c,s)) for c,s in zip(inv.chr,inv.syri_start)]; print('inversions with query coords:',inv.vis_region.notna().sum(),'of',len(inv))
circos=Circos(sectors,space=1.2,start=0,end=360)
gmax=max(sum(v[0]).max() for sp in gd for v in gd[sp].values())
for sec in circos.sectors:
    sp='fol' if sec.name[0]=='F' else 'vis'; n=int(sec.name[1:]); chrom=f'hap2_chr{n}'; col=FOL if sp=='fol' else VIS
    # ideogram
    t=sec.add_track((93,97)); t.axis(fc=col,ec='none'); t.xticks_by_interval(10e6,label_formatter=lambda v:f'{v/1e6:.0f}',label_size=5,tick_length=1.5,label_orientation='vertical')
    sec.text(f'{n}',r=101,size=7,color=col)
    # gene density
    (hs,hu,ht),x,w=gd[sp][chrom]; t2=sec.add_track((80,91),r_pad_ratio=0.05); t2.axis(fc='#f4f5f7',ec='none')
    t2.bar(x,hs,width=w,color='#1baf7a',ec='none',vmin=0,vmax=gmax); t2.bar(x,hu,bottom=hs,width=w,color='#a9e3cc',ec='none',vmin=0,vmax=gmax); t2.bar(x,ht,bottom=hs+hu,width=w,color='#d9d9d9',ec='none',vmin=0,vmax=gmax)
    # repeat density stacked (Gypsy, Copia, other) per 1 Mb window
    r=rep[(rep.species==sp)&(rep.chr==chrom)].sort_values('window_start'); r=r[r.window_start+r.n_bases<=sizes[sp][chrom]+1]; xr=r.window_start.values+r.n_bases.values/2
    tot=np.maximum(r.Gypsy.values+r.Copia.values,1e-9); sc=np.where(tot>1,1/tot,1.0); gy=r.Gypsy.values*sc; cp=r.Copia.values*sc; ot=np.clip(r.masked_frac.values-gy-cp,0,1-gy-cp)
    t3=sec.add_track((66,78),r_pad_ratio=0.05); t3.axis(fc='#f4f5f7',ec='none')
    t3.bar(xr,gy,width=r.n_bases.values,color=HYB,ec='none',vmin=0,vmax=1); t3.bar(xr,cp,bottom=gy,width=r.n_bases.values,color='#1d5fa8',ec='none',vmin=0,vmax=1,alpha=0.6); t3.bar(xr,ot,bottom=gy+cp,width=r.n_bases.values,color='#d2d6dc',ec='none',vmin=0,vmax=1)
    # pericentromeric block
    peri=r[r.masked_frac>0.8]
    if len(peri):
        t4=sec.add_track((62,64)); t4.axis(fc='none',ec='none')
        t4.rect(peri.window_start.min(),(peri.window_start+peri.n_bases).max(),fc=INK,ec='none')
# links: synteny (grey) then inversions (purple) on top
for b in blocks.itertuples():
    nf=int(b.fc.replace('hap2_chr','')); nv=int(b.vc.replace('hap2_chr',''))
    circos.link((f'F{nf}',b.fs,b.fe),(f'V{nv}',b.vs,b.ve),color='#c9ccd1' if nf==nv else '#e9c9a8',alpha=0.5 if nf==nv else 0.35,r1=60,r2=60)
for v in inv.itertuples():
    nf=int(v.chr.replace('hap2_chr','')); q=v.vis_region if 'vis_region' in inv.columns else None
    try:
        qc,qr=q.split(':'); qs,qe=[int(x) for x in qr.split('-')]; nv=int(qc.replace('hap2_chr',''))
    except Exception: continue
    circos.link((f'F{nf}',v.syri_start,v.syri_end),(f'V{nv}',qs,qe),color=HYB if v.confirmed else '#b7aee0',alpha=0.9 if v.confirmed else 0.7,r1=60,r2=60,direction=0)
fig=circos.plotfig(figsize=(10,10),dpi=300)
fig.text(0.5,1.0,'Circos: A. foliolosus hap2 (right, orange) vs A. viscosus hap2 (left, blue)',ha='center',va='bottom',fontsize=11,color=INK)
h=[Patch(fc='#1baf7a',label='genes per 1 Mb: supported models (orthologue, BUSCO or Pfam)'),Patch(fc='#a9e3cc',label='unsupported models'),Patch(fc='#d9d9d9',label='TE-derived models'),Patch(fc=HYB,label='Gypsy'),Patch(fc='#1d5fa8',alpha=0.6,label='Copia'),Patch(fc='#d2d6dc',label='other repeats (masked fraction, 0–1)'),Patch(fc=INK,label='pericentromeric block (> 80 % masked)'),
   Patch(fc='#c9ccd1',label='syntenic block (MCScan, ≥ 10 anchors)'),Patch(fc='#e9c9a8',label='paralogous block (triplication)'),Patch(fc=HYB,label='inversion ≥ 50 kb, read-confirmed'),Patch(fc='#b7aee0',label='inversion ≥ 50 kb, assembly only')]
fig.legend(handles=h,frameon=False,fontsize=7.5,loc='upper center',ncol=3,bbox_to_anchor=(0.5,-0.005))
fig.savefig(out+'FigG_circos_fol_vis.png',dpi=300,bbox_inches='tight'); fig.savefig(out+'FigG_circos_fol_vis.pdf',bbox_inches='tight'); fig.savefig(out+'FigG_circos_fol_vis.svg',bbox_inches='tight'); print('done')
