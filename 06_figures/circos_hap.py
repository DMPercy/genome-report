"""Per-species haplotype circos (Hirabayashi et al. 2026 Fig. 2 style): hap2 (right, primary assembly) vs hap1 (left) of one
Adenocarpus reference individual. Tracks outside-in: ideogram with 10-Mb ticks; gene density (genes per 1 Mb; dark = models that
survive the TE-derived-model filter, light = flagged); repeat density (Gypsy + Copia + other, masked fraction per 1 Mb);
pericentromeric blocks (> 80 % masked); links = MCScan hap1-hap2 syntenic blocks (grey; tan = between non-homologous chromosomes)
and SyRI inversions >= 50 kb (purple; dark = confirmed by HiFi reads [Sniffles], light = assembly only / not tested).
usage: python syn/circos_hap.py fol|vis"""
import sys, pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pycirclize import Circos
from matplotlib.patches import Patch
VIS,FOL,HYB,INK,MUTED='#2a78d6','#eb6834','#4a3aa7','#22262c','#6b7078'
sp=sys.argv[1]; col=FOL if sp=='fol' else VIS; name='A. foliolosus (ORTS0410)' if sp=='fol' else 'A. viscosus (ORTS0416)'
out='/mnt/user-data/outputs/figures/'; d=f'hap/hap_circos/{sp}/'
rep2=pd.read_csv('syn/repeat_density_1Mb.tsv',sep='\t').fillna(0); rep2=rep2[rep2.species==sp]
rep1=pd.read_csv(d+f'{sp}_hap1_repeat_density_1Mb.tsv',sep='\t').fillna(0)
rep={'h2':rep2,'h1':rep1}
sizes={h: rep[h].groupby('chr').n_bases.sum().to_dict() for h in rep}
chrs=[f'hap2_chr{i}' for i in range(1,27)]
sectors={**{f'B{i}':sizes['h2'][f'hap2_chr{i}'] for i in range(1,27)},**{f'A{i}':sizes['h1'][f'hap2_chr{i}'] for i in range(26,0,-1)}}
b2=pd.read_csv(d+'h2.bed',sep='\t',header=None,usecols=[0,1,2,3],names=['chr','s','e','g']).set_index('g')
b1=pd.read_csv(d+'h1.bed',sep='\t',header=None,usecols=[0,1,2,3],names=['chr','s','e','g']).set_index('g')
# gene-model evidence classes (gene_support_v2 + local classes: supported = orthologue/Lupinus/paralogue anchor, BUSCO or Pfam;
# TE-derived = >= 70 % of CDS in interspersed repeats; unsupported = neither)
cls={}
for h,f in (('h2',f'{sp}_hap2'),('h1',f'{sp}_hap1')):
    c=pd.read_csv(f'gs2/{f}.classes.tsv',sep='\t',usecols=['gene','cls']); cls[h]=dict(zip(c.gene.astype(str),c.cls))
def gene_density(b,sz,cm):
    d_={}
    gid=b.index.str.replace(r'\.t\d+$','',regex=True); k=np.array([cm.get(g,'supported') for g in gid])
    for c in chrs:
        sel=(b.chr==c).values; g=b[sel]; kk=k[sel]
        edges=np.append(np.arange(0,sz[c],1e6),sz[c]); hs=[np.histogram(g.s[kk==cl].clip(0,sz[c]-1),bins=edges)[0] for cl in ('supported','unsupported','TE-derived')]
        d_[c]=(hs,(edges[:-1]+edges[1:])/2,np.diff(edges))
    return d_
gd={'h2':gene_density(b2,sizes['h2'],cls['h2']),'h1':gene_density(b1,sizes['h1'],cls['h1'])}
# syntenic blocks hap1-hap2 (anchors: col0 = h1 id, col1 = h2 id), >= 10 anchors
blocks=[]; cur=[]
def flush():
    if len(cur)>=10:
        a=b1.loc[[x[0] for x in cur]]; b=b2.loc[[x[1] for x in cur]]
        if a.chr.nunique()==1 and b.chr.nunique()==1: blocks.append((a.chr.iloc[0],a.s.min(),a.e.max(),b.chr.iloc[0],b.s.min(),b.e.max(),len(cur)))
for l in open(d+'h1.h2.anchors'):
    if l.startswith('#'): flush(); cur=[]
    else:
        x=l.split('\t')
        if x[0] in b1.index and x[1] in b2.index: cur.append((x[0],x[1]))
        elif x[1] in b1.index and x[0] in b2.index: cur.append((x[1],x[0]))
flush(); blocks=pd.DataFrame(blocks,columns=['c1','s1','e1','c2','s2','e2','n']); print('syntenic blocks',len(blocks),'same chr',(blocks.c1==blocks.c2).sum())
# inversions (SyRI, ref = hap2, col 6 = hap1 region) >= 50 kb; Sniffles (reads on hap2) confirmation by >= 50 % reciprocal overlap
inv=pd.read_csv(d+'syri_inversions_all.bed',sep='\t',header=None,names=['chr','s','e','t','len','q']); inv=inv[inv.len>=50000].copy()
try: sn=pd.read_csv(d+'sniffles_inversions.bed',sep='\t',header=None,names=['chr','s','e','t','len','gt']); have_sn=True
except FileNotFoundError: sn=None; have_sn=False
def confirmed(r):
    if not have_sn: return None
    s=sn[sn.chr==r.chr]; ov=np.minimum(s.e,r.e)-np.maximum(s.s,r.s); return bool(((ov>=0.5*(r.e-r.s))&(ov>=0.5*(s.e-s.s))).any())
inv['confirmed']=[confirmed(r) for r in inv.itertuples()]
print('inversions >=50 kb',len(inv),'confirmed',inv.confirmed.sum() if have_sn else 'n/a (no Sniffles)','total length Mb',inv.len.sum()/1e6)
inv.to_csv(out+f'hap_inversions_{sp}_h1h2_50kb.tsv',sep='\t',index=False)
circos=Circos(sectors,space=1.2,start=0,end=360)
gmax=max(sum(v[0]).max() for h in gd for v in gd[h].values())
for sec in circos.sectors:
    h='h2' if sec.name[0]=='B' else 'h1'; n=int(sec.name[1:]); chrom=f'hap2_chr{n}'; c=col if h=='h2' else '#8d93a0'
    t=sec.add_track((93,97)); t.axis(fc=c,ec='none'); t.xticks_by_interval(10e6,label_formatter=lambda v:f'{v/1e6:.0f}',label_size=5,tick_length=1.5,label_orientation='vertical')
    sec.text(f'{n}',r=101,size=7,color=c)
    (hs,hu,ht),x,w=gd[h][chrom]; t2=sec.add_track((80,91),r_pad_ratio=0.05); t2.axis(fc='#f4f5f7',ec='none')
    t2.bar(x,hs,width=w,color='#1baf7a',ec='none',vmin=0,vmax=gmax); t2.bar(x,hu,bottom=hs,width=w,color='#a9e3cc',ec='none',vmin=0,vmax=gmax); t2.bar(x,ht,bottom=hs+hu,width=w,color='#d9d9d9',ec='none',vmin=0,vmax=gmax)
    r=rep[h][rep[h].chr==chrom].sort_values('window_start'); r=r[r.window_start+r.n_bases<=sizes[h][chrom]+1]; xr=r.window_start.values+r.n_bases.values/2
    tot=np.maximum(r.Gypsy.values+r.Copia.values,1e-9); sc=np.where(tot>1,1/tot,1.0); gy=r.Gypsy.values*sc; cp=r.Copia.values*sc; ot=np.clip(r.masked_frac.values-gy-cp,0,1-gy-cp)
    t3=sec.add_track((66,78),r_pad_ratio=0.05); t3.axis(fc='#f4f5f7',ec='none')
    t3.bar(xr,gy,width=r.n_bases.values,color=HYB,ec='none',vmin=0,vmax=1); t3.bar(xr,cp,bottom=gy,width=r.n_bases.values,color='#1d5fa8',ec='none',vmin=0,vmax=1,alpha=0.6); t3.bar(xr,ot,bottom=gy+cp,width=r.n_bases.values,color='#d2d6dc',ec='none',vmin=0,vmax=1)
    peri=r[r.masked_frac>0.8]
    if len(peri):
        t4=sec.add_track((62,64)); t4.axis(fc='none',ec='none'); t4.rect(peri.window_start.min(),(peri.window_start+peri.n_bases).max(),fc=INK,ec='none')
for b in blocks.itertuples():
    n1=int(b.c1.replace('hap2_chr','')); n2=int(b.c2.replace('hap2_chr',''))
    circos.link((f'B{n2}',b.s2,b.e2),(f'A{n1}',b.s1,b.e1),color='#c9ccd1' if n1==n2 else '#e9c9a8',alpha=0.55 if n1==n2 else 0.18,r1=60,r2=60)
for v in inv.itertuples():
    n2=int(v.chr.replace('hap2_chr','')); qc,qr=v.q.split(':'); qs,qe=[int(x) for x in qr.split('-')]; n1=int(qc.replace('hap2_chr',''))
    circos.link((f'B{n2}',v.s,v.e),(f'A{n1}',qs,qe),color=HYB if v.confirmed else '#b7aee0',alpha=0.9 if v.confirmed else 0.7,r1=60,r2=60,direction=0)
fig=circos.plotfig(figsize=(10,10),dpi=300)
fig.text(0.5,1.0,f'Circos: {name} — hap2 (right, primary) vs hap1 (left)',ha='center',va='bottom',fontsize=11,color=INK,style='italic')
inv_lab=f'inversion ≥ 50 kb, read-confirmed (Sniffles)' if have_sn else 'inversion ≥ 50 kb (read test not available)'
h_=[Patch(fc='#1baf7a',label='genes per 1 Mb: supported models (orthologue, BUSCO or Pfam)'),Patch(fc='#a9e3cc',label='unsupported models'),Patch(fc='#d9d9d9',label='TE-derived models'),Patch(fc=HYB,label='Gypsy'),Patch(fc='#1d5fa8',alpha=0.6,label='Copia'),Patch(fc='#d2d6dc',label='other repeats (masked fraction, 0–1)'),Patch(fc=INK,label='pericentromeric block (> 80 % masked)'),
   Patch(fc='#c9ccd1',label='syntenic block hap1–hap2 (MCScan, ≥ 10 anchors)'),Patch(fc='#e9c9a8',label='block between non-homologous chromosomes'),Patch(fc=HYB if have_sn else '#b7aee0',label=inv_lab)]+([Patch(fc='#b7aee0',label='inversion ≥ 50 kb, assembly only')] if have_sn else [])
fig.legend(handles=h_,frameon=False,fontsize=7.5,loc='upper center',ncol=3,bbox_to_anchor=(0.5,-0.005))
for ext in ('png','pdf','svg'): fig.savefig(out+f'FigG_circos_{sp}_h1h2.'+ext,dpi=300 if ext=='png' else None,bbox_inches='tight')
print('done')
