"""Genome report Fig 2d (final): Ks distributions on one (log) axis — A. foliolosus vs A. viscosus orthologues (species split),
Lupinus albus vs A. foliolosus orthologues (genus split), Adenocarpus paralogues (the shared triplication, Adenocarpus clock)
and the SAME paralogue pairs measured in Lupinus (triplication, Lupinus clock); inset: paired Ks, Lupinus vs Adenocarpus.
All Ks from PAML yn00 on codon alignments (same pipeline)."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#8a8f98','axes.labelcolor':'#22262c','xtick.color':'#5b6068','ytick.color':'#5b6068'})
VIS,FOL,HYB,PL,INK,MUTED,GRID='#2a78d6','#eb6834','#4a3aa7','#1baf7a','#22262c','#6b7078','#e6e8eb'; LUP='#8c6d1f'
out='/mnt/user-data/outputs/figures/'
def ks(f):
    d=pd.read_csv(f,sep='\t'); d=d[pd.to_numeric(d.dS,errors='coerce').notna()].copy(); d['dS']=d.dS.astype(float); return d[(d.dS>0.001)&(d.dS<3)]
fv=ks('syn/fv.ks.tsv')
bf=pd.read_csv('lup/synteny_lupinus/fol_hap2.bed',sep='\t',header=None,usecols=[0,3],names=['chr','g']).set_index('g').chr; bv=pd.read_csv('syn/vis_hap2.bed',sep='\t',header=None,usecols=[0,3],names=['chr','g']).set_index('g').chr
fv=fv[fv.geneA.map(bf).values==fv.geneB.map(bv).values]   # orthologous chromosome pairs only (drops paralogous blocks)
lf=ks('syn/Lalb_fol_orthologs.ks.tsv'); ff=ks('syn/ff.ks.tsv'); lp=ks('syn/Lalb_paralogs.ks.tsv')
# paired: Lupinus paralogue pairs <-> the Adenocarpus pairs they were derived from
o2l={}
for l in open('lup/synteny_lupinus/Lalb.fol_hap2.orth.anchors'):
    if l.startswith('#'): continue
    x=l.split('\t'); o2l.setdefault(x[1],x[0])
pr=pd.read_csv('/mnt/user-data/outputs/fir_oct6/fol_paralog_pairs.tsv',sep='\t'); pr['la']=pr.geneA.map(o2l); pr['lb']=pr.geneB.map(o2l); pr=pr.dropna()
m=pr.merge(lp,left_on=['la','lb'],right_on=['geneA','geneB'],suffixes=('_fol','_lalb')); m=m[(m.dS_fol>0.001)&(m.dS_fol<3)]
young=m[(m.dS_fol>0.08)&(m.dS_fol<0.25)]; ratio=(young.dS_lalb/young.dS_fol).median()
lpy=young.rename(columns={'dS_lalb':'dS'})[['dS']]   # Lupinus Ks of the triplication pairs (young Adenocarpus pairs only)
rep=open('syn/ks_report.txt','w')
def mode(d):
    h,e=np.histogram(np.log10(d.dS),bins=80,range=(-3,0.5)); return 10**(e[h.argmax()]+(e[1]-e[0])/2)
for n,d in [('fol-vis orthologues',fv),('Lalb-fol orthologues',lf),('Adenocarpus paralogues (fol)',ff),('Lupinus paralogues (same pairs, all)',lp),('Lupinus paralogues (young triplication pairs)',lpy)]:
    s=f'{n}: n={len(d)}, mode {mode(d):.3f}, median {d.dS.median():.3f}, IQR {d.dS.quantile(.25):.3f}-{d.dS.quantile(.75):.3f}'; print(s); rep.write(s+'\n')
s=f'paired young triplication pairs (fol dS 0.08-0.25): n={len(young)}, median Ks fol {young.dS_fol.median():.3f}, Lupinus {young.dS_lalb.median():.3f}, median ratio Lupinus/Adenocarpus {ratio:.2f}'; print(s); rep.write(s+'\n'); rep.close()
fig,(ax,ins)=plt.subplots(1,2,figsize=(12,4.6),gridspec_kw={'width_ratios':[2.3,1],'wspace':0.25}); bins=np.logspace(-2.7,0.4,60)
for d,c,lab,ls in [(fv,HYB,f'A. foliolosus – A. viscosus orthologues\n(n = {len(fv):,}; mode {mode(fv):.3f})','-'),
                   (lf,LUP,f'Lupinus albus – A. foliolosus orthologues\n(n = {len(lf):,}; mode {mode(lf):.2f})','-'),
                   (ff,FOL,f'A. foliolosus paralogues\n(n = {len(ff):,}; modes {mode(ff):.2f} and ≈ 0.45)','-'),
                   (lpy,LUP,f'Lupinus paralogues, same triplication pairs*\n(n = {len(lpy):,}; mode {mode(lpy):.2f})','--')]:
    h,e=np.histogram(d.dS,bins=bins,density=True); x=np.sqrt(e[1:]*e[:-1]); ax.plot(x,h*x,color=c,lw=1.8,ls=ls,label=lab)   # density per log unit
ax.set_xscale('log'); ax.set_xlim(2e-3,2.5); ax.set_ylim(0,None); ax.grid(color=GRID,lw=0.6,which='major'); ax.set_axisbelow(True)
ax.set_xlabel('synonymous substitutions per synonymous site (Ks, yn00)'); ax.set_ylabel('density (per log Ks)')
top=ax.get_ylim()[1]
for xv,lab,c,yf,ha in [(0.008,'species split',HYB,0.98,'left'),(0.16,'triplication\n(Adenocarpus clock)',FOL,0.98,'right'),(0.20,'genus split',LUP,0.84,'right'),(0.27,'triplication\n(Lupinus clock)',LUP,0.98,'left'),(0.45,'papilionoid WGD',MUTED,0.84,'left')]:
    ax.axvline(xv,color=c,lw=0.8,ls=':',alpha=0.8); ax.text(xv*(1.05 if ha=='left' else 0.95),top*yf,lab,ha=ha,va='top',fontsize=7,color=c)
ax.legend(frameon=False,fontsize=7.5,loc='upper left',bbox_to_anchor=(0.0,0.80),labelspacing=0.9)
ax.text(0.0,-0.17,'* Lupinus orthologues of the A. foliolosus paralogue pairs with Ks 0.08–0.25',transform=ax.transAxes,fontsize=6.5,color=MUTED)
ax.set_title('d  Ks distributions: species split, genus split and the shared whole-genome triplication',loc='left',fontsize=10,color=INK)
ins.grid(color=GRID,lw=0.6); ins.set_axisbelow(True); ins.scatter(young.dS_fol,young.dS_lalb,s=2,color=MUTED,alpha=0.25,rasterized=True)
xx=np.linspace(0.08,0.25,10); ins.plot(xx,xx,color=INK,lw=0.6,ls=':'); ins.plot(xx,xx*ratio,color=LUP,lw=1.2)
ins.set_xlim(0.08,0.25); ins.set_ylim(0,0.8); ins.set_xlabel('Ks of the pair in A. foliolosus'); ins.set_ylabel('Ks of the orthologous pair in L. albus')
ins.set_title(f'e  Same triplication gene pairs in both genera:\n    Lupinus / Adenocarpus Ks = {ratio:.1f}× (median of ratios)',loc='left',fontsize=9.5,color=INK)
fig.savefig(out+'FigG2d_Ks_distributions_v2.png',dpi=300,bbox_inches='tight'); fig.savefig(out+'FigG2d_Ks_distributions_v2.pdf',bbox_inches='tight'); print('done')
