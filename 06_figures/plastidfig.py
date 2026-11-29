"""Plastome comparison of the four Adenocarpus plastomes (CY's final versions, 20-23 Oct 2026): V1MB (Illumina, pure viscosus, west),
ORTS0416 (HiFi/Oatk, viscosus reference individual), ORTS0410 (HiFi/Oatk, foliolosus reference individual), F1MB (Illumina, S12-4 foliolosus).
All four are now in the standard orientation LSC-IRa-SSC-IRb starting at the LSC (V1MB rotated by its 17-bp origin offset to ORTS0416);
between adjacent rows: SNPs (dark ticks) and indels (red ticks) from minimap2 asm5 alignments; counts per region."""
import re, numpy as np, mappy as mp, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#8a8f98','axes.labelcolor':'#22262c','xtick.color':'#5b6068','ytick.color':'#5b6068','svg.fonttype':'none'})
VIS,FOL,HYB,INK,MUTED,GRID='#2a78d6','#eb6834','#4a3aa7','#22262c','#6b7078','#e6e8eb'
out='/mnt/user-data/outputs/figures/'
raw={k:str(next(SeqIO.parse(f'plastid/{k}.fa','fasta')).seq).upper() for k in ['V1MB','F1MB','fol','vis']}
def rc(s): return str(Seq(s).reverse_complement())
def find_ir(s,seedpos=100000):
    seed=s[seedpos:seedpos+100]; j=s.find(rc(seed)); a0,a1,b0,b1=seedpos,seedpos+100,j,j+100
    while a0>0 and b1<len(s) and s[a0-1]==rc(s[b1])[0]: a0-=1; b1+=1
    while a1<len(s) and b0>0 and s[a1]==rc(s[b0-1])[0]: a1+=1; b0-=1
    return a0,a1,b0,b1
seqs={}; IR={}
for k,s in raw.items():
    if k in ('V1MB','F1MB'):   # rotate by the origin offset to the species' Oatk assembly (orientation is already the same)
        ref=raw['vis'] if k=='V1MB' else raw['fol']; h=max(mp.Aligner(seq=ref,preset='asm5').map(s),key=lambda h:h.mlen)
        assert h.strand==1; off=(h.r_st-h.q_st)%len(s); s=s[len(s)-off:]+s[:len(s)-off] if off else s
    a0,a1,b0,b1=find_ir(s); seqs[k]=s; IR[k]=(a0,a1,b0,b1)
    print(k,len(s),'LSC 1-%d IRa %d-%d SSC %d-%d IRb %d-%d'%(a0,a0+1,a1,a1+1,b0,b0+1,b1))
order=['V1MB','vis','fol','F1MB']
label={'V1MB':'V1MB  A. viscosus, Illumina\n(west, 2013 m) 152,730 bp','vis':'ORTS0416  A. viscosus, HiFi\n(Arafo, reference individual) 152,767 bp',
       'fol':'ORTS0410  A. foliolosus, HiFi\n(La Orotava, reference individual) 152,742 bp','F1MB':'F1MB  A. foliolosus, Illumina\n(S12-4, 991 m) 152,736 bp'}
def diffs(r,q):
    a=mp.Aligner(seq=seqs[r],preset='asm5',n_threads=2); hits=[h for h in a.map(seqs[q],cs=True) if h.mlen>1000]
    snp=[];ind=[]
    for h in hits:
        rpos=h.r_st
        for m in re.finditer(r'(:\d+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)',h.cs):
            t=m.group(0)
            if t[0]==':': rpos+=int(t[1:])
            elif t[0]=='*': snp.append(rpos); rpos+=1
            elif t[0]=='+': ind.append(rpos)
            else: ind.append(rpos); rpos+=len(t)-1
    return sorted(snp),sorted(ind),{h.strand for h in hits}
def region(k,p):
    a0,a1,b0,b1=IR[k]; return 'LSC' if p<a0 else 'IRa' if p<a1 else 'SSC' if p<b0 else 'IRb'
fig,ax=plt.subplots(figsize=(13,5.2)); H=0.09; ys={k:3-i for i,k in enumerate(order)}
RC={'LSC':'#f1f2f4','IRa':'#d2d6dc','SSC':'#f1f2f4','IRb':'#d2d6dc'}
rep=open('plastid/plastome_report.txt','w')
for k in order:
    a0,a1,b0,b1=IR[k]; y=ys[k]; col=VIS if k in ('V1MB','vis') else FOL
    for (s,e,nm) in [(0,a0,'LSC'),(a0,a1,'IRa'),(a1,b0,'SSC'),(b0,b1,'IRb')]:
        ax.add_patch(Rectangle((s,y-H),e-s,2*H,fc=RC[nm],ec=col,lw=1.0,zorder=2)); ax.text((s+e)/2,y,f'{nm} {(e-s)/1e3:.1f} kb',ha='center',va='center',fontsize=7,color=INK,zorder=3)
for i in range(3):
    r,q=order[i],order[i+1]; snp,ind,strands=diffs(r,q); y1,y2=ys[r],ys[q]
    cs=Counter(region(r,p) for p in snp); ci=Counter(region(r,p) for p in ind)
    for p in snp: ax.plot([p,p],[y1-H-0.02,y2+H+0.02],color=INK,lw=0.5,alpha=0.8,zorder=1)
    for p in ind: ax.plot([p,p],[y1-H-0.02,y2+H+0.02],color='#d62728',lw=0.5,alpha=0.8,zorder=1)
    same='same' if {r,q} in ({'V1MB','vis'},{'fol','F1MB'}) else 'between species'
    txt=f'{len(snp)} SNPs ({", ".join(f"{v} {kk}" for kk,v in cs.items())}), {len(ind)} indels'
    ax.text(len(seqs[r])+1500,(y1+y2)/2,txt,va='center',fontsize=7.5,color=INK)
    rep.write(f'{q} vs {r} ({same}): {txt}; strands {strands}\n   SNPs {snp}\n   indels {ind}\n')
rep.close()
ax.set_yticks([ys[k] for k in order]); ax.set_yticklabels([label[k] for k in order],fontsize=7.5)
for t,k in zip(ax.get_yticklabels(),order): t.set_color(VIS if k in ('V1MB','vis') else FOL)
ax.set_xlim(-1500,175000); ax.set_ylim(-0.35,3.4); ax.set_xlabel('position (kb, standard orientation LSC – IRa – SSC – IRb)'); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v/1e3:.0f}'))
ax.legend(handles=[Line2D([],[],color=INK,lw=1,label='SNP'),Line2D([],[],color='#d62728',lw=1,label='indel')],frameon=False,fontsize=8,loc='lower right',bbox_to_anchor=(1.0,-0.02),ncol=2)
ax.set_title('Plastomes: two independent assemblies per species (Illumina reference-guided vs HiFi/Oatk de novo); differences between adjacent rows',loc='left',fontsize=10,color=INK)
for ext in ('png','pdf','svg'): fig.savefig(out+'FigG_S_plastome_comparison.'+ext,dpi=300 if ext=='png' else None,bbox_inches='tight')
print(open('plastid/plastome_report.txt').read()[:1500])
