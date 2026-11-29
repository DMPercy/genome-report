"""Combined organelle supplementary figure: mitogenome panels (a-d) above the four-plastome comparison (e), drawn natively so PDF/SVG are vector."""
import re, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
out='/mnt/user-data/outputs/figures/'
FIG=plt.figure(figsize=(13,13.2)); subs=FIG.subfigures(2,1,height_ratios=[7.6,5.6],hspace=0.04)
def run(path,sub,subst):
    src=open(path).read()
    for a,b in subst: assert a in src,(path,a); src=src.replace(a,b)
    src=re.sub(r"for ext in \('png','pdf','svg'\): fig\.savefig\(.*\n","",src)
    ns={'SUB':sub}; exec(compile(src,path,'exec'),ns)
run('mito/mitofig.py',subs[0],[("fig=plt.figure(figsize=(13,7.6)); gs=fig.add_gridspec","fig=SUB; gs=fig.add_gridspec")])
run('plastid/plastidfig.py',subs[1],[("fig,ax=plt.subplots(figsize=(13,5.2))","fig=SUB; ax=fig.add_subplot(111)"),
    ("ax.set_title('Plastomes: two independent","ax.set_title('e  Plastomes: two independent")])
for ext in ('png','pdf','svg'): FIG.savefig(out+'FigG_S_organelles_combined.'+ext,dpi=300 if ext=='png' else None,bbox_inches='tight')
print('combined done')
