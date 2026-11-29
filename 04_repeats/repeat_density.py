#!/usr/bin/env python3
"""Genome report panel b: repeat density along each chromosome, both species (foliolosus frame numbering).
Soft-masked bases (lowercase) in the final masked assemblies = RepeatMasker/RepeatModeler repeats (CY).
If a RepeatMasker .out file is given, repeat CLASS densities (LTR/Gypsy, LTR/Copia, LINE, DNA, Simple, other) are added.
Usage (Slurm or login node, ~5 min):  module load StdEnv/2023 python/3.11 scipy-stack
   python3 repeat_density.py                              # masked fraction only, 1-Mb windows
   python3 repeat_density.py fol=/path/fol.out vis=/path/vis.out   # with class breakdown
Output: results/repeats/repeat_density_1Mb.tsv (species, chr, window_start, n_bases, masked_frac, [classes...])"""
import sys, os, gzip, re, collections
import pandas as pd
BASE = os.path.expanduser('~/projects/def-cronk/dmpercy')
V2 = f'{BASE}/refs/plants/v2'; R = f'{BASE}/results/repeats'; os.makedirs(R, exist_ok=True)
WIN = 1_000_000
outs = dict(a.split('=', 1) for a in sys.argv[1:])
rows = []
for sp in ['fol', 'vis']:
    fa = f'{V2}/{sp}_hap2.masked.fa'
    name, seq = None, []
    def flush():
        if name is None or not name.startswith('hap2_chr'): return
        s = ''.join(seq)
        for w0 in range(0, len(s), WIN):
            chunk = s[w0:w0 + WIN]
            low = sum(1 for c in chunk if c.islower()); n = chunk.count('N') + chunk.count('n')
            rows.append(dict(species=sp, chr=name, window_start=w0, n_bases=len(chunk), n_N=n, masked_frac=low / max(1, len(chunk) - n)))
    for line in open(fa):
        if line.startswith('>'):
            flush(); name = line[1:].split()[0]; seq = []
        else: seq.append(line.strip())
    flush()
    print(sp, 'done', sum(r['species'] == sp for r in rows), 'windows')
df = pd.DataFrame(rows)

# optional class breakdown from RepeatMasker .out (columns: score div del ins query qstart qend qleft strand repeat class/family ...)
CLS = {'LTR/Gypsy': 'Gypsy', 'LTR/Copia': 'Copia'}
def cls_of(c):
    if c in CLS: return CLS[c]
    if c.startswith('LTR'): return 'LTR_other'
    if c.startswith('LINE') or c.startswith('SINE'): return 'LINE_SINE'
    if c.startswith('DNA') or c.startswith('RC'): return 'DNA'
    if c.startswith('Simple') or c.startswith('Low') or c.startswith('Satellite'): return 'Simple_Satellite'
    return 'Unknown_other' if c.startswith('Unknown') else 'other'
for sp, f in outs.items():
    acc = collections.defaultdict(lambda: collections.defaultdict(int))
    op = gzip.open if f.endswith('.gz') else open
    for line in op(f, 'rt'):
        x = line.split()
        if len(x) < 11 or not x[0].isdigit(): continue
        q, s, e, c = x[4], int(x[5]), int(x[6]), x[10]
        if not q.startswith('hap2_chr'): continue
        k = cls_of(c)
        # distribute the repeat across the 1-Mb windows it spans
        for w0 in range(s // WIN * WIN, e, WIN): acc[(q, w0)][k] += min(e, w0 + WIN) - max(s, w0)
    for (q, w0), d in acc.items():
        i = df.index[(df.species == sp) & (df.chr == q) & (df.window_start == w0)]
        for k, v in d.items(): df.loc[i, k] = v / WIN
    print(sp, 'classes added from', f)
df.to_csv(f'{R}/repeat_density_1Mb.tsv', sep='\t', index=False, float_format='%.4f')
print('->', f'{R}/repeat_density_1Mb.tsv')
print(df.groupby('species').masked_frac.describe())
