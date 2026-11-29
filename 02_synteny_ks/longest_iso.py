#!/usr/bin/env python3
"""Longest isoform per gene from a GFF3 + protein fasta -> JCVI-style .bed (chrom start end name 0 strand) and .pep.
Works for NCBI RefSeq GFF (protein names from CDS protein_id=) and for BRAKER/gffread GFF3 (protein name = mRNA ID).
Usage: longest_iso.py in.gff[.gz] in.prot.fa[.gz] out_prefix [chrom_regex]"""
import sys, gzip, re, collections
gff, faa, out = sys.argv[1:4]; creg = re.compile(sys.argv[4]) if len(sys.argv) > 4 else None
op = lambda f: gzip.open(f, 'rt') if f.endswith('.gz') else open(f)
mrna = {}; cdslen = collections.Counter(); prot = {}
for line in op(gff):
    if line.startswith('#'): continue
    x = line.rstrip('\n').split('\t')
    if len(x) < 9: continue
    a = dict(kv.split('=', 1) for kv in x[8].split(';') if '=' in kv)
    if x[2] in ('mRNA', 'transcript'):
        mrna[a['ID']] = (x[0], int(x[3]) - 1, int(x[4]), x[6], a.get('Parent', a['ID']))
    elif x[2] == 'CDS':
        for p in a.get('Parent', '').split(','):
            cdslen[p] += int(x[4]) - int(x[3]) + 1
            if 'protein_id' in a: prot[p] = a['protein_id']
best = {}
for m, (c, s, e, st, g) in mrna.items():
    if cdslen[m] == 0: continue
    if creg and not creg.search(c): continue
    if g not in best or cdslen[m] > cdslen[best[g]]: best[g] = m
names = {prot.get(m, m): m for m in best.values()}
# protein fasta: header first token; also try without version suffix
seqs = {}; keep = None
for line in op(faa):
    if line.startswith('>'):
        h = line[1:].split()[0]; keep = h if h in names else (h.rsplit('.', 1)[0] if h.rsplit('.', 1)[0] in names else None)
        if keep: seqs[keep] = []
    elif keep: seqs[keep].append(line.strip())
with open(out + '.bed', 'w') as b, open(out + '.pep', 'w') as p:
    n = 0
    for g, m in best.items():
        nm = prot.get(m, m); key = nm if nm in seqs else nm.rsplit('.', 1)[0]
        if key not in seqs: continue
        c, s, e, st, _ = mrna[m]; b.write(f'{c}\t{s}\t{e}\t{nm}\t0\t{st}\n'); p.write(f'>{nm}\n' + ''.join(seqs[key]) + '\n'); n += 1
print(f'{out}: {len(best)} genes with CDS, {n} written with protein sequence')
