#!/usr/bin/env python3
"""Ks (dS) for gene pairs with PAML yn00, no external aligner: protein pairwise alignment (Biopython, BLOSUM62, global),
back-translated to codons.  Usage: ks_yn00.py pairs.tsv cds.fa out.tsv [ncpu]   (pairs.tsv: geneA<TAB>geneB per line, header ok)
cds.fa must contain both genes of every pair (names = first token of the header)."""
import sys, os, re, subprocess, tempfile, multiprocessing as mp
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner, substitution_matrices
pairs_f, cds_f, out_f = sys.argv[1:4]; ncpu = int(sys.argv[4]) if len(sys.argv) > 4 else 8
cds = {r.id: str(r.seq).upper() for r in SeqIO.parse(cds_f, 'fasta')}
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = 'global'
CTL = "seqfile = {seq}\noutfile = {out}\nverbose = 0\nicode = 0\nweighting = 0\ncommonf3x4 = 0\n"
def ks(pair):
    a, b = pair
    if a not in cds or b not in cds: return (a, b, 'NA', 'NA', 0)
    ca, cb = cds[a], cds[b]; ca = ca[:len(ca) // 3 * 3]; cb = cb[:len(cb) // 3 * 3]
    pa, pb = str(Seq(ca).translate()).rstrip('*'), str(Seq(cb).translate()).rstrip('*')
    if '*' in pa or '*' in pb or len(pa) < 30 or len(pb) < 30: return (a, b, 'NA', 'NA', 0)
    try: aln = al.align(pa, pb)[0]
    except Exception: return (a, b, 'NA', 'NA', 0)
    A, B = aln[0], aln[1]; i = j = 0; cod_a = []; cod_b = []
    for x, y in zip(A, B):
        if x != '-' and y != '-': cod_a.append(ca[3 * i:3 * i + 3]); cod_b.append(cb[3 * j:3 * j + 3])
        if x != '-': i += 1
        if y != '-': j += 1
    n = len(cod_a)
    if n < 30: return (a, b, 'NA', 'NA', n)
    with tempfile.TemporaryDirectory() as d:
        seq = os.path.join(d, 'p.phy'); out = os.path.join(d, 'p.out'); ctl = os.path.join(d, 'yn00.ctl')
        open(seq, 'w').write(f"2 {3 * n}\nA  {''.join(cod_a)}\nB  {''.join(cod_b)}\n")
        open(ctl, 'w').write(CTL.format(seq=seq, out=out))
        try: subprocess.run(['yn00', ctl], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
        except Exception: return (a, b, 'NA', 'NA', n)
        if not os.path.exists(out): return (a, b, 'NA', 'NA', n)
        txt = open(out).read()
        sec = txt.split('(B) Yang & Nielsen (2000) method')[-1]
        row = next((l for l in sec.split('\n') if '+-' in l and not l.strip().startswith('seq')), None)
        if not row: return (a, b, 'NA', 'NA', n)
        nums = [float(v) for v in row.replace('+-', ' ').split() if re.match(r'^-?\d*\.?\d+(e-?\d+)?$', v)]
        # columns: seq seq S N t kappa omega dN SE dS SE
        if len(nums) < 11: return (a, b, 'NA', 'NA', n)
        dN, dS = nums[7], nums[9]
        return (a, b, dN, dS, n)
pairs = []
for l in open(pairs_f):
    x = l.rstrip('\n').split('\t')
    if len(x) < 2 or x[0] in ('geneA', 'A', '#'): continue
    pairs.append((x[0], x[1]))
with mp.Pool(ncpu) as p: res = p.map(ks, pairs, chunksize=20)
with open(out_f, 'w') as o:
    o.write('geneA\tgeneB\tdN\tdS\tcodons\n')
    for r in res: o.write('\t'.join(map(str, r)) + '\n')
ok = sum(1 for r in res if r[3] != 'NA'); print(f'{out_f}: {ok} of {len(res)} pairs with Ks')
