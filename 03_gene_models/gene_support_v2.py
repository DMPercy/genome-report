"""Per-gene support table for one haplotype annotation, version 2 (8 Oct 2026).
Fixes: two-pass GFF parsing (the viscosus gff3 lists CDS/exon lines before their mRNA line, so the one-pass parser attributed
CDS to the wrong record); anchor ids with isoform suffixes (g1.t1) are matched to gene ids; Pfam domains are read from the
EggNOG table so that a hit without any domain can be told apart from a real functional annotation.
Columns: gene chr start end length cds_len n_cds_exons te_frac anchor_other anchor2 anchor_hap busco eggnog pfam tier
  eggnog: hit / TE / none ;  pfam: True/False (any Pfam domain on any isoform)
  tier:  A = TE-derived (>= 70 % of CDS in interspersed repeats, no support)
         B = short (CDS < 450 bp), no support of any kind (no anchor, no BUSCO, no EggNOG hit)
         C = short (CDS < 450 bp), only support is an EggNOG hit without a Pfam domain (tandem-array ORFs)
         - = retained
  support = anchor_other (orthologue in the other species) | anchor2 (Lupinus orthologue or paralogue) | anchor_hap (hap1-hap2 anchor) | busco
Usage: gene_support_v2.py <gff3> <repeatmasker.out> <out.tsv> [anchors=file:col] [anchors2=file:col] [anchors_hap=file:col] [busco=full_table.tsv] [eggnog=annotations]"""
import sys, re, gzip, collections, numpy as np
gff, rmout, out = sys.argv[1:4]; opt = dict(a.split('=', 1) for a in sys.argv[4:])
op = lambda f: gzip.open(f, 'rt') if f.endswith('.gz') else open(f)
strip = lambda s: re.sub(r'\.t\d+$|_t\d+$', '', s)
# --- pass 1: genes and mRNA -> gene
genes = {}; m2g = {}
rows = []
for line in op(gff):
    if line.startswith('#'): continue
    x = line.rstrip('\n').split('\t')
    if len(x) < 9: continue
    a = dict(kv.split('=', 1) for kv in x[8].split(';') if '=' in kv)
    if x[2] == 'gene': genes[a['ID']] = [x[0], int(x[3]), int(x[4])]
    elif x[2] in ('mRNA', 'transcript'): m2g[a['ID']] = a.get('Parent', strip(a['ID']))
    elif x[2] == 'CDS': rows.append((x[0], int(x[3]), int(x[4]), a.get('Parent', '')))
# --- pass 2: CDS -> gene (union over isoforms)
cds = collections.defaultdict(set)
for c, s, e, par in rows:
    for p in par.split(','):
        g = m2g.get(p, strip(p)); cds[g].add((c, s, e))
for g in list(cds):
    if g not in genes:
        c = list(cds[g]); genes[g] = [c[0][0], min(s for _, s, _ in c), max(e for _, _, e in c)]
print('genes', len(genes), 'with CDS', len(cds), 'mRNAs', len(m2g))
# --- TE coverage per chromosome (interspersed repeats only)
SKIP = ('Simple_repeat', 'Low_complexity', 'Satellite', 'rRNA', 'tRNA', 'snRNA', 'scRNA', 'srpRNA')
chrom_len = collections.defaultdict(int)
for g, (c, s, e) in genes.items(): chrom_len[c] = max(chrom_len[c], e)
te = collections.defaultdict(list)
for line in open(rmout):
    x = line.split()
    if len(x) < 11 or not x[0].isdigit() or x[10].startswith(SKIP): continue
    te[x[4]].append((int(x[5]), int(x[6])))
cov = {}
for c, iv in te.items():
    if c not in chrom_len: continue
    L = max(chrom_len[c], max(e for _, e in iv)) + 1; a = np.zeros(L, dtype=bool)
    for s, e in iv: a[s - 1:e] = True
    cov[c] = a
def te_frac(g):
    iv = cds.get(g)
    if not iv: return float('nan'), 0, 0
    tot = cov_n = 0
    for c, s, e in iv:
        tot += e - s + 1
        if c in cov: cov_n += int(cov[c][s - 1:e].sum())
    return cov_n / tot if tot else float('nan'), tot, len(iv)
# --- support sources
def anchor_set(spec):
    f, col = spec.rsplit(':', 1); col = int(col); s = set()
    for l in open(f):
        if not l.startswith('#'): s.add(strip(l.split('\t')[col].strip()))
    return s
anc = {k: anchor_set(opt[k]) if k in opt else None for k in ('anchors', 'anchors2', 'anchors_hap')}
busco = None
if 'busco' in opt:
    busco = collections.defaultdict(list)
    for l in open(opt['busco']):
        if l.startswith('#'): continue
        x = l.split('\t')
        if x[1] in ('Complete', 'Duplicated', 'Fragmented') and len(x) > 4: busco[x[2]].append((int(x[3]), int(x[4])))
def has_busco(c, s, e):
    return any(not (e < bs or s > be) for bs, be in busco.get(c, [])) if busco is not None else None
TE_WORDS = ('transposase', 'transposon', 'retrotransposon', 'reverse transcriptase', 'integrase', 'polyprotein', 'gag-pol', 'gag pol',
            'rnase h', 'ty1', 'ty3', 'gypsy', 'copia', 'helitron', 'mudr', 'hat family', 'pif', 'harbinger', 'mutator', 'retrotrans',
            'transposable', 'dde_tnp', 'rve ', 'rvt_', 'zinc knuckle', 'chromo domain', 'endonuclease/exonuclease/phosphatase', 'line-1', 'ltr')
egg = None; pfam = collections.defaultdict(bool)
if 'eggnog' in opt:
    egg = {}
    for l in op(opt['eggnog']):
        if l.startswith('#') or not l.strip(): continue
        x = l.rstrip('\n').split('\t'); q = x[0]; g = strip(q)
        pf = x[20] if len(x) > 20 else '-'
        desc = (x[7] + ' ' + x[8] + ' ' + pf).lower()
        kind = 'TE' if any(w in desc for w in TE_WORDS) else 'hit'
        if egg.get(g) != 'hit': egg[g] = kind
        if pf.strip() not in ('-', ''): pfam[g] = True
def egg_hit(g):
    if egg is None: return None
    return egg.get(g, 'none')
# --- table
n = 0; tiers = collections.Counter()
with open(out, 'w') as o:
    o.write('gene\tchr\tstart\tend\tlength\tcds_len\tn_cds_exons\tte_frac\tanchor_other\tanchor2\tanchor_hap\tbusco\teggnog\tpfam\ttier\n')
    for g, (c, s, e) in genes.items():
        tf, cl, ne = te_frac(g)
        a1, a2, ah = [(g in anc[k]) if anc[k] is not None else None for k in ('anchors', 'anchors2', 'anchors_hap')]
        bu = has_busco(c, s, e); eh = egg_hit(g); pf = pfam[g]
        strong = bool(a1 or a2 or ah or bu)
        if (tf == tf) and tf >= 0.7 and not strong and eh != 'hit': t = 'A'
        elif not strong and cl < 450 and eh != 'hit': t = 'B'
        elif not strong and cl < 450 and eh == 'hit' and not pf: t = 'C'
        else: t = '-'
        n += 1; tiers[t] += 1
        o.write(f"{g}\t{c}\t{s}\t{e}\t{e-s+1}\t{cl}\t{ne}\t{'NA' if tf != tf else f'{tf:.3f}'}\t{a1}\t{a2}\t{ah}\t{bu}\t{eh}\t{pf}\t{t}\n")
print(f"{out}: {n} genes; A (TE-derived) {tiers['A']}, B (short, unsupported) {tiers['B']}, C (short, hit without Pfam) {tiers['C']}; retained {tiers['-']} ({tiers['-']/n*100:.1f} %); "
      f"sources: anchors={anc['anchors'] is not None}, anchors2={anc['anchors2'] is not None}, anchors_hap={anc['anchors_hap'] is not None}, busco={busco is not None}, eggnog={egg is not None}")
