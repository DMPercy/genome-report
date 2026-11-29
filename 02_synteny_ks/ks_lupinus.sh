#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=ks_lalb
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/ks_lalb_%j.out
# Ks for Fig 2d with Lupinus: (1) Lupinus-foliolosus orthologue pairs (the genus split), (2) Lupinus paralogue pairs that are the
# orthologues of Adenocarpus Ks-0.15 paralogue pairs (the shared triplication, measured in Lupinus with the same yn00 method).
# Usage: sbatch ks_lupinus.sh   (after synteny_lupinus.sh; needs ~/venvs/busco for Biopython and the paml module for yn00)
set -euo pipefail
module load StdEnv/2023 gcc python/3.11 scipy-stack paml
source ~/venvs/busco/bin/activate
BASE=$HOME/projects/def-cronk/dmpercy; V2=$BASE/refs/plants/v2; L=$BASE/refs/lupinus; W=$HOME/scratch/work/syn_lalb; R=$BASE/results/synteny_lupinus
cd $W; which yn00
# CDS named like the proteins: Lupinus by protein_id; foliolosus longest CDS per gene renamed to the gene id (g####)
export CDS=$(ls $L/*_cds_from_genomic.fna.gz)
python3 - <<'PY'
import gzip, re, os, collections
out = open('Lalb.cds', 'w'); keep = False
for line in gzip.open(os.environ['CDS'], 'rt'):
    if line.startswith('>'):
        m = re.search(r'\[protein_id=([^\]]+)\]', line); keep = bool(m)
        if keep: out.write('>' + m.group(1) + '\n')
    elif keep: out.write(line)
out.close()
# foliolosus: longest CDS per gene, header -> gene id
seqs = collections.defaultdict(str); name = None
for line in open(os.path.expanduser('~/projects/def-cronk/dmpercy/refs/plants/v2/fol_hap2.cds.fa')):
    if line.startswith('>'): name = line[1:].split()[0]
    else: seqs[name] += line.strip()
best = {}
for t, s in seqs.items():
    g = re.sub(r'\.t\d+$|\.\d+$|_t\d+$', '', t)
    if g not in best or len(s) > len(best[g][1]): best[g] = (t, s)
with open('fol_hap2.cds', 'w') as o:
    for g, (t, s) in best.items(): o.write(f'>{g}\n{s}\n')
pep = {l[1:].split()[0] for l in open('fol_hap2.pep') if l.startswith('>')}
print('fol genes with CDS', len(best), '; pep names matched', len(pep & set(best)), 'of', len(pep))
PY
cat Lalb.cds fol_hap2.cds > both.cds
# (1) orthologue pairs from the orthologue anchors (best Lupinus hit per foliolosus gene), up to 8000 pairs
cp $BASE/scripts/genome/Lalb.fol_hap2.orth.anchors $BASE/scripts/genome/fol_paralog_pairs.tsv .
grep -v '^#' Lalb.fol_hap2.orth.anchors | cut -f1,2 | shuf -n 8000 --random-source=<(yes) > orth_pairs.tsv
# (2) Lupinus paralogue pairs = orthologues of the Adenocarpus paralogue pairs (fol_paralog_pairs.tsv shipped with this script)
python3 - <<'PY'
import collections
o2l = {}
for l in open('Lalb.fol_hap2.orth.anchors'):
    if l.startswith('#'): continue
    x = l.split('\t'); o2l.setdefault(x[1], x[0])
n = 0
with open('lalb_paralog_pairs.tsv', 'w') as o:
    for l in open('fol_paralog_pairs.tsv'):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'geneA': continue
        a, b = o2l.get(x[0]), o2l.get(x[1])
        if a and b and a != b: o.write(f'{a}\t{b}\t{x[2]}\n'); n += 1
print('Lupinus paralogue pairs via trios:', n)
PY
python3 $BASE/scripts/genome/ks_yn00.py orth_pairs.tsv both.cds $R/Lalb_fol_orthologs.ks.tsv 16
python3 $BASE/scripts/genome/ks_yn00.py lalb_paralog_pairs.tsv Lalb.cds $R/Lalb_paralogs.ks.tsv 16
cp lalb_paralog_pairs.tsv $R/
echo "== done $(date)"; ls -la $R/*.ks.tsv
