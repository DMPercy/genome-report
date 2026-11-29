#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=syn_lalb
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=logs/syn_lalb_%j.out
# Genome report Fig 2a, outgroup track: MCScan (JCVI) synteny of Lupinus albus (CNRS_Lalb_1.0, RefSeq) vs A. foliolosus hap2,
# plus synteny depth (1:1 vs 1:2 -> is the Ks 0.15 WGD shared with Lupinus?) and Ks of Lalb-fol orthologues.
# Before sbatch, on the LOGIN node (needs internet):  bash synteny_lupinus.sh download
# Usage: sbatch synteny_lupinus.sh
set -euo pipefail
BASE=$HOME/projects/def-cronk/dmpercy; V2=$BASE/refs/plants/v2; L=$BASE/refs/lupinus; W=$HOME/scratch/work/syn_lalb; R=$BASE/results/synteny_lupinus
mkdir -p $L $W $R
if [ "${1:-}" = download ]; then
  cd $L; FTP=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/771/035
  DIR=$(wget -q -O - $FTP/ | grep -o 'GCF_009771035[^/"]*' | head -1); echo "assembly dir: $DIR"
  for ext in genomic.fna.gz genomic.gff.gz protein.faa.gz cds_from_genomic.fna.gz; do
    [ -f ${DIR}_$ext ] || wget -q $FTP/$DIR/${DIR}_$ext; done
  ls -la $L; echo "download done"; exit 0
fi
module load StdEnv/2023 python/3.11 scipy-stack last paml samtools
source ~/venvs/jcvi/bin/activate
cd $W
GFF=$(ls $L/*_genomic.gff.gz); FAA=$(ls $L/*_protein.faa.gz); CDS=$(ls $L/*_cds_from_genomic.fna.gz)
# 1. Lupinus longest isoforms, chromosomes only (RefSeq NC_ accessions)
[ -f Lalb.bed ] || python3 $BASE/scripts/genome/longest_iso.py $GFF $FAA Lalb '^NC_'
# 2. foliolosus hap2 longest isoforms (reuse the synteny set if present, else rebuild)
if ls $BASE/results/synteny/fol_hap2.bed >/dev/null 2>&1; then cp $BASE/results/synteny/fol_hap2.bed $BASE/results/synteny/fol_hap2.pep .
else python3 $BASE/scripts/genome/longest_iso.py $V2/fol_hap2.gff3 $V2/fol_hap2.prot.fa fol_hap2 '^hap2_chr'; fi
wc -l Lalb.bed fol_hap2.bed
# 3. MCScan orthologs (LAST, c-score 0.7) and syntenic blocks
python -m jcvi.compara.catalog ortholog Lalb fol_hap2 --no_strip_names --cpus=16
python -m jcvi.compara.synteny screen --minspan=30 --simple Lalb.fol_hap2.anchors Lalb.fol_hap2.anchors.new
python -m jcvi.compara.synteny depth --histogram Lalb.fol_hap2.anchors 2>&1 | tee $R/depth_Lalb_fol.txt
# 4. Ks of the orthologue pairs (JCVI wrapper around PAML yn00; CDS files named like the proteins) - optional
export CDS
python3 - <<'PY'
import gzip, re, os
out = open('Lalb.cds', 'w'); keep = False
for line in gzip.open(os.environ['CDS'], 'rt'):
    if line.startswith('>'):
        m = re.search(r'\[protein_id=([^\]]+)\]', line); keep = bool(m)
        if keep: out.write('>' + m.group(1) + '\n')
    elif keep: out.write(line)
PY
cp $V2/fol_hap2.cds.fa fol_hap2.cds
( python -m jcvi.compara.ks prepare Lalb.fol_hap2.anchors && python -m jcvi.compara.ks calc --method=yn00 Lalb.fol_hap2.cds -o Lalb.fol_hap2.ks ) || echo "Ks step skipped (not essential)"
# 5. results
cp Lalb.bed Lalb.pep fol_hap2.bed Lalb.fol_hap2.anchors Lalb.fol_hap2.anchors.simple Lalb.fol_hap2.last.filtered $R/ 2>/dev/null || true
cp Lalb.fol_hap2.ks $R/ 2>/dev/null || true
zcat $L/*_genomic.fna.gz | awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}' | grep '^NC_' > $R/Lalb.chrom.sizes
echo "anchors: $(grep -vc '^#' Lalb.fol_hap2.anchors) pairs, $(grep -c '^#' Lalb.fol_hap2.anchors) blocks"
echo "== done $(date): $R"; ls -la $R
