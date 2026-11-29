#!/bin/bash
# Is the 36-kb LSC inversion of core genistoids (Martin et al. 2014, Lupinus luteus) present in Adenocarpus?
# Aligns the A. foliolosus (ORTS0410) and A. viscosus (ORTS0416) plastomes to L. luteus (KC695666) and to two
# papilionoids outside the genistoids (Lotus japonicus NC_002694, Glycine max NC_007942) and lists the alignment blocks.
# Run on a login node (needs internet):  bash plastome_inversion_check.sh
set -euo pipefail
module load StdEnv/2023 minimap2
BASE=$HOME/projects/def-cronk/dmpercy; W=$HOME/scratch/work/plastome_inv; mkdir -p $W; cd $W
for A in KC695666 NC_002694 NC_007942; do
  [ -s $A.fa ] || curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$A&rettype=fasta&retmode=text" > $A.fa
  echo "$A: $(grep -c '>' $A.fa) sequence, $(grep -v '>' $A.fa | tr -d '\n' | wc -c) bp"
done
FOL=$(ls $BASE/refs/organelles/*foliolosus*pltd*final*.fa* $BASE/refs/organelles/*foliolosus*chloroplast*.fa* 2>/dev/null | head -1)
VIS=$(ls $BASE/refs/organelles/*viscosus*pltd*final*.fa* $BASE/refs/organelles/*viscosus*chloroplast*.fa* 2>/dev/null | head -1)
echo "Adenocarpus plastomes: $FOL ; $VIS"
for Q in $FOL $VIS; do
  for A in KC695666 NC_002694 NC_007942; do
    echo "== $(basename $Q) vs $A  (query start, end, strand, target start, end, aligned length)"
    minimap2 -x asm20 -c $A.fa $Q 2>/dev/null | awk '$11>=2000 {print $3, $4, $5, $8, $9, $11}' | sort -k1,1n
  done
done