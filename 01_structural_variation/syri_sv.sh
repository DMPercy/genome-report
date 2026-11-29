#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=syri_sv
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/syri_sv_%j.out
# Genome report panel c: structural differences between the species.
#  1. whole-genome alignment fol_hap2 (reference) vs vis_hap2 (query), chromosomes only, final (v2) assemblies
#  2. SyRI: syntenic / inverted / translocated / duplicated regions from the assembly alignment
#  3. Sniffles2: structural variants from viscosus HiFi reads mapped to the foliolosus reference (read-based confirmation)
#  4. overlap of SyRI inversions with Sniffles inversions and with the four synteny-dotplot candidates
# Setup once (login node): module load StdEnv/2023 python/3.11 scipy-stack; python -m venv ~/venvs/syri; source ~/venvs/syri/bin/activate; pip install syri
# Usage: sbatch syri_sv.sh
set -euo pipefail
module load StdEnv/2023 minimap2 samtools bedtools python/3.11 scipy-stack
source ~/venvs/syri/bin/activate
BASE=$HOME/projects/def-cronk/dmpercy
V2=$BASE/refs/plants/v2
W=$HOME/scratch/work/syri; mkdir -p $W; cd $W
R=$BASE/results/sv; mkdir -p $R

# chromosomes only (hap2_chr1..26), same names in both assemblies after CY's renaming
CHR=$(for i in $(seq 1 26); do printf "hap2_chr%d " $i; done)
[ -f ref.fa ] || samtools faidx $V2/fol_hap2.masked.fa $CHR > ref.fa
[ -f qry.fa ] || samtools faidx $V2/vis_hap2.masked.fa $CHR > qry.fa
samtools faidx ref.fa; samtools faidx qry.fa

echo "== 1. minimap2 asm5 alignment $(date)"
[ -f aln.bam ] || { minimap2 -ax asm5 --eqx -t 16 ref.fa qry.fa | samtools sort -@4 -o aln.bam && samtools index aln.bam; }

echo "== 2. SyRI $(date)"
syri -c aln.bam -r ref.fa -q qry.fa -k -F B --nc 8 --prefix fol_vis_ 2> syri.log || { echo "SyRI failed, see $W/syri.log"; exit 1; }
cp fol_vis_syri.out fol_vis_syri.summary $R/
# inversions >= 50 kb, bed
awk '$11=="INV" && ($3-$2)>=50000 {print $1"\t"$2-1"\t"$3"\t"$11"\t"$3-$2}' fol_vis_syri.out | sort -k1,1 -k2,2n > $R/syri_inversions_50kb.bed
echo "SyRI inversions >= 50 kb: $(wc -l < $R/syri_inversions_50kb.bed)"

echo "== 3. Sniffles2 on viscosus HiFi reads vs foliolosus reference $(date)"
module load sniffles 2>/dev/null || pip install -q sniffles
VBAM=$HOME/scratch/work/refgenome_aims/vis_reads.bam     # 15 % HiFi subsample (~20x) mapped to A_foliolosus.fna (= fol_hap2) by refgenome_aims.sh task 5
[ -f $VBAM ] || { echo "missing $VBAM — rerun refgenome_aims.sh task 5"; exit 1; }
sniffles --input $VBAM --vcf vis_reads.sniffles.vcf --threads 16 --minsvlen 50 --reference $BASE/refs/plants/A_foliolosus.fna
cp vis_reads.sniffles.vcf $R/
grep -v "^#" vis_reads.sniffles.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); t=substr($8,RSTART+7,RLENGTH-7); match($8,/END=[0-9]+/); e=substr($8,RSTART+4,RLENGTH-4); if(t=="INV") print $1"\t"$2-1"\t"e"\tINV_reads\t"e-$2}' | sort -k1,1 -k2,2n > $R/sniffles_inversions.bed
echo "Sniffles inversions: $(wc -l < $R/sniffles_inversions.bed)"

echo "== 4. overlaps $(date)"
# the four synteny candidates (JCVI orthologous blocks in reversed orientation), foliolosus hap2 coordinates
printf 'hap2_chr2\t17800000\t20500000\tsynteny_chr2\nhap2_chr6\t3000000\t4300000\tsynteny_chr6\nhap2_chr9\t27100000\t27500000\tsynteny_chr9\nhap2_chr23\t0\t900000\tsynteny_chr23\n' > $R/synteny_candidates.bed
echo "--- synteny candidates vs SyRI inversions (any overlap):"; bedtools intersect -a $R/synteny_candidates.bed -b $R/syri_inversions_50kb.bed -wa -wb | tee $R/candidates_vs_syri.tsv
echo "--- synteny candidates vs Sniffles inversions:"; bedtools intersect -a $R/synteny_candidates.bed -b $R/sniffles_inversions.bed -wa -wb | tee $R/candidates_vs_sniffles.tsv
echo "--- SyRI inversions >= 50 kb confirmed by a Sniffles inversion (reciprocal overlap >= 50 %):"
bedtools intersect -a $R/syri_inversions_50kb.bed -b $R/sniffles_inversions.bed -f 0.5 -r -wa -wb | tee $R/syri_confirmed_by_reads.tsv
echo "== done $(date). Results in $R/"
