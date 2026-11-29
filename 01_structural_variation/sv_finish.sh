#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=sv_finish
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=logs/sv_finish_%j.out
# Finish panel c without SyRI's cross-chromosomal step (which hangs on these genomes):
#   inversions from SyRI's per-chromosome stage (fol_vis_invOut.txt, already written) + Sniffles2 on viscosus HiFi reads vs the
#   foliolosus reference + overlaps with the four synteny candidates.
# Usage: scancel <syri job>; sbatch sv_finish.sh
set -euo pipefail
module load StdEnv/2023 bedtools samtools python/3.11 scipy-stack
source ~/venvs/syri/bin/activate
BASE=$HOME/projects/def-cronk/dmpercy; W=$HOME/scratch/work/syri; R=$BASE/results/sv; mkdir -p $R; cd $W
# 1. SyRI inversions: header lines of invOut ("#  refchr start end - qrychr start end"), size >= 50 kb
awk '$1=="#" && ($4-$3)>=50000 {print $2"\t"$3-1"\t"$4"\tINV_syri\t"$4-$3"\t"$6":"$7"-"$8}' fol_vis_invOut.txt | sort -k1,1 -k2,2n > $R/syri_inversions_50kb.bed
awk '$1=="#" {print $2"\t"$3-1"\t"$4"\tINV_syri\t"$4-$3"\t"$6":"$7"-"$8}' fol_vis_invOut.txt | sort -k1,1 -k2,2n > $R/syri_inversions_all.bed
cp fol_vis_invOut.txt fol_vis_synOut.txt fol_vis_TLOut.txt fol_vis_dupOut.txt fol_vis_invDupOut.txt fol_vis_invTLOut.txt $R/ 2>/dev/null || true
echo "SyRI inversions: $(wc -l < $R/syri_inversions_all.bed) total, $(wc -l < $R/syri_inversions_50kb.bed) >= 50 kb; largest:"; sort -k5,5nr $R/syri_inversions_all.bed | head -8
# 2. Sniffles2 on the viscosus HiFi subsample mapped to the foliolosus reference (refgenome_aims.sh task 5)
VBAM=$HOME/scratch/work/refgenome_aims/vis_reads.bam
[ -f $VBAM ] || { echo "missing $VBAM"; exit 1; }
[ -f $R/vis_reads.sniffles.vcf ] || sniffles --input $VBAM --vcf $R/vis_reads.sniffles.vcf --threads 16 --minsvlen 50 --reference $BASE/refs/plants/A_foliolosus.fna
grep -v "^#" $R/vis_reads.sniffles.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); t=substr($8,RSTART+7,RLENGTH-7); match($8,/;END=[0-9]+/); e=substr($8,RSTART+5,RLENGTH-5); if(t=="INV") print $1"\t"$2-1"\t"e"\tINV_reads\t"e-$2}' | sort -k1,1 -k2,2n > $R/sniffles_inversions.bed
echo "Sniffles SVs: $(grep -vc '^#' $R/vis_reads.sniffles.vcf); inversions: $(wc -l < $R/sniffles_inversions.bed)"
# 3. overlaps
printf 'hap2_chr2\t17800000\t20500000\tsynteny_chr2\nhap2_chr6\t3000000\t4300000\tsynteny_chr6\nhap2_chr9\t27100000\t27500000\tsynteny_chr9\nhap2_chr23\t0\t900000\tsynteny_chr23\n' > $R/synteny_candidates.bed
echo "--- synteny candidates vs SyRI inversions:"; bedtools intersect -a $R/synteny_candidates.bed -b $R/syri_inversions_all.bed -wa -wb | tee $R/candidates_vs_syri.tsv
echo "--- synteny candidates vs Sniffles inversions:"; bedtools intersect -a $R/synteny_candidates.bed -b $R/sniffles_inversions.bed -wa -wb | tee $R/candidates_vs_sniffles.tsv
echo "--- SyRI inversions >= 50 kb with a Sniffles inversion inside or overlapping:"; bedtools intersect -a $R/syri_inversions_50kb.bed -b $R/sniffles_inversions.bed -wa -wb | tee $R/syri_confirmed_by_reads.tsv
echo "== done $(date)"
