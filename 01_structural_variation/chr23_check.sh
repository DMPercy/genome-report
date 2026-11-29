#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=chr23_check
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/chr23_check_%j.out
# Confirmation of the chr23 fix in CY's final A. foliolosus hap2 (0-940,014 bp reverse-complemented, 23 Oct 2026):
#  1. SyRI on chr23 only: viscosus hap2 chr23 vs final foliolosus hap2 chr23, and final foliolosus hap1 chr23 vs final hap2 chr23
#  2. Sniffles2 on the reads that previously mapped to chr23 (viscosus HiFi vs old fol hap2; foliolosus HiFi vs old fol hap2),
#     re-mapped to the final chr23 -> the 1/1 inversion at 0-0.95 Mb should be gone and no new one appear.
# Usage: sbatch chr23_check.sh      (from scripts/genome; results in results/chr23_check/)
set -euo pipefail
module load StdEnv/2023 python/3.11 scipy-stack minimap2 samtools
source ~/venvs/syri/bin/activate
BASE=$HOME/projects/def-cronk/dmpercy; V2=$BASE/refs/plants/v2; V3=$BASE/refs/plants/v3
R=$BASE/results/chr23_check; W=$HOME/scratch/work/chr23_check; mkdir -p $R $W; cd $W
samtools faidx $V3/Adenocarpus_foliolosus.hap2.final.fa hap2_chr23 > fol2_new.fa
samtools faidx $V3/Adenocarpus_foliolosus.hap1.final.fa hap1_chr23 | sed 's/^>hap1_chr23/>hap2_chr23/' > fol1_new.fa
samtools faidx $V2/vis_hap2.masked.fa hap2_chr23 > vis2.fa
for f in fol2_new fol1_new vis2; do samtools faidx $f.fa; done
# 1. SyRI (single chromosome, so the cross-chromosomal stage is trivial)
for Q in vis2 fol1_new; do
  minimap2 -ax asm5 --eqx -t 8 fol2_new.fa $Q.fa 2>/dev/null | samtools sort -@4 -o $Q.bam && samtools index $Q.bam
  syri -c $Q.bam -r fol2_new.fa -q $Q.fa -k -F B --nc 4 --prefix ${Q}_ > syri_$Q.log 2>&1 || echo "SyRI $Q: see $W/syri_$Q.log"
  echo "== SyRI inversions, $Q vs final fol hap2 chr23 (ref start, ref end, length; query region):"
  awk '$11=="INV" {print $2, $3, $3-$2, $6":"$7"-"$8}' ${Q}_invOut.txt 2>/dev/null | sort -k1,1n || echo "(no invOut)"
  cp ${Q}_invOut.txt ${Q}_synOut.txt $R/ 2>/dev/null || true
done
# 2. Sniffles on re-mapped reads
for S in vis fol; do
  OLD=$( [ $S = vis ] && echo $HOME/scratch/work/refgenome_aims/vis_reads.bam || echo $HOME/scratch/work/psmc/fol.bam )
  [ -f $OLD ] || { echo "missing $OLD"; continue; }
  samtools view -b $OLD hap2_chr23 | samtools fastq -@4 - 2>/dev/null | gzip > ${S}_chr23_reads.fq.gz
  minimap2 -ax map-hifi -t 8 fol2_new.fa ${S}_chr23_reads.fq.gz 2>/dev/null | samtools view -b -F 4 -q 20 - | samtools sort -@4 -o ${S}_vs_new23.bam && samtools index ${S}_vs_new23.bam
  sniffles --input ${S}_vs_new23.bam --vcf ${S}_vs_new23.sniffles.vcf --threads 8 --minsvlen 50 --allow-overwrite > /dev/null 2>&1
  grep -v '^#' ${S}_vs_new23.sniffles.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); t=substr($8,RSTART+7,RLENGTH-7); match($8,/;END=[0-9]+/); e=substr($8,RSTART+5,RLENGTH-5); if(t=="INV") print $1"\t"$2-1"\t"e"\tINV_reads\t"e-$2"\t"$10}' | sort -k2,2n > $R/${S}_vs_new23.sniffles_inversions.bed
  echo "== Sniffles ($S reads vs final fol hap2 chr23): SVs $(grep -vc '^#' ${S}_vs_new23.sniffles.vcf); inversions >= 50 kb:"
  awk '$5>=50000' $R/${S}_vs_new23.sniffles_inversions.bed
  echo "   homozygous (1/1) inversions of any size:"; awk '$6 ~ /^1\/1/' $R/${S}_vs_new23.sniffles_inversions.bed
done
echo "== done $(date)"
