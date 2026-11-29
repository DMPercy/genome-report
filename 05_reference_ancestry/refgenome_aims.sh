#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=refgen_aims
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --output=logs/refgen_aims_%A_%a.out
# Introgression check of the two reference-genome individuals at the 131,901 plant AIMs (foliolosus frame).
# Task 0-3: align one haplotype assembly to the foliolosus hap2 reference and read the base at every AIM.
# Task 4-5: subsample HiFi reads (~20x) of one individual, map, and genotype the AIMs with ANGSD like the popgen plants.
# Usage: sbatch --array=0-5 refgenome_aims.sh
set -euo pipefail
module load StdEnv/2023 minimap2 samtools bcftools angsd/0.940

BASE=$HOME/projects/def-cronk/dmpercy
REF=$BASE/refs/plants/A_foliolosus.fna                      # = CY foliolosus hap2, unchanged by the renaming
AIMS=$BASE/results/angsd_plant/aims_foliolosus.tsv          # chr pos major minor p_vis p_fol
W=$HOME/scratch/work/refgenome_aims; mkdir -p $W; cd $W
R=$BASE/results/refgenome_check; mkdir -p $R
awk 'NR>1{print $1"\t"$2-1"\t"$2}' $AIMS > aims.bed
awk 'NR>1{print $1"\t"$2}' $AIMS > aims.pos

HAPS=( "fol_hap1:$BASE/refs/plants/A_foliolosus_hap1.fna" \
       "fol_hap2:$BASE/refs/plants/A_foliolosus.fna" \
       "vis_hap1:$BASE/refs/plants/A_viscosus_hap1.fna" \
       "vis_hap2:$BASE/refs/plants/A_viscosus.fna" )
HIFI=( "fol_reads:$BASE/raw_longread/Adenocarpus/2026-03-03/F172351_foliolosus/foliolosus_F172351_m84185_260220_202252_s1.hifi_reads.bam" \
       "vis_reads:$BASE/raw_longread/Adenocarpus/2026-03-03/F172353_viscosus/viscosus_F172353_m84185_260220_222718_s2.hifi_reads.bam" )

T=$SLURM_ARRAY_TASK_ID
if [ $T -le 3 ]; then
  TAG=${HAPS[$T]%%:*}; FA=${HAPS[$T]#*:}
  echo "== $TAG assembly -> foliolosus frame $(date)"
  # each haplotype assembly aligned as long 'reads'; one base per AIM from the aligned haplotype
  minimap2 -ax asm20 -t 8 -K 200M --secondary=no $REF $FA | samtools sort -@4 -o $TAG.bam && samtools index $TAG.bam
  bcftools mpileup -f $REF -R aims.bed -a FORMAT/AD -Q 0 -q 20 -d 10 --no-BAQ $TAG.bam 2>/dev/null \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > $R/$TAG.aim_bases.tsv
  echo "== $TAG done: $(wc -l < $R/$TAG.aim_bases.tsv) AIMs covered"
else
  TAG=${HIFI[$((T-4))]%%:*}; BAM=${HIFI[$((T-4))]#*:}
  echo "== $TAG HiFi subsample + map $(date)"
  # ~20x of a 700 Mb genome = 14 Gb; reads average 15 kb -> ~0.93 M reads; the cells hold ~6.6 M reads -> keep 15%
  samtools fastq -@4 $BAM 2>/dev/null | seqkit sample -p 0.15 -s 11 -o $TAG.sub.fq.gz 2>/dev/null || \
    { module load seqkit; samtools fastq -@4 $BAM | seqkit sample -p 0.15 -s 11 -o $TAG.sub.fq.gz; }
  minimap2 -ax map-hifi -t 8 $REF $TAG.sub.fq.gz | samtools sort -@4 -o $TAG.bam && samtools index $TAG.bam
  echo $W/$TAG.bam > $TAG.bamlist
  angsd -b $TAG.bamlist -ref $REF -sites $BASE/results/angsd_plant/aims_foliolosus.sites -out $R/$TAG \
    -nThreads 8 -GL 2 -doMajorMinor 3 -doMaf 1 -doPost 2 -doGeno 8 -doCounts 1 -minMapQ 20 -minQ 10
  echo "== $TAG done: $(zcat $R/$TAG.geno.gz | wc -l) AIMs genotyped; mean depth $(samtools depth -a $TAG.bam | awk '{s+=$3;n++}END{printf "%.1f", s/n}')x"
fi
