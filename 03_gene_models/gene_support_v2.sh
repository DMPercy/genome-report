#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=gene_support2
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --output=logs/gene_support2_%A_%a.out
# Per-gene support tables v2 (two-pass GFF parsing, Pfam-aware tiers A/B/C) for all four haplotype annotations.
# Tasks: 0 fol_hap1, 1 fol_hap2, 2 vis_hap1, 3 vis_hap2.   Usage: sbatch --array=0-3 gene_support_v2.sh
set -euo pipefail
module load StdEnv/2023 python/3.11 scipy-stack
BASE=$HOME/projects/def-cronk/dmpercy; V2=$BASE/refs/plants/v2; SHARE=$HOME/projects/def-cronk/CY_DP_QC_data_share/Adenocarpus_Assemblies
R=$BASE/results/gene_support; mkdir -p $R
T=(fol_hap1 fol_hap2 vis_hap1 vis_hap2); TAG=${T[$SLURM_ARRAY_TASK_ID]}; SP=${TAG%_*}; H=${TAG#*_}
LONG=$( [ $SP = fol ] && echo foliolosus || echo viscosus )
GFF=$V2/$TAG.gff3
RM=$(ls $SHARE/$LONG/nuclear/${H}_repeatMasker/*.${H}.*.fa.out | grep -v '\.ori\.out' | head -1)
echo "== $TAG  gff=$GFF  rm=$RM"
ARGS=""
HAPA=$BASE/results/hap_circos/$SP/h1.h2.anchors      # col 0 = hap1 ids (g#.t#), col 1 = hap2 ids
case $TAG in
  fol_hap2) ARGS="anchors=$BASE/results/synteny/fol_hap2.vis_hap2.anchors:0 anchors2=$BASE/results/synteny_lupinus/Lalb.fol_hap2.anchors:1 busco=$BASE/results/busco_fabales/fol_hap2.full_table.tsv"
            [ -f $HAPA ] && ARGS="$ARGS anchors_hap=$HAPA:1";;
  vis_hap2) ARGS="anchors=$BASE/results/synteny/fol_hap2.vis_hap2.anchors:1 busco=$BASE/results/busco_fabales/vis_hap2.full_table.tsv"
            SELF=$(ls $BASE/results/synteny/vis_hap2.vis_hap2.anchors 2>/dev/null | head -1); [ -n "$SELF" ] && ARGS="$ARGS anchors2=$SELF:0"
            [ -f $HAPA ] && ARGS="$ARGS anchors_hap=$HAPA:1";;
  fol_hap1|vis_hap1) [ -f $HAPA ] && ARGS="anchors_hap=$HAPA:0";;
esac
EGG=$(ls $V2/eggnog/$TAG.emapper.annotations* 2>/dev/null | head -1)
[ -n "$EGG" ] && ARGS="$ARGS eggnog=$EGG" && echo "EggNOG: $EGG" || echo "EggNOG table not found"
echo "args: $ARGS"
python3 $BASE/scripts/genome/gene_support_v2.py $GFF $RM $R/$TAG.gene_support_v2.tsv $ARGS
echo "== done $TAG $(date)"
