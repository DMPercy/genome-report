#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=busco_fab
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/busco_fab_%A_%a.out
# BUSCO fabales_odb10, genome mode, on fol_hap2, vis_hap2 and Lupinus albus -> shared single-copy BUSCO positions for a
# 3-way, annotation-independent synteny check (dark lines on Fig 2a).
# Before sbatch, on the LOGIN node (internet): module load StdEnv/2023 busco; cd ~/scratch/work/busco_fab && busco --download fabales_odb10
# Usage: sbatch --array=0-2 busco_fabales.sh
set -euo pipefail
module load StdEnv/2023 busco
BASE=$HOME/projects/def-cronk/dmpercy; W=$HOME/scratch/work/busco_fab; R=$BASE/results/busco_fabales; mkdir -p $W $R; cd $W
T=(fol_hap2 vis_hap2 Lalb); TAG=${T[$SLURM_ARRAY_TASK_ID]}
case $TAG in
  fol_hap2) FA=$BASE/refs/plants/v2/fol_hap2.masked.fa;;
  vis_hap2) FA=$BASE/refs/plants/v2/vis_hap2.masked.fa;;
  Lalb) FA=$W/Lalb.fna; [ -f $FA ] || zcat $BASE/refs/lupinus/*_genomic.fna.gz > $FA;;
esac
LIN=$W/busco_downloads/lineages/fabales_odb10; [ -d $LIN ] || { echo "lineage missing: run the download step on the login node"; exit 1; }
busco -i $FA -l $LIN -m genome -c 16 -o $TAG --out_path $W --offline -f
cp $W/$TAG/short_summary*.txt $R/$TAG.short_summary.txt
cp $W/$TAG/run_fabales_odb10/full_table.tsv $R/$TAG.full_table.tsv
echo "== done $TAG $(date)"; grep -E '^\s+C:' $R/$TAG.short_summary.txt
