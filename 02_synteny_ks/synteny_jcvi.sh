#!/bin/bash
#SBATCH --account=def-cronk --job-name=synteny_jcvi --time=06:00:00 --cpus-per-task=8 --mem=32G --output=logs/synteny_jcvi_%j.out
set -euo pipefail
module load StdEnv/2023 python/3.11 scipy-stack last/1642
V=$HOME/venvs/jcvi
if [ ! -f $V/bin/activate ]; then
  python -m venv --system-site-packages $V && source $V/bin/activate && pip install --quiet jcvi
fi
source $V/bin/activate
cd ~/projects/def-cronk/dmpercy/refs/plants/v2
for t in fol_hap2 vis_hap2; do python3 ~/projects/def-cronk/dmpercy/scripts/plants/longest_isoform.py $t; done
mkdir -p ../../../results/synteny && cd ../../../results/synteny
for t in fol_hap2 vis_hap2; do ln -sf ../../refs/plants/v2/$t.pep $t.pep; ln -sf ../../refs/plants/v2/$t.cds $t.cds; ln -sf ../../refs/plants/v2/$t.bed $t.bed; done
# between species and self (the ancient duplication); --no_strip_names keeps gene IDs intact
python -m jcvi.compara.catalog ortholog fol_hap2 vis_hap2 --no_strip_names --cpus=8
python -m jcvi.compara.catalog ortholog fol_hap2 fol_hap2 --no_strip_names --cpus=8
python -m jcvi.compara.catalog ortholog vis_hap2 vis_hap2 --no_strip_names --cpus=8
python -m jcvi.compara.synteny screen --minspan=30 --simple fol_hap2.vis_hap2.anchors fol_hap2.vis_hap2.anchors.new
python -m jcvi.compara.synteny depth --histogram fol_hap2.vis_hap2.anchors
echo "== done $(date)"; ls -l *.anchors *.simple *.pdf 2>/dev/null
