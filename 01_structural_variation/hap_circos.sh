#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=hap_circos
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --output=logs/hap_circos_%A_%a.out
# Within-individual (hap1 vs hap2) data for the per-species circos (Hirabayashi et al. 2026 Fig 2 style).
# Task 0 = foliolosus ORTS0410, task 1 = viscosus ORTS0416.  Steps:
#   1. hap1 chromosomes, renamed to their hap2 partner (from a quick minimap2 mapping) so SyRI pairs them by name
#   2. minimap2 asm5 --eqx hap1 -> hap2, SyRI (--nosnp --nosv); per-chromosome invOut is enough if the cross-chromosomal step hangs
#   3. MCScan (JCVI) hap1 vs hap2 anchors (links for the circos) + hap1 gene bed
#   4. hap1 repeat density per 1 Mb (masked fraction + classes from CY's hap1 RepeatMasker .out)
#   5. Sniffles2 on the individual's own HiFi reads vs hap2 (heterozygous SVs = hap1/hap2 differences, read-based)
# Usage: sbatch --array=0-1 hap_circos.sh
set -euo pipefail
module load StdEnv/2023 minimap2 samtools bedtools python/3.11 scipy-stack last
source ~/venvs/syri/bin/activate
BASE=$HOME/projects/def-cronk/dmpercy; V2=$BASE/refs/plants/v2; SHARE=$HOME/projects/def-cronk/CY_DP_QC_data_share/Adenocarpus_Assemblies
SP=( fol vis ); S=${SP[$SLURM_ARRAY_TASK_ID]}
W=$HOME/scratch/work/hap_circos_$S; R=$BASE/results/hap_circos/$S; mkdir -p $W $R; cd $W
CHR=$(for i in $(seq 1 26); do printf "hap2_chr%d " $i; done)
[ -f ref.fa ] || { samtools faidx $V2/${S}_hap2.masked.fa $CHR > ref.fa; samtools faidx ref.fa; }
echo "== $S hap1 sequence names:"; grep '>' $V2/${S}_hap1.masked.fa | head -3
# 1. hap1 chromosomes: CY numbered hap1_chrN to match hap2_chrN, so rename directly (SyRI pairs chromosomes by name);
#    the SyRI alignment itself will show if any pair is wrong (a chromosome with no syntenic blocks)
grep -c '>hap1_chr' $V2/${S}_hap1.masked.fa
samtools faidx $V2/${S}_hap1.masked.fa $(for i in $(seq 1 26); do printf "hap1_chr%d " $i; done) | sed 's/^>hap1_chr/>hap2_chr/' > hap1.fa
for i in $(seq 1 26); do printf "hap1_chr%d\thap2_chr%d\n" $i $i; done > hap1_rename.tsv
samtools faidx hap1.fa; cp hap1_rename.tsv $R/
# 2. alignment + SyRI
[ -f aln.bam ] || { minimap2 -ax asm5 --eqx -t 16 ref.fa hap1.fa 2>/dev/null | samtools sort -@4 -m 2G -o aln.bam && samtools index aln.bam; }
echo "== SyRI $(date)"
timeout 12h syri -c aln.bam -r ref.fa -q hap1.fa -k -F B --nc 16 --nosnp --nosv --prefix ${S}_h1h2_ 2> syri.log || echo "SyRI did not finish the cross-chromosomal step (per-chromosome invOut is still usable)"
cp ${S}_h1h2_invOut.txt ${S}_h1h2_synOut.txt ${S}_h1h2_TLOut.txt ${S}_h1h2_dupOut.txt ${S}_h1h2_invDupOut.txt ${S}_h1h2_invTLOut.txt ${S}_h1h2_syri.out $R/ 2>/dev/null || true
awk '$1=="#" {print $2"\t"$3-1"\t"$4"\tINV_syri\t"$4-$3"\t"$6":"$7"-"$8}' ${S}_h1h2_invOut.txt | sort -k1,1 -k2,2n > $R/syri_inversions_all.bed
echo "SyRI inversions hap1 vs hap2: $(wc -l < $R/syri_inversions_all.bed); >= 50 kb: $(awk '$5>=50000' $R/syri_inversions_all.bed | wc -l)"
# 3. MCScan hap1 vs hap2 (proteins) for syntenic-block links; hap1 gene bed
source ~/venvs/jcvi/bin/activate 2>/dev/null || true
python3 $BASE/scripts/genome/longest_iso.py $V2/${S}_hap1.gff3 $V2/${S}_hap1.prot.fa ${S}_hap1 '' 
# rename hap1 chromosomes in the bed to the hap2 partner names, keep chromosome genes only
python3 - <<PY
m=dict(l.split() for l in open('hap1_rename.tsv'))
out=open('h1.bed','w'); keep=set()
for l in open('${S}_hap1.bed'):
    x=l.split('\t')
    if x[0] in m: x[0]=m[x[0]]; out.write('\t'.join(x)); keep.add(x[3])
out.close()
o=open('h1.pep','w'); w=False
for l in open('${S}_hap1.pep'):
    if l.startswith('>'): w=l[1:].split()[0] in keep
    if w: o.write(l)
print('hap1 chromosome genes:',len(keep))
PY
cp $BASE/results/synteny/${S}_hap2.bed h2.bed 2>/dev/null || python3 $BASE/scripts/genome/longest_iso.py $V2/${S}_hap2.gff3 $V2/${S}_hap2.prot.fa h2 '^hap2_chr'
cp $BASE/results/synteny/${S}_hap2.pep h2.pep 2>/dev/null || true
python -m jcvi.compara.catalog ortholog h1 h2 --dbtype prot --no_strip_names --cpus=16
cp h1.h2.anchors h1.bed h2.bed $R/
# 4. hap1 repeat density per 1 Mb: masked fraction + classes
OUT1=$(ls $SHARE/*/nuclear/hap1_repeatMasker/*.hap1.*.fa.out | grep -i $( [ $S = fol ] && echo folio || echo visc ) | head -1); echo "hap1 RepeatMasker: $OUT1"
export OUT1 S
python3 - <<'PY'
import os, collections, pandas as pd
S=os.environ['S']; m=dict(l.split() for l in open('hap1_rename.tsv')); WIN=1_000_000
rows=[]; name=None; seq=[]
def flush():
    if name in m:
        s=''.join(seq)
        for w0 in range(0,len(s),WIN):
            c=s[w0:w0+WIN]; low=sum(1 for ch in c if ch.islower()); n=c.count('N')+c.count('n')
            rows.append(dict(chr=m[name],hap1_name=name,window_start=w0,n_bases=len(c),masked_frac=low/max(1,len(c)-n)))
for line in open(os.path.expanduser(f'~/projects/def-cronk/dmpercy/refs/plants/v2/{S}_hap1.masked.fa')):
    if line.startswith('>'): flush(); name=line[1:].split()[0]; seq=[]
    else: seq.append(line.strip())
flush(); df=pd.DataFrame(rows)
def cls(c):
    if c=='LTR/Gypsy': return 'Gypsy'
    if c=='LTR/Copia': return 'Copia'
    if c.startswith('LTR'): return 'LTR_other'
    if c.startswith('LINE') or c.startswith('SINE'): return 'LINE_SINE'
    if c.startswith('DNA') or c.startswith('RC'): return 'DNA'
    if c.startswith('Simple') or c.startswith('Low') or c.startswith('Satellite'): return 'Simple_Satellite'
    return 'Unknown_other' if c.startswith('Unknown') else 'other'
acc=collections.defaultdict(lambda: collections.defaultdict(int))
for line in open(os.environ['OUT1']):
    x=line.split()
    if len(x)<11 or not x[0].isdigit() or x[4] not in m: continue
    s,e,k=int(x[5]),int(x[6]),cls(x[10])
    for w0 in range(s//WIN*WIN,e,WIN): acc[(m[x[4]],w0)][k]+=min(e,w0+WIN)-max(s,w0)
for (q,w0),d in acc.items():
    i=df.index[(df.chr==q)&(df.window_start==w0)]
    for k,v in d.items(): df.loc[i,k]=v/WIN
df.to_csv(f'{S}_hap1_repeat_density_1Mb.tsv',sep='\t',index=False,float_format='%.4f'); print(df.groupby('chr').masked_frac.mean().round(3).to_dict())
PY
cp ${S}_hap1_repeat_density_1Mb.tsv $R/
# 5. Sniffles2 on the individual's own HiFi reads (35 % subsample from psmc_prep.sh) vs its hap2
RB=$HOME/scratch/work/psmc/$S.bam
if [ -f $RB ]; then
  source ~/venvs/syri/bin/activate
  [ -f $R/hifi_vs_hap2.sniffles.vcf ] || sniffles --input $RB --vcf $R/hifi_vs_hap2.sniffles.vcf --threads 16 --minsvlen 50 --reference $V2/${S}_hap2.masked.fa 2>/dev/null || sniffles --input $RB --vcf $R/hifi_vs_hap2.sniffles.vcf --threads 16 --minsvlen 50
  grep -v '^#' $R/hifi_vs_hap2.sniffles.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); t=substr($8,RSTART+7,RLENGTH-7); match($8,/;END=[0-9]+/); e=substr($8,RSTART+5,RLENGTH-5); if(t=="INV") print $1"\t"$2-1"\t"e"\tINV_reads\t"e-$2"\t"$10}' | sort -k1,1 -k2,2n > $R/sniffles_inversions.bed
  echo "Sniffles SVs: $(grep -vc '^#' $R/hifi_vs_hap2.sniffles.vcf); inversions: $(wc -l < $R/sniffles_inversions.bed)"
else echo "no HiFi BAM at $RB - skipping Sniffles"; fi
echo "== done $S $(date)"; ls -la $R
