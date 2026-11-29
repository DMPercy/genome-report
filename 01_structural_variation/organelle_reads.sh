#!/bin/bash
#SBATCH --account=def-cronk
#SBATCH --job-name=org_reads
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/org_reads_%A_%a.out
# Read support for the organelle assemblies, one task per species (0 fol = ORTS0410, 1 vis = ORTS0416):
#   map the individual's HiFi reads (the 35 % subsample from psmc_prep.sh) to its plastome + mitogenome;
#   (a) plastome: depth per 500 bp (uniformity), reads spanning each IR junction (JLB, JSB, JSA, JLA);
#   (b) mitogenome: reads spanning the 777-bp inverted repeat in each configuration -> isomer frequencies.
# Usage: sbatch --array=0-1 organelle_reads.sh ; results in results/organelle_reads/<sp>/
set -euo pipefail
module load StdEnv/2023 minimap2 samtools python/3.11 scipy-stack
source ~/venvs/syri/bin/activate   # pysam
BASE=$HOME/projects/def-cronk/dmpercy; O=$BASE/refs/organelles
SP=( fol vis ); S=${SP[$SLURM_ARRAY_TASK_ID]}; LONG=$( [ $S = fol ] && echo foliolosus || echo viscosus )
R=$BASE/results/organelle_reads/$S; W=$HOME/scratch/work/org_reads_$S; mkdir -p $R $W; cd $W
PLT=$O/Adenocarpus_${LONG}.pltd.fasta
MITO=$( [ $S = fol ] && echo $O/Adenocarpus_foliolosus.mito.fasta || echo $O/Adenocarpus_viscosus.mito.ctg.fasta )
RB=$HOME/scratch/work/psmc/$S.bam
# reads: all HiFi reads of the subsample as fastq (organelle reads are a small fraction; mapping everything to a 600-kb reference is quick)
[ -f reads.fq.gz ] || samtools fastq -@4 $RB 2>/dev/null | gzip > reads.fq.gz
# doubled plastome/mitogenome (circular): map to a reference where each molecule is concatenated with itself, so reads across the origin map contiguously
python3 - <<PY
from Bio import SeqIO
out=open('org2x.fa','w')
for f,tag in [('$PLT','plt'),('$MITO','mito')]:
    r=next(SeqIO.parse(f,'fasta')); s=str(r.seq); out.write(f'>{tag}\n{s}{s}\n')
    open(f'{tag}.len','w').write(str(len(s)))
PY
[ -f org.bam ] || { minimap2 -ax map-hifi -t 8 org2x.fa reads.fq.gz 2>/dev/null | samtools view -b -F 4 -q 20 - | samtools sort -@4 -o org.bam && samtools index org.bam; }
samtools flagstat org.bam | head -5
python3 - <<'PY'
import pysam, numpy as np, collections, os
from Bio import SeqIO
bam=pysam.AlignmentFile('org.bam'); Lp=int(open('plt.len').read()); Lm=int(open('mito.len').read())
rep=open('read_support.txt','w')
def say(s): print(s); rep.write(s+'\n')
# ---- plastome: depth per 500 bp over one copy (reads mapped to positions >= L are folded back)
dep=np.zeros(Lp)
for col in bam.pileup('plt',0,2*Lp,truncate=True,stepper='nofilter',max_depth=100000):
    dep[col.reference_pos % Lp]+=col.nsegments
w=500; prof=[dep[i:i+w].mean() for i in range(0,Lp,w)]
say(f'plastome: mean depth {dep.mean():.0f}x, min 500-bp window {min(prof):.0f}x, max {max(prof):.0f}x, CV {np.std(prof)/np.mean(prof):.2f}')
np.savetxt('plastome_depth_500bp.tsv',np.c_[np.arange(0,Lp,w),prof],fmt='%d\t%.1f',header='start\tdepth')
# IR junctions from the sequence (same method as in the local QC)
s=str(next(SeqIO.parse('org2x.fa','fasta')).seq)[:Lp]
from Bio.Seq import Seq
rc=lambda x:str(Seq(x).reverse_complement())
seed=s[100000:100100]; j=s.find(rc(seed)); a0,a1,b0,b1=100000,100100,j,j+100
while a0>0 and b1<Lp and s[a0-1]==rc(s[b1])[0]: a0-=1; b1+=1
while a1<Lp and b0>0 and s[a1]==rc(s[b0-1])[0]: a1+=1; b0-=1
J={'JLB (LSC|IRa)':a0,'JSB (IRa|SSC)':a1,'JSA (SSC|IRb)':b0,'JLA (IRb|LSC)':b1%Lp}
for name,pos in J.items():
    n=sum(1 for r in bam.fetch('plt',max(pos-1000,0),pos+1000) if r.reference_start<=pos-1000 and r.reference_end>=pos+1000)
    n2=sum(1 for r in bam.fetch('plt',Lp+pos-1000,Lp+pos+1000) if r.reference_start<=Lp+pos-1000 and r.reference_end>=Lp+pos+1000) if pos>0 else 0
    say(f'plastome junction {name} at {pos}: reads spanning +/- 1 kb: {n+n2}')
# SSC orientation: reads spanning JSB with >= 2 kb into the SSC: count reads whose SSC part matches forward vs reverse -> both isomers expected ~50:50
# (mapping to a single orientation: reads from the other isomer appear as supplementary/split at the junction)
split=sum(1 for r in bam.fetch('plt',a1-500,a1+500) if r.is_supplementary or r.has_tag('SA'))
say(f'plastome: reads with split alignments at JSB (other SSC isomer): {split}')
# ---- mitogenome: 777-bp IR at 65050-65827 and 162057-162834 (viscosus coords; foliolosus 65043/162041)
m=str(list(SeqIO.parse('org2x.fa','fasta'))[1].seq)[:Lm]
ir1=m.find(rc(m[162057:162834][::1])) if False else None
# locate the IR copies in this assembly by the same seed method
seed=m[65100:65200]; j=m.find(rc(seed))
if j<0: seed=m[65093:65193]; j=m.find(rc(seed))
A0,A1,B0,B1=m.find(seed),m.find(seed)+100,j,j+100
while A0>0 and B1<Lm and m[A0-1]==rc(m[B1])[0]: A0-=1; B1+=1
while A1<Lm and B0>0 and m[A1]==rc(m[B0-1])[0]: A1+=1; B0-=1
say(f'mitogenome IR copies: {A0}-{A1} and {B0}-{B1} ({A1-A0} bp)')
# configuration test: for reads spanning IR copy 1 with >= 500 bp flank on both sides, the assembly configuration gives
# contiguous alignment; the alternative isomer gives a split alignment (SA tag) with the other flank.  Count both at each copy.
def classify(c0,c1):
    cont=alt=0
    for r in bam.fetch('mito',c0-500,c1+500):
        if r.reference_start<=c0-500 and r.reference_end>=c1+500: cont+=1
        elif (r.reference_end>=c1 and r.reference_start<c1-200 and r.has_tag('SA')) or (r.reference_start<=c0 and r.reference_end>c0+200 and r.has_tag('SA')): alt+=1
    return cont,alt
for lab,(c0,c1) in {'copy1':(A0,A1),'copy2':(B0,B1)}.items():
    cont,alt=classify(c0,c1); say(f'mitogenome {lab}: reads contiguous through the repeat (assembly configuration) {cont}; split at the repeat (other isomer) {alt}')
rep.close()
PY
cp read_support.txt plastome_depth_500bp.tsv $R/
echo "== done $S $(date)"; cat read_support.txt
