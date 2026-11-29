# Adenocarpus genome report — analysis scripts

Scripts for the comparative analyses in *Chromosome-level reference genomes for two endemic Canarian codeso, Adenocarpus foliolosus and A. viscosus* (Percy, Yanta, Patiño, Reyes-Betancort & Cronk). They cover the steps between the finished assemblies/annotations and Figures 1, 2 and S3: structural variation, gene-based synteny with *Lupinus albus*, Ks distributions, evidence-based classification of gene models, repeat density, reference-individual ancestry and the figure drawing. Assembly, scaffolding and annotation were run with the published tools listed in Table 1 of the paper with default parameters and are not repeated here.

The cluster scripts (`*.sh`) are Slurm job scripts, the figure scripts are plain Python 3.11 (numpy, pandas, scipy, matplotlib 3.11, pyCirclize 1.10, mappy 2.28) run on the tables the cluster scripts produce; input paths are set at the top of each script.

## Software versions used

minimap2 2.30 (mappy 2.28 for the organelle comparisons), SyRI 1.8.2, Sniffles2 2.8.1, bedtools 2.31.0, samtools 1.22.1, bcftools 1.22, JCVI 1.6.7 with LAST 1642, PAML 4.10.7 (yn00), BUSCO 6.1.0 (eudicots_odb10, fabales_odb10), ANGSD 0.940, pyCirclize 1.10, matplotlib 3.11.

## Directory contents

**01_structural_variation/** — inversions between and within the reference individuals.
- `syri_sv.sh` — minimap2 (`asm5 --eqx`) alignment of *A. viscosus* H2 to *A. foliolosus* H2, SyRI; Sniffles2 on *A. viscosus* HiFi reads mapped to the *A. foliolosus* reference (`map-hifi`).
- `sv_finish.sh` — SyRI inversions ≥ 50 kb, reciprocal-overlap test against the Sniffles2 inversions (bedtools intersect), comparison with the inverted orthologue blocks from the gene-based synteny.
- `hap_circos.sh` — the same comparison within each individual (H1 vs H2; SyRI, MCScan H1–H2, Sniffles2 on the individual's own HiFi reads) for the heterozygous inversions and the per-haplotype gene/repeat tracks.
- `organelle_reads.sh` — HiFi read support for the plastome junctions and for the two orientations of the mitochondrial 98-kb segment (reads spanning each copy of the 777-bp repeat).
- `chr23_check.sh` — confirmation of the corrected H2 chr23 orientation in the final *A. foliolosus* assembly.
- `plastome_inversion_check.sh` — alignment of the Adenocarpus plastomes to L. luteus, Lotus and Glycine for the 36-kb genistoid LSC inversion.

**02_synteny_ks/** — collinearity with *Lupinus albus* and synonymous divergence.
- `longest_iso.py` — longest isoform per gene from a GFF3 + protein/CDS FASTA.
- `synteny_jcvi.sh` — MCScan (JCVI, LAST) of *A. foliolosus* H2 vs *A. viscosus* H2 and the self-comparisons of each assembly: the 38,744 orthologous anchor pairs and the paralogous blocks drawn in Fig. 1D.
- `synteny_lupinus.sh` — MCScan (JCVI `catalog ortholog`, LAST, c-score 0.7; `synteny screen --minspan=30`) of *L. albus* CNRS_Lalb_1.0 (GCA_009771035.1) vs *A. foliolosus* H2; orthologue set = each *A. foliolosus* gene's best *Lupinus* hit.
- `busco_fabales.sh` — BUSCO fabales_odb10 (genome mode) on both *Adenocarpus* H2 assemblies and the *L. albus* chromosomes, for the annotation-independent three-way check.
- `ks_lupinus.sh`, `ks_yn00.py` — Ks with PAML yn00 on codon alignments back-translated from pairwise protein alignments (Biopython, BLOSUM62), for the four gene-pair sets of Fig. 2B–C. `data/fol_paralog_pairs.tsv` (the *A. foliolosus* paralogue pairs with their Ks) and `data/Lalb.fol_hap2.orth.anchors` (the *Lupinus*–*A. foliolosus* orthologue anchors) are the inputs used.

**03_gene_models/** — `gene_support_v2.py`, `gene_support_v2.sh`: classification of every BRAKER3 model as supported (orthologue, paralogue or BUSCO anchor, or a Pfam domain in the eggNOG-mapper output), transposon-derived (≥ 70 % of CDS in interspersed repeats) or unsupported. Usage is in the script header.

**04_repeats/** — `repeat_density.py` (masked fraction and repeat classes per 1-Mb window from the RepeatMasker output), `repeatfig2.py` (per-chromosome repeat-class profiles and the LTR-density assembly check).

**05_reference_ancestry/** — `refgenome_aims.sh`, `paint_refgenomes.py`: ancestry of the two reference individuals at the 131,901 ancestry-informative markers of the companion population study (HiFi reads genotyped with ANGSD; each assembled haplotype aligned to the *A. foliolosus* reference and scored per marker; 1-Mb painting). The marker set itself comes from the companion study's pipeline.

**06_figures/** — `circos.py` (Fig. 1D), `circos_hap.py` (within-individual circos), `mitofig.py`, `plastidfig.py`, `organelle_combined.py` (Fig. 1E–F; organelle alignments with mappy `asm5`), `threeway.py` (Fig. 2A), `ksfig2.py` (Fig. 2B–C), `busco3way.py` (three-way BUSCO summary), `invfig.py` (Fig. S3).

## Notes

Analysis pipelines, statistical analyses and figures were developed with the assistance of Claude Fable 5.1 (Anthropic) under the direction of DMP; all analyses were run, checked and interpreted by the authors. Chromosome coordinates in these scripts refer to the *A. foliolosus* H2 assembly as used for the analyses; in the final deposited assembly the first 940,014 bp of chr23 are reverse-complemented relative to that frame.
