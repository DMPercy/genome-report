#!/usr/bin/env python3
"""Ancestry of the two reference-genome individuals at the plant AIMs.
Usage: module load StdEnv/2023 python/3.11 scipy-stack; python3 paint_refgenomes.py
Inputs (results/refgenome_check/): <tag>.aim_bases.tsv for fol_hap1, fol_hap2, vis_hap1, vis_hap2 (from bcftools),
        fol_reads.geno.gz, vis_reads.geno.gz (ANGSD posteriors, -doGeno 8) ; results/angsd_plant/aims_foliolosus.tsv
Outputs: refgenome_haplotype_windows.tsv (per haplotype, per 1-Mb window: n AIMs, fraction viscosus alleles),
         refgenome_summary.txt (genome-wide fractions, tract list, read-based hybrid index/heterozygosity)."""
import os, gzip, numpy as np, pandas as pd
base = os.path.expanduser("~/projects/def-cronk/dmpercy"); R = f"{base}/results/refgenome_check"
aims = pd.read_csv(f"{base}/results/angsd_plant/aims_foliolosus.tsv", sep="\t")
aims["vis_allele"] = np.where(aims.p_vis > aims.p_fol, aims.minor, aims.major)
aims["fol_allele"] = np.where(aims.p_vis > aims.p_fol, aims.major, aims.minor)
key = aims.set_index(["chr", "pos"])
out = open(f"{R}/refgenome_summary.txt", "w")
def say(s): print(s); out.write(s + "\n")

WIN = 1_000_000; rows = []
for tag in ["fol_hap1", "fol_hap2", "vis_hap1", "vis_hap2"]:
    f = f"{R}/{tag}.aim_bases.tsv"
    if not os.path.exists(f): say(f"{tag}: missing"); continue
    calls = []
    for line in open(f):
        x = line.rstrip("\n").split("\t")
        if len(x) < 5: continue                          # truncated / malformed line
        c, p, ref, alt, ad = x[:5]
        p = int(p)
        if (c, p) not in key.index: continue
        alleles = [ref] + ([] if alt == "." else alt.split(","))
        depth = [int(x) for x in ad.split(",")]
        if sum(depth) == 0: continue
        base = alleles[int(np.argmax(depth))]            # the haplotype's base at this AIM
        va, fa = key.loc[(c, p), "vis_allele"], key.loc[(c, p), "fol_allele"]
        if base == va: anc = 1
        elif base == fa: anc = 0
        else: continue                                   # third allele / indel
        calls.append((c, p, anc))
    d = pd.DataFrame(calls, columns=["chr", "pos", "vis"])
    say(f"\n{tag}: {len(d)} AIMs scored; genome-wide viscosus-allele fraction = {d.vis.mean():.4f}")
    d["win"] = d.pos // WIN
    w = d.groupby(["chr", "win"]).vis.agg(["size", "mean"]).reset_index()
    w["tag"] = tag; rows.append(w)
    # tracts: runs of >= 3 consecutive windows (>= 20 AIMs each) with the 'other' species' allele fraction > 0.8
    other = (lambda x: x > 0.8) if tag.startswith("fol") else (lambda x: x < 0.2)
    for c, g in w[w["size"] >= 20].groupby("chr"):
        g = g.sort_values("win"); run = []
        for _, r in g.iterrows():
            if other(r["mean"]): run.append(r)
            else:
                if len(run) >= 3: say(f"   tract: {c}:{int(run[0].win)*WIN/1e6:.0f}-{(int(run[-1].win)+1)*WIN/1e6:.0f} Mb ({len(run)} windows)")
                run = []
        if len(run) >= 3: say(f"   tract: {c}:{int(run[0].win)*WIN/1e6:.0f}-{(int(run[-1].win)+1)*WIN/1e6:.0f} Mb ({len(run)} windows)")
    # chromosome-level summary
    cs = d.groupby("chr").vis.agg(["size", "mean"])
    say("   per-chromosome viscosus fraction: " + ", ".join(f"{c.replace('hap2_','')}={m:.2f}" for c, m in cs["mean"].items()))
if rows: pd.concat(rows).to_csv(f"{R}/refgenome_haplotype_windows.tsv", sep="\t", index=False)

# read-based index, as for the popgen plants (calibration constants from plant_nuclear_summary: fol 0.082, vis 0.909)
for tag in ["fol_reads", "vis_reads"]:
    f = f"{R}/{tag}.geno.gz"
    if not os.path.exists(f): say(f"{tag}: missing"); continue
    per = {}
    with gzip.open(f, "rt") as fh:
        for l in fh:
            x = l.rstrip("\t\n").split("\t"); c, p = x[0], int(x[1])
            if (c, p) not in key.index: continue
            post = np.array(x[2:5], dtype=float)
            if np.all(np.abs(post - 1/3) < 0.01): continue
            minor_dose = post[1] + 2 * post[2]
            vis_dose = minor_dose if key.loc[(c, p), "p_vis"] > key.loc[(c, p), "p_fol"] else 2 - minor_dose
            d = per.setdefault(c, [0.0, 0.0, 0]); d[0] += vis_dose; d[1] += post[1]; d[2] += 1
    dos = sum(v[0] for v in per.values()); het = sum(v[1] for v in per.values()); n = sum(v[2] for v in per.values())
    hi = dos / (2 * n); say(f"\n{tag}: {n} AIMs; raw hybrid index {hi:.4f} (calibrated {(hi-0.082)/(0.909-0.082):.3f}); interspecific het {het/n:.4f} (parental floor ~0.14-0.16, F1 ~0.8)")
    say("   per-chromosome calibrated index / het: " + ", ".join(f"{c.replace('hap2_','')}={(v[0]/(2*v[2])-0.082)/0.827:.2f}/{v[1]/v[2]:.2f}" for c, v in sorted(per.items(), key=lambda kv: int(kv[0].split('chr')[-1]))))
out.close(); print("->", f"{R}/refgenome_summary.txt")
