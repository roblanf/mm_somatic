#!/usr/bin/env python3
"""The organelles: where the reads disagree with the chloroplast and mitochondrion sequences.

The organelle sequences have far more reads than the chromosomes, so they are piled up on their
own (stage_01_genome/Snakefile, rules org_*), with an explicit limit on the reads read at one
position, on all reads and on random shares of the read pairs, and under more than one mapping
quality cutoff. This script puts the runs side by side.

Words as in scripts/disagreement_sites.py: a site is a listed record of bcftools mpileup; its
alternative is the allele, other than the reference, that most reads show; the two shares are the
reads that do not show the reference and the reads that show the alternative, of all reads
counted at the site. A site is one sequence, position, reference allele and kind (substitution,
or insertion or deletion); it is followed across the runs by that key.

Outputs
  --sites     one row per site and run: the read counts, both shares (percent), and over the
              branches with at least --branch-min-reads reads the lowest and the highest share of
              the alternative, and the share in every branch (in the order of the samples of the
              pileup; empty for a branch with fewer reads)
  --summary   per sequence and run: depth, sites at or above each marked cutoff; how many of
              the sites at 90% or more in the run on all reads are found again in the other
              runs; the sites at 90% or more, one by one; the sites at which some branches
              show the alternative and others do not, one by one; and the insertions and
              deletions at 50% to under 90%, one by one
"""
import argparse
import subprocess
from collections import defaultdict

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--pileup-dir", required=True, help="holds <setting>.f<fraction>.bcf and .depth.tsv")
ap.add_argument("--settings", nargs="+", required=True)
ap.add_argument("--fractions", nargs="+", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--marked", type=int, nargs="+", required=True)
ap.add_argument("--branch-min-reads", type=int, required=True)
ap.add_argument("--max-depth", type=int, required=True, help="the pileup reads at most this many reads at a position")
ap.add_argument("--sites", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.fai))}
seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes))
runs = [(s, f) for s in a.settings for f in a.fractions]

rows, depth_rows = [], []
samples = None
for setting, fraction in runs:
    stem = f"{a.pileup_dir}/{setting}.f{fraction}"
    names = subprocess.run(["bcftools", "query", "-l", f"{stem}.bcf"], capture_output=True, text=True, check=True).stdout.split()
    if samples is not None and names != samples:
        raise SystemExit(f"{stem}.bcf has other samples than the first pileup")
    samples = names
    t = pd.read_csv(f"{stem}.depth.tsv", sep="\t", header=None, names=["seq", "depth", "positions"])
    for seq, x in t.groupby("seq"):
        d = np.repeat(x.depth.to_numpy(), x.positions.to_numpy())
        d = np.concatenate([np.zeros(fai[seq] - len(d), dtype=d.dtype), d])
        depth_rows.append(dict(setting=setting, fraction=fraction, seq=seq, positions=fai[seq], positions_with_reads=int((d > 0).sum()),
                               depth_median=float(np.median(d)), depth_5pct=float(np.percentile(d, 5)), depth_95pct=float(np.percentile(d, 95)),
                               depth_highest=int(d.max())))
    cmd = ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/INDEL\t%INFO/AD[\t%AD]\n", f"{stem}.bcf"]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        seq, pos, ref, alts, indel = f[0], int(f[1]), f[2], f[3].split(","), f[4] == "1"
        ad = [int(x) for x in f[5].split(",")]
        real = [i for i, alt in enumerate(alts, start=1) if alt != "<*>"]
        if not real:
            continue
        top = max(real, key=lambda i: ad[i])
        depth = sum(ad)
        shares, per_branch = [], []
        for x in f[6:]:
            v = [int(y) if y != "." else 0 for y in x.split(",")]
            if sum(v) >= a.branch_min_reads:
                shares.append(100 * (v[top] if top < len(v) else 0) / sum(v))
                per_branch.append(f"{shares[-1]:.1f}")
            else:
                per_branch.append("")
        rows.append(dict(setting=setting, fraction=fraction, seq=seq, pos=pos, kind="insertion or deletion" if indel else "substitution",
                         ref=ref, alt=alts[top - 1], reads=depth, ref_reads=ad[0], alt_reads=ad[top],
                         not_reference_pct=round(100 * (depth - ad[0]) / depth, 3), one_alternative_pct=round(100 * ad[top] / depth, 3),
                         branches_judging=len(shares), lowest_branch_pct=round(min(shares), 1) if shares else "",
                         highest_branch_pct=round(max(shares), 1) if shares else "", branch_pct=",".join(per_branch)))
    if p.wait() != 0:
        raise SystemExit(f"bcftools query failed on {stem}.bcf")

S = pd.DataFrame(rows)
S.to_csv(a.sites, sep="\t", index=False)
DP = pd.DataFrame(depth_rows)

L = []
w = L.append
w("The organelles: where the reads disagree with the chloroplast and mitochondrion sequences")
w("=" * 88)
w("")
w("A run is one setting of the read filters (the name gives the mapping quality cutoff first) on one")
w("random share of the read pairs (1 = all). Shares of reads are in percent of the reads counted at a site.")
w("")
w(f"1. Depth and sites, per sequence and run. The pileup reads at most {a.max_depth:,} reads at a position; the highest depth")
w(f"   of any position in any run is {int(DP.depth_highest.max()):,}")
w("   sequence            class   setting            share of pairs   median depth   5% to 95% of positions   highest   positions without reads   sites listed   "
  + "   ".join(f"{m}% or more" for m in a.marked) + "   (one alternative; in brackets: not reference)")
for seq in sorted(DP.seq.unique(), key=lambda s: (seq_class.get(s, ""), s)):
    for setting, fraction in runs:
        d = DP[(DP.seq == seq) & (DP.setting == setting) & (DP.fraction == fraction)]
        if d.empty:
            continue
        d = d.iloc[0]
        x = S[(S.seq == seq) & (S.setting == setting) & (S.fraction == fraction)]
        cells = "   ".join(f"{int((x.one_alternative_pct >= m).sum()):>4} ({int((x.not_reference_pct >= m).sum()):>4})" for m in a.marked)
        w(f"   {seq:<18}  {seq_class.get(seq, ''):<6}  {setting:<17}  {fraction:>14}   {d.depth_median:>12,.0f}   {d.depth_5pct:>9,.0f} to {d.depth_95pct:>9,.0f}   {int(d.depth_highest):>7,}"
          f"   {int(d.positions - d.positions_with_reads):>23,}   {len(x):>12,}   {cells}")
w("")
key = ["seq", "pos", "kind", "ref"]
for setting in a.settings:
    full = S[(S.setting == setting) & (S.fraction == a.fractions[0])]
    w(f"2. Setting {setting}: the sites at 90% or more (one alternative) on a share of {a.fractions[0]} of the pairs, in the other runs")
    strong = full[full.one_alternative_pct >= 90]
    w(f"   sites: {len(strong):,} ({int((strong.kind == 'substitution').sum()):,} substitutions)")
    for fraction in a.fractions[1:]:
        o = S[(S.setting == setting) & (S.fraction == fraction)]
        m = strong.merge(o, on=key, how="left", suffixes=("", "_o"))
        w(f"   share of pairs {fraction}: listed again {int(m.one_alternative_pct_o.notna().sum()):,}, at 90% or more {int((m.one_alternative_pct_o >= 90).sum()):,}, "
          f"with the same alternative {int((m.alt == m.alt_o).sum()):,}; sites at 90% or more there that are not at 90% on all pairs: "
          f"{len(o[o.one_alternative_pct >= 90].merge(strong, on=key, how='left', indicator=True).query('_merge == \"left_only\"')):,}")
    others = [s for s in a.settings if s != setting]
    for other in others:
        o = S[(S.setting == other) & (S.fraction == a.fractions[0])]
        m = strong.merge(o, on=key, how="left", suffixes=("", "_o"))
        w(f"   under {other} (all pairs): listed {int(m.one_alternative_pct_o.notna().sum()):,}, at 90% or more {int((m.one_alternative_pct_o >= 90).sum()):,}")
    w("")
w(f"3. Sites between 10% and 90% (one alternative) on all pairs: the organelle copies of a plant, or of a branch, can differ")
w(f"   (branches with at least {a.branch_min_reads} reads; the lowest and highest share of the alternative among them)")
w("   setting            sequence            sites   highest branch under 2 x lowest   highest branch at least 2 x lowest   lowest 0 and highest 50 or more")
for setting in a.settings:
    full = S[(S.setting == setting) & (S.fraction == a.fractions[0]) & (S.one_alternative_pct >= 10) & (S.one_alternative_pct < 90) & (S.branches_judging > 0)]
    for seq, x in full.groupby("seq"):
        lo, hi = x.lowest_branch_pct.astype(float), x.highest_branch_pct.astype(float)
        w(f"   {setting:<17}  {seq:<18}  {len(x):>5,}   {int((hi < 2 * lo).sum()):>31,}   {int((hi >= 2 * lo).sum()):>34,}   {int(((lo == 0) & (hi >= 50)).sum()):>31,}")
w("")
w("4. The sites at 90% or more (one alternative) on all pairs, one by one")
w("   setting            sequence            position   kind                    reference > alternative            reads   one alternative   not reference   lowest and highest branch")
for setting in a.settings:
    full = S[(S.setting == setting) & (S.fraction == a.fractions[0]) & (S.one_alternative_pct >= 90)]
    for r in full.sort_values(["seq", "pos"]).itertuples():
        change = f"{r.ref} > {r.alt}"
        w(f"   {setting:<17}  {r.seq:<18}  {r.pos:>8,}   {r.kind:<22}  {change[:30]:<30}  {r.reads:>7,}   {r.one_alternative_pct:>14.1f}%   {r.not_reference_pct:>12.1f}%   "
          f"{r.lowest_branch_pct} to {r.highest_branch_pct}")
w("")
w("5. The sites at which some branches show the alternative and others do not, on all pairs: every branch has")
w(f"   at least {a.branch_min_reads} reads, the lowest branch is under 10% and the highest at 50% or more. The branches listed are those at 50% or more.")
w(f"   Branches, in the order of the shares in the table of sites: {' '.join(samples)}")
w("   setting            sequence            position   reference > alternative                  reads   one alternative   branches that show the alternative (their lowest share; highest share among the others)")
for setting in a.settings:
    full = S[(S.setting == setting) & (S.fraction == a.fractions[0]) & (S.branches_judging == len(samples))]
    for r in full.sort_values(["seq", "pos"]).itertuples():
        v = [float(x) for x in r.branch_pct.split(",")]
        if min(v) >= 10 or max(v) < 50:
            continue
        with_alt = [n for n, x in zip(samples, v) if x >= 50]
        change = f"{r.ref} > {r.alt}"
        w(f"   {setting:<17}  {r.seq:<18}  {r.pos:>8,}   {change[:38]:<38}  {r.reads:>7,}   {r.one_alternative_pct:>14.1f}%   "
          f"{' '.join(with_alt)} ({min(x for x in v if x >= 50):.1f}%; {max([x for x in v if x < 50], default=0):.1f}%)")
w("")
w("6. Insertions and deletions at which 50% to under 90% of the reads show one alternative, on all pairs, one by one.")
w("   These are runs of one base: the longer the run, the fewer reads agree on its length, at any depth")
w("   setting            sequence            position   reference > alternative                  reads   one alternative   not reference   lowest and highest branch")
for setting in a.settings:
    full = S[(S.setting == setting) & (S.fraction == a.fractions[0]) & (S.kind == "insertion or deletion")
             & (S.one_alternative_pct >= 50) & (S.one_alternative_pct < 90)]
    for r in full.sort_values(["seq", "pos"]).itertuples():
        change = f"{r.ref} > {r.alt}"
        w(f"   {setting:<17}  {r.seq:<18}  {r.pos:>8,}   {change[:38]:<38}  {r.reads:>7,}   {r.one_alternative_pct:>14.1f}%   {r.not_reference_pct:>12.1f}%   "
          f"{r.lowest_branch_pct} to {r.highest_branch_pct}")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")
