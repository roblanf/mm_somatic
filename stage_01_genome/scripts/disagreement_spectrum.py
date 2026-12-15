#!/usr/bin/env python3
"""Which base changes the substitution sites are, by class of site.

A wrong base in the reference can be any change. A mutation in the tree is most often C to T
(or G to A, the same change read from the other strand). So the mix of base changes says what a
class of sites is made of, and it says which of the two alleles of a site is the new one: where
the reference has the old allele, reference > alternative is mostly C > T; where the reference
has the new allele, it is mostly T > C.

Words (as in scripts/disagreement_sites.py, whose table of sites is read here)
  change           reference base > alternative, with the two strands taken together and named by
                   the pyrimidine of the reference: C>A (and G>T), C>G (G>C), C>T (G>A), T>A (A>T),
                   T>C (A>G), T>G (A>C). C>T and T>C are the transitions
  share            reads that show the alternative, of all reads counted at the site (one alternative)
  clean difference every branch judges, and each agrees or keeps the reference
  class of site    clean difference, the reference has the allele of most branches (share under
                   --majority percent) or of the fewer branches (share of --majority or more);
                   otherwise by what the branches say: no branch keeps the reference, some branch
                   keeps the reference, no branch judges

Outputs
  --table    one row per class of site, depth class and band of share: sites, the six changes,
             the median share and the median depth
  --pattern-table  the clean differences by pattern (which branches show the alternative): sites
             and the six changes. Mostly C>T: the branches that show the alternative have the new
             allele. Mostly T>C: the reference and the branches that agree with it have the new allele
  --summary  the rows that the report quotes

The table is for the chromosomes outside the masked and excluded stretches.
"""
import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sites", required=True)
ap.add_argument("--bands", type=float, nargs="+", required=True)
ap.add_argument("--majority", type=float, required=True)
ap.add_argument("--patterns", required=True, help="disagreements_branch_patterns.tsv: its column `branches` names the branches of a pattern")
ap.add_argument("--min-pattern-sites", type=int, default=50)
ap.add_argument("--pattern-table", required=True)
ap.add_argument("--table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

FOLD = {("C", "A"): "C>A", ("G", "T"): "C>A", ("C", "G"): "C>G", ("G", "C"): "C>G", ("C", "T"): "C>T", ("G", "A"): "C>T",
        ("T", "A"): "T>A", ("A", "T"): "T>A", ("T", "C"): "T>C", ("A", "G"): "T>C", ("T", "G"): "T>G", ("A", "C"): "T>G"}
CHANGES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]

S = pd.read_csv(a.sites, sep="\t", keep_default_na=False,
                usecols=["group", "kind", "ref", "alt", "reads", "alt_reads", "relative_depth", "depth_class", "branches_say",
                         "branches_low", "branches_R", "pattern"])
S = S[(S.group == "chromosomes") & (S.kind == "substitution")].reset_index(drop=True)
S["change"] = [FOLD.get((r.upper(), x.upper()), "other") for r, x in zip(S.ref, S.alt)]
other = int((S.change == "other").sum())
S = S[S.change != "other"].reset_index(drop=True)
S["share"] = 100 * S.alt_reads / S.reads
S["relative_depth"] = S.relative_depth.astype(float)

edges = sorted(a.bands)
labels = [f"under {edges[0]:g}"] + [f"{lo:g} to under {hi:g}" for lo, hi in zip(edges[:-1], edges[1:])] + [f"{edges[-1]:g}"]
S["band"] = [labels[int(np.searchsorted(edges, x, side="right"))] for x in np.floor(S.share)]

clean = (S.branches_say == "branches differ") & (S.branches_low == 0)
MAJ = f"clean difference, the reference has the allele of most branches (share under {a.majority:g}%)"
MIN = f"clean difference, the reference has the allele of the fewer branches (share {a.majority:g}% or more)"
S["site_class"] = np.select(
    [clean & (S.share < a.majority), clean, S.branches_say == "no branch judges", S.branches_R == 0],
    [MAJ, MIN, "no branch judges", "no branch keeps the reference"],
    default="some branch keeps the reference")
CLASSES = [MAJ, MIN, "no branch keeps the reference", "some branch keeps the reference", "no branch judges"]


def row(x, **names):
    n = len(x)
    d = dict(names, sites=n)
    for c in CHANGES:
        d[c] = int((x.change == c).sum())
    d["transitions_pct"] = round(100 * (d["C>T"] + d["T>C"]) / n, 1) if n else ""
    d["C>T_pct"] = round(100 * d["C>T"] / n, 1) if n else ""
    d["T>C_pct"] = round(100 * d["T>C"] / n, 1) if n else ""
    d["median_share_pct"] = round(float(x.share.median()), 1) if n else ""
    d["median_relative_depth"] = round(float(x.relative_depth.median()), 2) if n else ""
    return d


rows = []
for cls in CLASSES:
    for depth in ["normal", "low", "high", "any"]:
        for b in labels + ["any"]:
            x = S[(S.site_class == cls) & ((S.depth_class == depth) | (depth == "any")) & ((S.band == b) | (b == "any"))]
            if len(x):
                rows.append(row(x, site_class=cls, depth=depth, band_pct=b))
T = pd.DataFrame(rows)
T.to_csv(a.table, sep="\t", index=False)

branches = pd.read_csv(a.patterns, sep="\t", keep_default_na=False, nrows=1).branches.iloc[0].split()
C = S[clean]


def who(pattern):
    """The branches that show the alternative; named by the fewer of the two groups."""
    alt = [b for b, x in zip(branches, pattern) if x == "A"]
    ref = [b for b, x in zip(branches, pattern) if x == "R"]
    return " ".join(alt) if len(alt) <= len(ref) else "all but " + " ".join(ref)


prow = []
for pattern, x in C.groupby("pattern"):
    prow.append(row(x, pattern=pattern, branches_with_alternative=who(pattern), branches_alt=pattern.count("A")))
P = pd.DataFrame(prow).sort_values("sites", ascending=False)
P.to_csv(a.pattern_table, sep="\t", index=False)


def line(name, x):
    r = row(x)
    if not r["sites"]:
        return f"   {name:<58} {0:>8,}"
    return (f"   {name:<58} {r['sites']:>8,}   " + "   ".join(f"{100 * r[c] / r['sites']:5.1f}" for c in CHANGES)
            + f"   {r['transitions_pct']:>11}   {r['median_share_pct']:>12}   {r['median_relative_depth']:>12}")


L = []
w = L.append
w("Which base changes the substitution sites are (chromosomes, outside masked and excluded stretches)")
w("=" * 98)
w("")
w("A change is reference > alternative, both strands together: C>T includes G>A, T>C includes A>G, and so on.")
w("Share: reads that show the alternative, of all reads counted at the site. Percent of the sites of the line.")
w(f"Substitution sites: {len(S):,} (left out, a base that is not A, C, G or T: {other:,})")
head = (f"   {'':<58} {'sites':>8}   " + "   ".join(f"{c:>5}" for c in CHANGES)
        + f"   {'transitions':>11}   {'median share':>12}   {'median depth':>12}")
w("")
w("1. Clean differences among branches: every branch judges, and each agrees or keeps the reference")
w(head)
w(line("all", S[clean]))
w(line(f"the reference has the allele of most branches (under {a.majority:g}%)", S[S.site_class == MAJ]))
w(line(f"the reference has the allele of the fewer branches ({a.majority:g}%+)", S[S.site_class == MIN]))
w("   A mutation is most often C>T. Where the reference has the old allele the sites are mostly C>T, and where the")
w("   reference has the new allele they are mostly T>C.")
for depth in ["normal", "low", "high"]:
    w("")
    w(f"{dict(normal=2, low=3, high=4)[depth]}. Sites that are not clean differences, depth {depth}, by what the branches say and band of share (%)")
    w(head)
    for cls in CLASSES[2:]:
        for b in labels:
            x = S[(S.site_class == cls) & (S.depth_class == depth) & (S.band == b)]
            if len(x):
                w(line(f"{cls}; {b}", x))
w("")
w(f"5. Clean differences by which branches show the alternative (patterns with {a.min_pattern_sites} substitutions or more).")
w("   Mostly C>T: those branches have the new allele. Mostly T>C: the reference, and the branches that agree with it, have it")
w(f"   {'branches that show the alternative':<40} {'sites':>7}   {'C>T':>5}   {'T>C':>5}   {'other':>5}   {'median share':>12}")
for _, r in P[P.sites >= a.min_pattern_sites].iterrows():
    w(f"   {r.branches_with_alternative:<40} {int(r.sites):>7,}   {100 * r['C>T'] / r.sites:5.1f}   {100 * r['T>C'] / r.sites:5.1f}   "
      f"{100 * (r.sites - r['C>T'] - r['T>C']) / r.sites:5.1f}   {r.median_share_pct:>12}")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")
