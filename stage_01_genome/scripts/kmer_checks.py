#!/usr/bin/env python3
"""The k-mers of the reads against the reference: tables, summary and figure.

A check of the reference that does not go through the mapping. Every k-mer of the haplotypes is
looked up in the k-mers of all reads in use (the pool). A k-mer of the reference that the reads
do not have, or have only a few times, marks an error in the reference or a place that the reads
cover badly. The sites of the pileup (scripts/disagreement_sites.py) are then laid over that, and
over the answer of Merfin, which was asked about every site with a share of --merfin-min-share
percent or more.

Words
  count            how many times the reads have a k-mer
  low k-mer        a k-mer of the reference with a count under --low-count
  low run          consecutive low k-mers; its lowest count is the lowest count among them. One
                   wrong base makes a low run of k k-mers that covers 2k - 1 bases
  quality value    Merqury's: from the share p of the k-mers of the reference that count as not
                   found, error = 1 - (1 - p)^(1/k), QV = -10 log10(error). Merqury counts a k-mer
                   as not found if the reads do not have it at all (min count 1); the other rows
                   count it as not found if the reads have it fewer than `min count` times
  Merfin changes   the candidate is in Merfin's output: with the change, alone or together with
                   its neighbours within k bases, the k-mers of the sequence fit the reads better
  group, kind, shares, bands: as in scripts/disagreement_sites.py; the tables on sites are for
                   the chromosomes outside the masked and excluded stretches

Outputs
  --qv-table       quality value per scope (both haplotypes, each haplotype, each sequence) and min count
  --runs-table     low runs of the chromosomes by lowest count: how many, and how many hold a
                   site of the pileup at or above each cutoff
  --sites-table    sites by kind and band of share (both measures): how many lie in a low run, by
                   its lowest count, and what Merfin says; the same for the sites of normal depth
  --lengths-table  length changes in runs of one base by length of the run and band: the same,
                   and for the sites of normal depth at which the reads show one base more
  --rules-table    the rules for changing the reference that are compared (--rules): the sites each
                   would change, by kind and by length of the run, and what the k-mers say about
                   them. A rule changes a site if at least `one` percent of its reads show one
                   alternative and at least `not` percent do not show the reference. Counted on the
                   sites of normal depth at which no branch keeps the reference. This compares
                   rules; it does not choose one
  --summary, --figure

Merfin can only judge a change that the k-mers can see. A run of one base of n bases leaves
k - n bases of a k-mer for the sequence beside it, so the answer on long runs says nothing; the
summary shows from which length that is.
"""
import argparse
import gzip
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--k", type=int, required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--qv", required=True, help="Merqury: <name>.qv")
ap.add_argument("--sequence-qv", nargs="+", required=True, help="Merqury: <name>.<haplotype>.qv, in the order of --haplotypes")
ap.add_argument("--read-counts", nargs="+", required=True, help="<haplotype>.read_counts.tsv, same order")
ap.add_argument("--low-runs", nargs="+", required=True, help="<haplotype>.low_runs.bed, same order")
ap.add_argument("--histogram", required=True, help="meryl histogram of the pool")
ap.add_argument("--haploid-depth", required=True)
ap.add_argument("--genomescope-summary", required=True)
ap.add_argument("--sites", required=True)
ap.add_argument("--merfin-in", required=True)
ap.add_argument("--merfin-out", required=True)
ap.add_argument("--merfin-min-share", type=float, required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--stretches", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--min-counts", type=int, nargs="+", required=True)
ap.add_argument("--low-count", type=int, required=True)
ap.add_argument("--bands", type=float, nargs="+", required=True)
ap.add_argument("--marked", type=int, nargs="+", required=True)
ap.add_argument("--qv-table", required=True)
ap.add_argument("--runs-table", required=True)
ap.add_argument("--sites-table", required=True)
ap.add_argument("--lengths-table", required=True)
ap.add_argument("--rules", nargs="+", required=True,
                help="rules for changing the reference that are compared, each as one:not (percent of the reads that show one "
                     "alternative, percent that do not show the reference)")
ap.add_argument("--rule-run-lengths", type=int, nargs="+", required=True, help="runs of one base are split at these lengths")
ap.add_argument("--rules-table", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--figure", required=True)
a = ap.parse_args()
K = a.k

seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes))


def read_bed(path):
    d = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and not line.startswith("#"):
            d[f[0]].append((int(f[1]), int(f[2])))
    return {s: sorted(v) for s, v in d.items()}


stretches, n_runs = read_bed(a.stretches), read_bed(a.n_bed)


def overlaps(table, seq, start, end):
    return any(b < end and e > start for b, e in table.get(seq, ()))


def qv_of(below, total):
    if total == 0:
        return float("nan"), float("nan")
    err = 1 - (1 - below / total) ** (1 / K)
    return err, (float("inf") if err <= 0 else -10 * np.log10(err))


# ------------------------------------------------------------------ quality values at every min count
per_seq = {}                       # sequence -> (haplotype, k-mers, k-mers the reads do not have)
for hap, path in zip(a.haplotypes, a.sequence_qv):
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        per_seq[f[0]] = (hap, int(f[2]), int(f[1]))
counts = defaultdict(lambda: defaultdict(int))      # sequence -> count -> k-mers
for path in a.read_counts:
    for line in open(path):
        s, c, n = line.rstrip("\n").split("\t")
        counts[s][int(c)] += int(n)
mismatch = 0                       # Merqury and the position tally must agree on the k-mers found
for s, (hap, total, absent) in per_seq.items():
    mismatch += abs((total - absent) - sum(counts[s].values()))


def below(seqs, m):
    return sum(per_seq[s][2] + sum(n for c, n in counts[s].items() if c < m) for s in seqs)


scopes = [("both haplotypes", "all", list(per_seq))]
for hap in a.haplotypes:
    scopes.append((hap, "haplotype", [s for s in per_seq if per_seq[s][0] == hap]))
    scopes.append((f"{hap} chromosomes", "chromosomes of a haplotype",
                   [s for s in per_seq if per_seq[s][0] == hap and seq_class.get(s, "").endswith(":chromosome")]))
    scopes.append((f"{hap} unplaced", "unplaced sequences of a haplotype",
                   [s for s in per_seq if per_seq[s][0] == hap and not seq_class.get(s, "").endswith(":chromosome")]))
for s in per_seq:
    if seq_class.get(s, "").endswith(":chromosome"):
        scopes.append((s, "sequence", [s]))
qv_rows = []
for name, level, seqs in scopes:
    total = sum(per_seq[s][1] for s in seqs)
    for m in sorted(a.min_counts):
        b = below(seqs, m)
        err, qv = qv_of(b, total)
        qv_rows.append(dict(scope=name, level=level, sequences=len(seqs), min_count=m, kmers=total, kmers_not_found=b,
                            error_per_base=f"{err:.3e}", qv=round(qv, 2)))
QV = pd.DataFrame(qv_rows)
QV.to_csv(a.qv_table, sep="\t", index=False)
merqury = [line.rstrip("\n").split("\t") for line in open(a.qv)]

# ------------------------------------------------------------------------------ the sites of the pileup
edges = sorted(a.bands)
labels = [f"under {edges[0]:g}"] + [f"{lo:g} to under {hi:g}" for lo, hi in zip(edges[:-1], edges[1:])] + [f"{edges[-1]:g}"]


def band(cls):
    return labels[int(np.searchsorted(edges, cls, side="right"))]


S = pd.read_csv(a.sites, sep="\t", keep_default_na=False,
                usecols=["seq", "pos", "group", "kind", "type", "length", "copies_in_reference", "ref", "alt", "reads", "ref_reads",
                         "alt_reads", "depth_class", "branches_say", "branches_low", "branches_R"])
S = S[S.group == "chromosomes"].reset_index(drop=True)
S["normal"] = S.depth_class == "normal"
S["clean"] = (S.kind == "substitution") & (S.branches_say == "branches differ") & (S.branches_low == 0)
S["c_one"] = 100 * S.alt_reads // S.reads
S["c_not"] = 100 * (S.reads - S.ref_reads) // S.reads
S["band_one"] = [band(x) for x in S.c_one]
S["band_not"] = [band(x) for x in S.c_not]

asked, changed = set(), set()
for path, target in ((a.merfin_in, asked), (a.merfin_out, changed)):
    for line in open(path):
        if not line.startswith("#"):
            f = line.split("\t", 5)
            target.add((f[0], int(f[1]), f[3], f[4]))
unmatched = len(changed - asked)
keys = list(zip(S.seq, S.pos, S.ref, S.alt))
S["asked"] = [k_ in asked for k_ in keys]
S["changed"] = [k_ in changed for k_ in keys]

# ---------------------------------------------------------------------------------------- the low runs
run_edges = sorted(set([1] + [m for m in a.min_counts if 1 < m < a.low_count]))
run_labels = ["0"] + [f"{lo} to {hi - 1}" for lo, hi in zip(run_edges, run_edges[1:] + [a.low_count])]


def run_class(c):
    return run_labels[int(np.searchsorted(run_edges, c, side="right"))]


runs = []
for path in a.low_runs:
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        s, b, e, n, lowest = f[0], int(f[1]), int(f[2]), int(f[3]), int(f[4])
        if not seq_class.get(s, "").endswith(":chromosome") or overlaps(stretches, s, b, e) or overlaps(n_runs, s, b - K, e + K):
            continue
        runs.append((s, b, e, n, lowest))
R = pd.DataFrame(runs, columns=["seq", "start", "end", "kmers", "lowest"])
R["cls"] = [run_class(c) for c in R.lowest]
# each site: the lowest count of a low run that holds it (the position of the site is inside the
# bases that the low k-mers cover); each low run: the highest share among the sites it holds
S["run_lowest"] = -1
R["best_one"], R["best_not"], R["sites_inside"] = -1, -1, 0
for seq, r in R.groupby("seq"):
    sidx = np.flatnonzero((S.seq == seq).to_numpy())
    if len(sidx) == 0:
        continue
    pos = S.pos.to_numpy()[sidx]
    order = np.argsort(pos, kind="stable")
    pos, sidx = pos[order], sidx[order]
    starts, ends = r.start.to_numpy(), r.end.to_numpy()
    lo = np.searchsorted(pos, starts + 1, side="left")        # sites with start < pos <= end (pos is 1-based)
    hi = np.searchsorted(pos, ends, side="right")
    c_one, c_not = S.c_one.to_numpy(), S.c_not.to_numpy()
    run_lowest = S.run_lowest.to_numpy().copy()
    best_one, best_not, inside = [], [], []
    for i, (x, y, lowest) in enumerate(zip(lo, hi, r.lowest.to_numpy())):
        inside.append(y - x)
        if y > x:
            ids = sidx[x:y]
            best_one.append(int(c_one[ids].max()))
            best_not.append(int(c_not[ids].max()))
            cur = run_lowest[ids]
            run_lowest[ids] = np.where((cur < 0) | (lowest < cur), lowest, cur)
        else:
            best_one.append(-1)
            best_not.append(-1)
    S["run_lowest"] = run_lowest
    R.loc[r.index, "best_one"], R.loc[r.index, "best_not"], R.loc[r.index, "sites_inside"] = best_one, best_not, inside
S["run_cls"] = [run_class(c) if c >= 0 else "not in a low run" for c in S.run_lowest]

run_rows = []
for cls in run_labels:
    x = R[R.cls == cls]
    row = dict(lowest_count=cls, low_runs=len(x), kmers=int(x.kmers.sum()), one_kmer_long=int((x.kmers == 1).sum()),
               k_kmers_or_more=int((x.kmers >= K).sum()), with_a_listed_site=int((x.sites_inside > 0).sum()))
    for m in a.marked:
        row[f"with_site_one_alternative_{m}"] = int((x.best_one >= m).sum())
    for m in a.marked:
        row[f"with_site_not_reference_{m}"] = int((x.best_not >= m).sum())
    run_rows.append(row)
RT = pd.DataFrame(run_rows)
RT.to_csv(a.runs_table, sep="\t", index=False)

KINDS = ["substitution", "run of one base", "short repeat", "other indel"]
site_classes = run_labels + ["not in a low run"]
site_rows = []
for measure, col in (("one_alternative", "band_one"), ("not_reference", "band_not")):
    for kind in KINDS:
        for b in labels:
            x = S[(S.kind == kind) & (S[col] == b)]
            row = dict(measure=measure, kind=kind, band_pct=b, sites=len(x))
            for cls in site_classes:
                row[f"low_run_lowest_{cls.replace(' ', '_')}"] = int((x.run_cls == cls).sum())
            row["merfin_asked"] = int(x.asked.sum())
            row["merfin_changes"] = int(x.changed.sum())
            row["sites_normal_depth"] = int(x.normal.sum())
            row["merfin_asked_normal_depth"] = int((x.asked & x.normal).sum())
            row["merfin_changes_normal_depth"] = int((x.changed & x.normal).sum())
            row["clean_differences_asked"] = int((x.asked & x.clean).sum())
            row["clean_differences_merfin_changes"] = int((x.changed & x.clean).sum())
            site_rows.append(row)
ST = pd.DataFrame(site_rows)
ST.to_csv(a.sites_table, sep="\t", index=False)

CAP = 30
runs1 = S[S.kind == "run of one base"]
len_rows = []
for n, x in runs1.groupby(np.minimum(runs1.copies_in_reference, CAP)):
    for b in labels:
        y = x[x.band_one == b]
        if len(y):
            one = y[y.normal & (y.type == "insertion") & (y.length.abs() == 1)]
            len_rows.append(dict(run_length=int(n), band_pct=b, sites=len(y), in_a_low_run=int((y.run_lowest >= 0).sum()),
                                 low_run_lowest_under_5=int(((y.run_lowest >= 0) & (y.run_lowest < 5)).sum()),
                                 merfin_asked=int(y.asked.sum()), merfin_changes=int(y.changed.sum()),
                                 one_longer_normal_depth=len(one), one_longer_in_a_low_run=int((one.run_lowest >= 0).sum()),
                                 one_longer_merfin_asked=int(one.asked.sum()), one_longer_merfin_changes=int(one.changed.sum())))
LT = pd.DataFrame(len_rows)
LT.to_csv(a.lengths_table, sep="\t", index=False)

# ------------------------------------------------------------ the rules for changing the reference, compared
cuts = sorted(a.rule_run_lengths)
length_labels = ([f"run of one base, under {cuts[0]}"]
                 + [f"run of one base, {lo}" if hi - lo == 1 else f"run of one base, {lo} to {hi - 1}" for lo, hi in zip(cuts[:-1], cuts[1:])]
                 + [f"run of one base, {cuts[-1]} or more"])
S["length_class"] = ""
is_run = (S.kind == "run of one base").to_numpy()
S.loc[is_run, "length_class"] = [length_labels[int(np.searchsorted(cuts, n, side="right"))] for n in S.copies_in_reference[is_run]]
S["used"] = S.normal & (S.branches_R == 0)
rule_rows = []
for rule in a.rules:
    one, notref = (float(x) for x in rule.split(":"))
    hit = S[(S.c_one >= one) & (S.c_not >= notref)]
    parts = ([(k_, hit[hit.kind == k_]) for k_ in KINDS[:2]] + [(lab, hit[hit.length_class == lab]) for lab in length_labels]
             + [(k_, hit[hit.kind == k_]) for k_ in KINDS[2:]] + [("all", hit)])
    for name, x in parts:
        u = x[x.used]
        rule_rows.append(dict(one_alternative_at_least_pct=one, not_reference_at_least_pct=notref, sites_of=name, sites=len(x),
                              normal_depth_no_branch_keeps_reference=len(u), merfin_asked=int(u.asked.sum()),
                              merfin_changes=int(u.changed.sum()), in_a_low_run=int((u.run_lowest >= 0).sum()),
                              merfin_changes_or_in_a_low_run=int((u.changed | (u.run_lowest >= 0)).sum())))
RU = pd.DataFrame(rule_rows)
RU.to_csv(a.rules_table, sep="\t", index=False)

# --------------------------------------------------------------------------------------------- summary
H = pd.read_csv(a.histogram, sep=r"\s+", header=None, names=["count", "kmers"])
haploid = float(open(a.haploid_depth).read().split()[0])
L = []
w = L.append
w("The k-mers of the reads against the reference")
w("=" * 45)
w("")
w(f"k = {K}. The pool: the k-mers of the trimmed reads of every library in use, counts added up.")
w(f"A low k-mer: a k-mer of the reference that the reads have fewer than {a.low_count} times.")
w("")
w("1. The pool")
w(f"   different k-mers                       {int(H.kmers.sum()):>17,}")
w(f"   k-mers, counted every time             {int((H['count'] * H.kmers).sum()):>17,}")
w(f"   different k-mers seen once             {int(H.kmers[H['count'] == 1].sum()):>17,}")
w(f"   depth of a k-mer on one haplotype only (GenomeScope, kmercov): {haploid:g}")
w("   GenomeScope summary:")
for line in open(a.genomescope_summary):
    if line.strip() and not line.startswith(("input file", "output directory")):
        w("      " + line.rstrip("\n"))
w("")
w("2. Quality value of the reference (Merqury: a k-mer counts as not found if the reads do not have it at all)")
w("   scope                 k-mers not found            k-mers      QV   error per base")
for f in merqury:
    w(f"   {f[0]:<18} {int(f[1]):>19,}   {int(f[2]):>15,}   {float(f[3]):5.2f}   {float(f[4]):.3e}")
w(f"   (k-mers found, Merqury against the tally of positions: difference {mismatch:,})")
w("   the same when a k-mer only counts as found if the reads have it at least `min count` times")
head = [n for n, lvl, _ in scopes if lvl != "sequence"]
w("   min count   " + "   ".join(f"{n:>16}" for n in head))
for m in sorted(a.min_counts):
    w(f"   {m:>9}   " + "   ".join(f"{float(QV.qv[(QV.scope == n) & (QV.min_count == m)].iloc[0]):>16.2f}" for n in head))
w("   k-mers not found")
for m in sorted(a.min_counts):
    w(f"   {m:>9}   " + "   ".join(f"{int(QV.kmers_not_found[(QV.scope == n) & (QV.min_count == m)].iloc[0]):>16,}" for n in head))
w("")
w("3. Low runs of the chromosomes (outside masked and excluded stretches, not beside N), by their lowest count,")
w("   and how many hold a site of the pileup")
w("   lowest count   low runs   one k-mer long   k k-mers or more   with a listed site   " + "   ".join(f"one alt {m}%+" for m in a.marked)
  + "   " + "   ".join(f"not ref {m}%+" for m in a.marked))
for _, r in RT.iterrows():
    w(f"   {r.lowest_count:<12} {int(r.low_runs):>10,}   {int(r.one_kmer_long):>14,}   {int(r.k_kmers_or_more):>16,}   {int(r.with_a_listed_site):>8,} ({100 * r.with_a_listed_site / max(1, r.low_runs):4.1f}%)   "
      + "   ".join(f"{int(r[f'with_site_one_alternative_{m}']):>12,}" for m in a.marked) + "   "
      + "   ".join(f"{int(r[f'with_site_not_reference_{m}']):>12,}" for m in a.marked))
for limit in [m for m in a.min_counts if 1 < m < a.low_count]:
    x = R[R.lowest < limit]
    w(f"   lowest count under {limit}: {len(x):,} low runs, {int((x.sites_inside > 0).sum()):,} with a listed site, "
      + ", ".join(f"{int((x.best_one >= m).sum()):,} with a site at {m}% or more (one alternative)" for m in a.marked[:2]))
w("")
w(f"4. The sites of the pileup (chromosomes): are they in a low run, and what does Merfin say")
w(f"   (Merfin was asked about the sites with a share of reads that do not show the reference of {a.merfin_min_share:g}% or more;")
w(f"   lines of Merfin's output that are not a candidate: {unmatched:,}). On the haplotypes, unplaced sequences included,")
w(f"   Merfin was asked about {len(asked):,} sites and would make {len(changed):,} of the changes")
for measure, text in (("one_alternative", "share = reads that show one alternative"), ("not_reference", "share = reads that do not show the reference")):
    for kind in KINDS:
        w(f"   {kind}; {text}")
        w("   band (%)              sites   in a low run   lowest count 0   lowest under 5   Merfin asked   Merfin changes   at normal depth: asked   Merfin changes")
        for b in labels:
            r = ST[(ST.measure == measure) & (ST.kind == kind) & (ST.band_pct == b)].iloc[0]
            if r.sites == 0:
                continue
            in_low = int(r.sites - r.low_run_lowest_not_in_a_low_run)
            under5 = int(sum(r[f"low_run_lowest_{c.replace(' ', '_')}"] for c in run_labels
                             if c == "0" or int(c.split(" to ")[-1]) < 5))
            w(f"   {b:<18} {int(r.sites):>8,}   {in_low:>7,} ({100 * in_low / r.sites:5.1f}%)   {int(r.low_run_lowest_0):>7,} ({100 * r.low_run_lowest_0 / r.sites:5.1f}%)   "
              f"{under5:>7,} ({100 * under5 / r.sites:5.1f}%)   {int(r.merfin_asked):>12,}   "
              f"{int(r.merfin_changes):>7,} ({100 * r.merfin_changes / max(1, r.merfin_asked):5.1f}%)   {int(r.merfin_asked_normal_depth):>22,}   "
              f"{int(r.merfin_changes_normal_depth):>7,} ({100 * r.merfin_changes_normal_depth / max(1, r.merfin_asked_normal_depth):5.1f}%)")
w("")
w("5. Length changes in runs of one base with a share of 50% or more (one alternative), by length of the run in the reference")
w("   run     sites   in a low run   lowest under 5   Merfin changes")
big = LT[~LT.band_pct.isin(labels[:2])]
for n, x in big.groupby("run_length"):
    t = x[["sites", "in_a_low_run", "low_run_lowest_under_5", "merfin_asked", "merfin_changes"]].sum()
    w(f"   {int(n):>3}{'+' if n == CAP else ' '} {int(t.sites):>8,}   {int(t.in_a_low_run):>6,} ({100 * t.in_a_low_run / t.sites:5.1f}%)   "
      f"{int(t.low_run_lowest_under_5):>6,} ({100 * t.low_run_lowest_under_5 / t.sites:5.1f}%)   {int(t.merfin_changes):>6,} ({100 * t.merfin_changes / max(1, t.merfin_asked):5.1f}%)")
w("")
w("6. The same for the sites of normal depth at which the reads show a run one base longer than the reference:")
w("   Merfin changes, of the sites it was asked about, by length of the run and band of share (one alternative).")
w("   Where the answer no longer depends on the share and falls with the length, the k-mers cannot see the change")
one_bands = [b for b in labels if b != labels[0]]
w("   run   " + "   ".join(f"{b:>22}" for b in one_bands))
for n, x in LT.groupby("run_length"):
    if x.one_longer_merfin_asked.sum() < 20:
        continue
    cells = []
    for b in one_bands:
        y = x[x.band_pct == b]
        asked_, changes_ = (int(y.one_longer_merfin_asked.sum()), int(y.one_longer_merfin_changes.sum())) if len(y) else (0, 0)
        cells.append(f"{asked_:>8,} ({100 * changes_ / asked_:5.1f}%)    " if asked_ else f"{'':>22}")
    w(f"   {int(n):>3}{'+' if n == CAP else ' '}  " + "   ".join(cells))
w("")
w("7. Substitutions at which the branches differ cleanly (every branch judges, each agrees or keeps the reference):")
w("   these are two alleles of the tree, not errors of the reference. What Merfin says, by band (one alternative)")
w("   band (%)              asked   Merfin changes")
for b in labels:
    r = ST[(ST.measure == "one_alternative") & (ST.kind == "substitution") & (ST.band_pct == b)].iloc[0]
    if r.clean_differences_asked:
        w(f"   {b:<18} {int(r.clean_differences_asked):>8,}   {int(r.clean_differences_merfin_changes):>7,} ({100 * r.clean_differences_merfin_changes / r.clean_differences_asked:5.1f}%)")
w("")
w("8. Rules for changing the reference, compared. A rule changes a site if at least `one` percent of its reads show one")
w("   alternative and at least `not` percent do not show the reference. `used`: the sites of normal depth at which no branch")
w("   keeps the reference; Merfin and the low runs are counted on those. This compares rules; it does not choose one")
for (one, notref), x in RU.groupby(["one_alternative_at_least_pct", "not_reference_at_least_pct"], sort=False):
    w(f"   one {one:g}%, not {notref:g}%")
    w("      sites of                          sites       used   Merfin changes   in a low run   either")
    for _, r in x.iterrows():
        n = max(1, int(r.normal_depth_no_branch_keeps_reference))
        w(f"      {r.sites_of:<28} {int(r.sites):>10,} {n if r.normal_depth_no_branch_keeps_reference else 0:>10,}   "
          f"{int(r.merfin_changes):>7,} ({100 * r.merfin_changes / n:5.1f}%)   {int(r.in_a_low_run):>7,} ({100 * r.in_a_low_run / n:5.1f}%)   "
          f"{int(r.merfin_changes_or_in_a_low_run):>7,} ({100 * r.merfin_changes_or_in_a_low_run / n:5.1f}%)")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")

# ---------------------------------------------------------------------------------------------- figure
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})
RAMP_LIGHT = "#84b9f3"
KIND_COLOUR = dict(zip(KINDS, [BLUE, ORANGE, AQUA, YELLOW]))
KIND_LABEL = dict(zip(KINDS, ["substitutions", "length changes in runs of one base", "length changes in short repeats", "other insertions and deletions"]))
fig, axes = plt.subplots(2, 3, figsize=(17.5, 8.4))
xmax = int(4 * haploid)
ax = axes[0, 0]
h = H[H["count"] <= xmax]
ax.plot(h["count"], h.kmers, color=BLUE, lw=1.6)
for mult, text in ((1, "one haplotype"), (2, "both haplotypes")):
    ax.axvline(mult * haploid, color=MUTED, lw=0.7, ls=(0, (3, 3)))
    ax.text(mult * haploid, 1.0, f" {text}", transform=ax.get_xaxis_transform(), fontsize=7.5, color=MUTED, va="bottom")
ax.set_yscale("log")
ax.set_xlabel("Count of a k-mer in the reads (all libraries in use)")
ax.set_ylabel("Different k-mers of the reads")
ax.set_title("The k-mers of the reads", fontsize=8.5, color=MUTED, loc="left", pad=14)
ax = axes[0, 1]
chrom = [s for s in per_seq if seq_class.get(s, "").endswith(":chromosome")]
tally = np.zeros(xmax + 1)
for s in chrom:
    tally[0] += per_seq[s][2]
    for c, n in counts[s].items():
        tally[min(c, xmax)] += n
ax.plot(np.arange(xmax), tally[:xmax], color=BLUE, lw=1.6)
ax.axvline(a.low_count, color=ORANGE, lw=0.9, ls=(0, (4, 3)))
ax.text(a.low_count, 1.0, f" low: under {a.low_count}", transform=ax.get_xaxis_transform(), fontsize=7.5, color=MUTED, va="bottom")
ax.set_yscale("log")
ax.set_xlabel("Count in the reads of a k-mer of the reference")
ax.set_ylabel("K-mers of the chromosomes")
ax.set_title("The k-mers of the reference, by how often the reads have them", fontsize=8.5, color=MUTED, loc="left", pad=14)
ax = axes[0, 2]
for (name, level, _), colour in zip([sc for sc in scopes if sc[1] == "haplotype"], (BLUE, ORANGE, AQUA, YELLOW)):
    q = QV[QV.scope == name].sort_values("min_count")
    ax.plot(range(len(q)), q.qv, "-o", ms=5, color=colour, lw=1.6, mec="white", mew=0.6, label=name)
    ax.set_xticks(range(len(q)))
    ax.set_xticklabels([str(m) for m in q.min_count])
ax.set_xlabel("A k-mer counts as found if the reads have it at least this many times")
ax.set_ylabel("Quality value (QV)")
ax.set_title("Quality value of each haplotype (Merqury's is at 1)", fontsize=8.5, color=MUTED, loc="left", pad=14)
ax.legend(fontsize=8, loc="upper right")
shown = [b for b in labels[1:]]
for ax, column, title in ((axes[1, 0], "low", "Sites that lie in a low run with a lowest count under 5"), (axes[1, 1], "merfin", "Sites of normal depth that Merfin would change")):
    for kind, marker in zip(KINDS, "osD^"):
        ys = []
        for b in shown:
            r = ST[(ST.measure == "one_alternative") & (ST.kind == kind) & (ST.band_pct == b)].iloc[0]
            if column == "low":
                num = sum(r[f"low_run_lowest_{c.replace(' ', '_')}"] for c in run_labels if c == "0" or int(c.split(" to ")[-1]) < 5)
                den = r.sites
            else:
                num, den = r.merfin_changes_normal_depth, r.merfin_asked_normal_depth
            ys.append(100 * num / den if den >= 20 else np.nan)
        ax.plot(range(len(shown)), ys, "-", marker=marker, ms=5, color=KIND_COLOUR[kind], lw=1.5, mec="white", mew=0.6, label=KIND_LABEL[kind])
    ax.set_xticks(range(len(shown)))
    ax.set_xticklabels([b.replace(" to under ", "–") for b in shown])
    ax.set_ylim(0, 102)
    ax.set_xlabel("Share of the reads that show one alternative (%)")
    ax.set_ylabel("Sites of the band (%)")
    ax.set_title(title + " (bands with 20 sites or more)", fontsize=8.5, color=MUTED, loc="left")
axes[1, 0].legend(fontsize=8, loc="upper center", bbox_to_anchor=(1.1, -0.18), ncol=4)
ax = axes[1, 2]
groups = [("50 to under 90%", [b for b in labels if b.startswith("50 ")], RAMP_LIGHT), ("90% or more", labels[labels.index([b for b in labels if b.startswith("50 ")][0]) + 1:], BLUE)]
for name, bs, colour in groups:
    g = LT[LT.band_pct.isin(bs)].groupby("run_length")[["one_longer_merfin_asked", "one_longer_merfin_changes"]].sum()
    g = g[g.one_longer_merfin_asked >= 20]
    ax.plot(g.index, 100 * g.one_longer_merfin_changes / g.one_longer_merfin_asked, "-o", ms=5, color=colour, lw=1.6, mec="white", mew=0.6,
            label=f"share of the reads {name}")
ax.set_ylim(0, 102)
ax.set_xlabel("Length of the run in the reference (bases)")
ax.set_ylabel("Sites that Merfin would change (%)")
ax.set_title("Runs where the reads show one base more (normal depth; 20 sites or more)", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8, loc="lower left")
for ax in axes.flat:
    ax.grid(axis="y", color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)
fig.suptitle("K-mers of the reads against the reference", fontsize=10.5, color=INK, x=0.02, ha="left", y=0.98)
fig.subplots_adjust(left=0.05, right=0.985, top=0.9, bottom=0.13, wspace=0.2, hspace=0.36)
fig.savefig(a.figure)
