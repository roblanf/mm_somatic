#!/usr/bin/env python
"""The rule of the correction, applied again: what the reads of the third mapping show at the
changes that were made, and which sites would be changed now.

Run by stage_01_genome/Snakefile (rule rec_compare). The reads were mapped to the corrected
reference and piled up as for the correction (same reads counted, same options), and
scripts/correction_sites.py applied the same rule to that pileup. Nothing here names a sequence
or a position.

INPUT
  --changes       one row per change with its place in the new reference (correction_check.py):
                  new_start is the base before an inserted or deleted piece (1-based), or the
                  base before a substituted base
  --sites-before  the site table of the correction (old reference): the kind of every change
  --sites-after   the site table of the same rule on the third mapping (new reference)
  --shares        every listed position of the new pileup that is the place of a change:
                  sequence, position, 1 for an insertion or deletion record, read counts per allele

THE WORDS
  place of a change   for an insertion or deletion, the base before it; for a substitution, the base
  not listed          the pileup lists a position if at least --list-min-reads reads, and at least
                      the share --list-min-share of the reads, do not show the reference. A change
                      whose place is not listed has fewer than that
  share               reads that do not show the reference / all reads counted, at the place, in the
                      record of the same type (substitution, or insertion and deletion)
"""
import argparse
import bisect
import gzip
from collections import Counter, defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--changes", required=True)
ap.add_argument("--sites-before", required=True)
ap.add_argument("--sites-after", required=True)
ap.add_argument("--shares", required=True)
ap.add_argument("--list-min-reads", type=int, required=True)
ap.add_argument("--list-min-share", type=float, required=True)
ap.add_argument("--min-not-reference", type=float, required=True)
ap.add_argument("--beside-bp", type=int, required=True)
ap.add_argument("--run-classes", type=int, nargs="+", required=True, help="first length of each class of run after the first")
ap.add_argument("--table", required=True)
ap.add_argument("--passing", required=True)
ap.add_argument("--at-changes", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()


def rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        for line in f:
            yield dict(zip(h, line.rstrip("\n").split("\t")))


def run_class(n):
    edges = a.run_classes
    if n < edges[0]:
        return f"run of one base, under {edges[0]} bases"
    for lo, hi in zip(edges, edges[1:]):
        if lo <= n < hi:
            return f"run of {lo} bases" if hi - lo == 1 else f"run of {lo} to {hi - 1} bases"
    return f"run of {edges[-1]} bases or more"


before = {}
for r in rows(a.sites_before):
    if r["outcome"] == "passes":
        k = r["kind"]
        before[(r["seq"], int(r["pos"]))] = (run_class(int(r["copies_in_reference"])) if k == "run of one base" else k, r["part"])

shares = {}
for line in open(a.shares):
    seq, pos, indel, ad = line.rstrip("\n").split("\t")
    ad = [int(x) for x in ad.split(",")]
    shares[(seq, int(pos), indel == "1")] = (sum(ad) - ad[0], sum(ad))

after = defaultdict(list)
for r in rows(a.sites_after):
    after[(r["seq"], int(r["pos"]))].append(r)

BINS = ["not listed", f"listed, under 10%", "10% to under 50%", f"50% to under {a.min_not_reference:g}%", f"{a.min_not_reference:g}% or more"]
table = defaultdict(Counter)
places = defaultdict(list)             # seq -> sorted places of changes, for 'beside a change'
kinds_order = []
with open(a.at_changes, "w") as out:
    out.write("seq\tpos_old\tref\talt\tplace_new\tkind\tpart\treads_not_reference\treads\tshare_pct\tclass\toutcome_of_the_rule_now\n")
    for r in rows(a.changes):
        indel = len(r["ref"]) != len(r["alt"])
        place = int(r["new_start"]) + (0 if indel else 1)
        kind, part = before.get((r["seq"], int(r["pos"])), ("not in the site table at this position", "?"))
        if kind not in kinds_order:
            kinds_order.append(kind)
        places[r["seq"]].append(place)
        nr, n = shares.get((r["seq"], place, indel), (0, 0))
        pct = 100 * nr / n if n else 0.0
        if n == 0:
            cls = BINS[0]
        elif pct < 10:
            cls = BINS[1]
        elif pct < 50:
            cls = BINS[2]
        elif pct < a.min_not_reference:
            cls = BINS[3]
        else:
            cls = BINS[4]
        now = [s["outcome"] for s in after.get((r["seq"], place), []) if (s["type"] == "substitution") != indel]
        outcome = "; ".join(now) if now else ""
        table[kind]["changes"] += 1
        table[kind][cls] += 1
        table[kind]["passes the rule again"] += "passes" in now
        out.write("\t".join(map(str, [r["seq"], r["pos"], r["ref"], r["alt"], place, kind, part, nr, n, f"{pct:.1f}" if n else "", cls, outcome])) + "\n")

cols = ["changes"] + BINS + ["passes the rule again"]
with open(a.table, "w") as out:
    out.write("kind\t" + "\t".join(cols) + "\n")
    def first_number(k):
        digits = [int(w) for w in k.replace(",", "").split() if w.isdigit()]
        return (digits[0], "under" not in k) if digits else (0, True)
    order = ([k for k in kinds_order if k == "substitution"]
             + sorted([k for k in kinds_order if k.startswith("run")], key=lambda k: (first_number(k)[1], first_number(k)[0]))
             + sorted(k for k in kinds_order if k != "substitution" and not k.startswith("run")))
    tot = Counter()
    for k in order:
        out.write(k + "\t" + "\t".join(str(table[k][c]) for c in cols) + "\n")
        tot.update(table[k])
    out.write("all\t" + "\t".join(str(tot[c]) for c in cols) + "\n")

for v in places.values():
    v.sort()
where = Counter()
with open(a.passing, "w") as out:
    out.write("part\tseq\tpos\tkind\ttype\tcopies_in_reference\tref\talt\treads\tnot_reference_pct\tone_alternative_pct\trelative_depth\twhere\n")
    for (seq, pos), ss in sorted(after.items()):
        for s in ss:
            if s["outcome"] != "passes":
                continue
            v = places.get(seq, [])
            j = bisect.bisect_left(v, pos)
            d = min([abs(v[i] - pos) for i in (j - 1, j) if 0 <= i < len(v)], default=None)
            w = "at a change" if d == 0 else (f"within {a.beside_bp} bases of a change" if d is not None and d <= a.beside_bp else "elsewhere")
            where[(s["part"], s["kind"], w)] += 1
            out.write("\t".join([s["part"], seq, str(pos), s["kind"], s["type"], s["copies_in_reference"], s["ref"], s["alt"], s["reads"],
                                 s["not_reference_pct"], s["one_alternative_pct"], s["relative_depth"], w]) + "\n")

L = ["The rule of the correction, applied again to the third mapping", "=" * 62, "",
     f"Changes made: {tot['changes']:,}. What the reads of the third mapping show at the place of each "
     f"(a place is listed from {a.list_min_reads} reads and {a.list_min_share:.0%} of the reads that do not show the reference):"]
for c in BINS:
    L.append(f"   {c:<28} {tot[c]:>8,}  ({100 * tot[c] / tot['changes']:.2f}%)")
L += [f"   pass the rule again          {tot['passes the rule again']:>8,}", "",
      f"Sites that pass the rule on the third mapping (they would be changed by a second correction): {sum(where.values()):,}"]
for (part, kind, w), n in sorted(where.items()):
    L.append(f"   {part:<11} {kind:<18} {w:<32} {n:>7,}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
