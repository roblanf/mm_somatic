#!/usr/bin/env python
"""Two rounds of mapping: tables of stretches, compared by the bases that they share.

Run by stage_01_genome/Snakefile (rule mapping_corrected_runs_overlap). The tables of the
earlier round have been moved to the positions of the later one (scripts/lift_lists.py). The
windows that the runs are made of start at multiples of the window length in each reference, so
after the move the two grids no longer coincide and the same run can differ by up to a window at
each end. Rows are therefore not matched by position: for every table, and within the groups
named by --group (for example branch and class of depth), the script gives the bases in the
stretches of each round, the bases in both, and every stretch of which less than --share of the
bases lie in a stretch of the other round. Nothing here names a sequence or a position.

For each stretch listed that way it also gives the pooled relative depth of the same bases in
both rounds (--windows-before, --windows-after: the window tables of the depth checks). That
is the mean of the windows that the stretch lies in, weighted by the bases shared, so it is
approximate at the two ends of a stretch. The windows of the earlier round are in its own
positions. A stretch of the earlier round carries them in the columns that the move added. For
a stretch of the later round they are worked out backwards from the list of changes (--vcf).
"""
import argparse
import bisect
import gzip
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--table", action="append", required=True, metavar="NAME=BEFORE,AFTER[:GROUP,GROUP]")
ap.add_argument("--share", type=float, required=True)
ap.add_argument("--label-before", required=True)
ap.add_argument("--label-after", required=True)
ap.add_argument("--windows-before", help="window table of the earlier round, in its own positions")
ap.add_argument("--windows-after", help="window table of the later round")
ap.add_argument("--vcf", help="the changes between the two references, in positions of the earlier one")
ap.add_argument("--out", required=True)
a = ap.parse_args()
DEPTH = bool(a.windows_before and a.windows_after and a.vcf)


def read(path, groups):
    """Stretches by group: (seq, start, end, start and end in the earlier reference if the table has them)."""
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    h = rows[0]
    old = [h.index(c) for c in (f"start_{a.label_before}", f"end_{a.label_before}") if c in h]
    out = defaultdict(list)
    for r in rows[1:]:
        before = (int(r[old[0]]), int(r[old[1]])) if len(old) == 2 else None
        out[tuple(r[h.index(g)] for g in groups)].append((r[h.index("seq")], int(r[h.index("start")]), int(r[h.index("end")]), before))
    return out


def windows(path):
    w = defaultdict(list)
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        i, j, k, d = (h.index(c) for c in ("seq", "start", "end", "relative_depth"))
        for line in f:
            c = line.rstrip("\n").split("\t")
            try:
                w[c[i]].append((int(c[j]), int(c[k]), float(c[d])))
            except ValueError:
                pass                                    # a window without a depth
    return w


def mean_depth(w, seq, s, e):
    tot = n = 0
    for x, y, v in w.get(seq, []):
        o = min(y, e) - max(x, s)
        if o > 0:
            tot += v * o
            n += o
    return f"{tot / n:.2f}" if n else "not measured"


if DEPTH:
    w_before, w_after = windows(a.windows_before), windows(a.windows_after)
    shift = defaultdict(lambda: ([], []))               # per sequence: new position from which a shift holds, and the shift
    per = defaultdict(list)
    with gzip.open(a.vcf, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                c = line.split("\t", 5)
                per[c[0]].append((int(c[1]), len(c[4]) - len(c[3])))
    for seq, ch in per.items():
        s = 0
        for p, d in sorted(ch):
            s += d
            shift[seq][0].append(p + s)                 # 0-based new position of the first base behind the change
            shift[seq][1].append(s)


def to_before(seq, q):
    """Position in the earlier reference of position q of the later one (the nearest, inside an inserted base)."""
    at, by = shift[seq]
    j = bisect.bisect_right(at, q)
    return q - (by[j - 1] if j else 0)


def shared(x, others):
    """Bases of stretch x that lie in a stretch of others (others do not overlap one another)."""
    return sum(max(0, min(x[2], o[2]) - max(x[1], o[1])) for o in others if o[0] == x[0])


L = [f"Stretches of the mapping checks: {a.label_after} against {a.label_before} (moved to the positions of {a.label_after})", "=" * 90, ""]
for spec in a.table:
    name, rest = spec.split("=", 1)
    paths, _, g = rest.partition(":")
    groups = [x for x in g.split(",") if x]
    pb, pa = paths.split(",")
    b, t = read(pb, groups), read(pa, groups)
    nb, na = sum(map(len, b.values())), sum(map(len, t.values()))
    bpb = sum(x[2] - x[1] for v in b.values() for x in v)
    bpa = sum(x[2] - x[1] for v in t.values() for x in v)
    both = sum(shared(x, t.get(k, [])) for k, v in b.items() for x in v)
    L.append(f"{name}: {nb:,} stretches and {bpb:,} bp in {a.label_before}; {na:,} stretches and {bpa:,} bp in {a.label_after}; "
             f"{both:,} bp in both" + (f"   (compared within: {', '.join(groups)})" if groups else ""))
    for label, one, other in ((a.label_before, b, t), (a.label_after, t, b)):
        odd = [(k, x, shared(x, other.get(k, []))) for k, v in sorted(one.items()) for x in v]
        odd = [(k, x, s) for k, x, s in odd if s < a.share * (x[2] - x[1])]
        L.append(f"   stretches of {label} with less than {a.share:.0%} of their bases in a stretch of the other round: {len(odd):,}")
        for k, x, s in odd:
            depth = ""
            if DEPTH:
                sb, eb = x[3] if x[3] else (to_before(x[0], x[1]), to_before(x[0], x[2]))
                depth = (f"; pooled relative depth of these bases: {mean_depth(w_before, x[0], sb, eb)} in {a.label_before}, "
                         f"{mean_depth(w_after, x[0], x[1], x[2])} in {a.label_after}")
            L.append(f"      {' '.join(k)} {x[0]}:{x[1]:,}-{x[2]:,} ({x[2] - x[1]:,} bp; {s:,} bp shared{depth})".replace("  ", " "))
    L.append("")
open(a.out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
