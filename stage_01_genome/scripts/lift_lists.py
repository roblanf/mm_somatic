#!/usr/bin/env python
"""Lists of stretches, moved from the positions of one reference to those of another.

Run by stage_01_genome/Snakefile (rules lists_ends, lists_join). The moving itself is done by
liftOver (UCSC) with the chain file of the correction, between the two steps of this script.
Nothing here names a sequence or a position.

THE RULE
  A stretch is moved by its first and its last base. liftOver moves a piece only if all of its
  bases are in the new reference (-minMatch=1), so a stretch with a deleted base inside would
  not move whole. If the first base itself was deleted, the next base inward is taken, and so
  on for at most --tries bases; the same from the last base inward. The new stretch runs from
  the new position of the first base that moved to the new position of the last base that moved.

  ends   writes those single bases as a BED file for liftOver. The name of each holds the list,
         the row, the field, the side (s = first base, e = last base) and the step inward.
  join   reads what liftOver moved, puts the stretches together again and writes every list in
         its own format with the new positions. Tables with a header keep their columns and get
         the old positions in two columns at the end. It stops if an end did not move within
         --tries bases, if a stretch changes sequence, or if a moved stretch is empty.

THE CHECK (join, with --vcf)
  The new position of every end is worked out a second time, without liftOver, from the list of
  changes: the old position plus the bases inserted minus the bases deleted before it on its
  sequence. The two must agree for every end. The script stops if they do not.

Positions are those of BED: the first base of a sequence is 0, and the end is not part of the
stretch. A column that names a stretch as <sequence>:<start>-<end> (--region-column) uses the
same convention and is moved in the same way.
"""
import argparse
import bisect
import gzip
import sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("step", choices=["ends", "join"])
ap.add_argument("--list", action="append", required=True, metavar="NAME=PATH",
                help="a list of stretches: BED without a header, or a table with the columns seq, start, end")
ap.add_argument("--region-column", action="append", default=[], metavar="NAME:COLUMN",
                help="a column of that list that holds a stretch as <sequence>:<start>-<end>")
ap.add_argument("--tries", type=int, required=True, help="how many bases inward an end may step")
ap.add_argument("--ends", help="ends: the BED file for liftOver")
ap.add_argument("--lifted", help="join: what liftOver moved")
ap.add_argument("--out", action="append", default=[], metavar="NAME=PATH", help="join: where each list goes")
ap.add_argument("--mask", help="join: one BED file of the lists named by --mask-list, sorted")
ap.add_argument("--mask-list", action="append", default=[], metavar="NAME=LABEL")
ap.add_argument("--fai", help="join: index of the new reference (order and length of the sequences)")
ap.add_argument("--vcf", help="join: the changes, for the check")
ap.add_argument("--moves", help="join: one row per stretch, old and new positions")
ap.add_argument("--summary", help="join")
ap.add_argument("--label-old", default="old")
ap.add_argument("--label-new", default="new")
a = ap.parse_args()

LISTS = dict(x.split("=", 1) for x in a.list)
REGION_COLUMNS = defaultdict(list)
for x in a.region_column:
    n, c = x.split(":", 1)
    REGION_COLUMNS[n].append(c)


def read_list(path):
    """Header (or None), rows, and the indices of seq, start and end."""
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    if rows and not rows[0][1].lstrip("-").isdigit():
        header = rows[0]
        rows = rows[1:]
        cols = [header.index(c) for c in ("seq", "start", "end")]
    else:
        header, cols = None, [0, 1, 2]
    return header, rows, cols


def stretches(name):
    """Every stretch of a list: (row, field, seq, start, end). field is '' for the row's own
    stretch and the column name for a stretch held in a region column."""
    header, rows, (cs, cb, ce) = read_list(LISTS[name])
    for i, r in enumerate(rows):
        yield i, "", r[cs], int(r[cb]), int(r[ce])
        for c in REGION_COLUMNS.get(name, []):
            v = r[header.index(c)]
            if v:
                seq, span = v.rsplit(":", 1)
                b, e = span.split("-")
                yield i, c, seq, int(b), int(e)


if a.step == "ends":
    n = 0
    with open(a.ends, "w") as out:
        for name in LISTS:
            for i, field, seq, b, e in stretches(name):
                if e <= b:
                    sys.exit(f"{name} row {i + 1}: empty stretch {seq}:{b}-{e}")
                for k in range(min(a.tries, e - b)):
                    out.write(f"{seq}\t{b + k}\t{b + k + 1}\t{name}|{i}|{field}|s|{k}\n")
                    out.write(f"{seq}\t{e - 1 - k}\t{e - k}\t{name}|{i}|{field}|e|{k}\n")
                n += 1
    print(f"{n:,} stretches of {len(LISTS)} lists; up to {a.tries} bases from each end written to {a.ends}")
    sys.exit(0)

# ------------------------------------------------------------------------------------------ join
lifted = defaultdict(dict)                    # (name, row, field) -> {(side, step): (seq, start, end)}
for line in open(a.lifted):
    seq, b, e, tag = line.rstrip("\n").split("\t")[:4]
    name, i, field, side, k = tag.split("|")
    lifted[(name, int(i), field)][(side, int(k))] = (seq, int(b), int(e))

# the changes, for the second working out of every position
deltas = defaultdict(lambda: ([], [], []))    # seq -> (anchor positions, running sum of length changes, deleted spans)
if a.vcf:
    per = defaultdict(list)
    op = gzip.open if a.vcf.endswith(".gz") else open
    with op(a.vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 5)
            per[c[0]].append((int(c[1]), len(c[3]), len(c[4])))
    for seq, ch in per.items():
        ch.sort()
        pos, cum, dels, s = [], [], [], 0
        for p, lr, la in ch:                  # p is 1-based: the base at 0-based p-1 stays, the change follows it
            s += la - lr
            pos.append(p)                     # every 0-based position >= p lies after the change
            cum.append(s)
            if lr > la:
                dels.append((p + la - 1, p + lr - 1))      # 0-based, half-open: the deleted bases
        deltas[seq] = (pos, cum, dels)


def by_changes(seq, p):
    """New 0-based position of old 0-based position p, or None if p was deleted."""
    pos, cum, dels = deltas[seq]
    d = bisect.bisect_right(dels, (p, float("inf"))) - 1      # the last deletion that starts at or before p
    if d >= 0 and dels[d][0] <= p < dels[d][1]:
        return None
    j = bisect.bisect_right(pos, p)
    return p + (cum[j - 1] if j else 0)


moves, new = [], {}
stepped = checked = 0
for name in LISTS:
    for i, field, seq, b, e in stretches(name):
        got = lifted.get((name, i, field), {})
        s = next(((k, got[("s", k)]) for k in range(a.tries) if ("s", k) in got), None)
        t = next(((k, got[("e", k)]) for k in range(a.tries) if ("e", k) in got), None)
        if s is None or t is None:
            sys.exit(f"{name} row {i + 1} {field}: {seq}:{b}-{e} has an end that did not move within {a.tries} bases")
        (ks, (qs, nb, _)), (ke, (qe, _, ne)) = s, t
        if qs != seq or qe != seq:
            sys.exit(f"{name} row {i + 1} {field}: {seq}:{b}-{e} moved to another sequence ({qs}, {qe})")
        if ne <= nb:
            sys.exit(f"{name} row {i + 1} {field}: {seq}:{b}-{e} is empty after the move ({nb}-{ne})")
        stepped += (ks > 0) + (ke > 0)
        if a.vcf:
            want_b, want_e = by_changes(seq, b + ks), by_changes(seq, e - 1 - ke)
            if want_b != nb or want_e is None or want_e + 1 != ne:
                sys.exit(f"{name} row {i + 1} {field}: liftOver gives {seq}:{nb}-{ne}, the list of changes gives "
                         f"{want_b}-{None if want_e is None else want_e + 1}")
            checked += 2
        new[(name, i, field)] = (nb, ne)
        moves.append((name, i + 1, field or "stretch", seq, b, e, nb, ne, e - b, ne - nb, nb - b, ne - e, ks, ke))

outs = dict(x.split("=", 1) for x in a.out)
for name, path in outs.items():
    header, rows, (cs, cb, ce) = read_list(LISTS[name])
    with open(path, "w") as out:
        if header:
            out.write("\t".join(header + [f"start_{a.label_old}", f"end_{a.label_old}"]) + "\n")
        for i, r in enumerate(rows):
            r = list(r)
            ob, oe = r[cb], r[ce]
            nb, ne = new[(name, i, "")]
            r[cb], r[ce] = str(nb), str(ne)
            if header:
                if "length_bp" in header:
                    r[header.index("length_bp")] = str(ne - nb)
                for c in REGION_COLUMNS.get(name, []):
                    j = header.index(c)
                    if r[j]:
                        rb, re_ = new[(name, i, c)]
                        r[j] = f"{r[j].rsplit(':', 1)[0]}:{rb}-{re_}"
                r += [ob, oe]
            out.write("\t".join(r) + "\n")

order = {l.split("\t")[0]: (n, int(l.split("\t")[1])) for n, l in enumerate(open(a.fai))} if a.fai else {}
for m in moves:
    if order and m[7] > order[m[3]][1]:
        sys.exit(f"{m[0]} row {m[1]}: {m[3]}:{m[6]}-{m[7]} ends after the end of its sequence")

if a.moves:
    with open(a.moves, "w") as out:
        out.write("\t".join(["list", "row", "what", "seq", f"start_{a.label_old}", f"end_{a.label_old}", f"start_{a.label_new}",
                             f"end_{a.label_new}", f"length_{a.label_old}", f"length_{a.label_new}", "start_moved_by", "end_moved_by",
                             "start_stepped_in", "end_stepped_in"]) + "\n")
        for m in moves:
            out.write("\t".join(map(str, m)) + "\n")


def merged_bp(iv):
    total, cur = 0, None
    for seq, b, e in sorted(iv):
        if cur and cur[0] == seq and b <= cur[2]:
            cur[2] = max(cur[2], e)
        else:
            if cur:
                total += cur[2] - cur[1]
            cur = [seq, b, e]
    return total + (cur[2] - cur[1] if cur else 0)


L = [f"Lists of stretches moved from the positions of {a.label_old} to those of {a.label_new}", "=" * 72, ""]
for name in LISTS:
    mm = [m for m in moves if m[0] == name and m[2] == "stretch"]
    L.append(f"{name}: {len(mm):,} stretches; {sum(m[8] for m in mm):,} bp before, {sum(m[9] for m in mm):,} bp after; "
             f"merged {merged_bp([(m[3], m[4], m[5]) for m in mm]):,} bp before, {merged_bp([(m[3], m[6], m[7]) for m in mm]):,} bp after; "
             f"{sum(m[8] != m[9] for m in mm):,} changed in length (by {min((m[9] - m[8] for m in mm), default=0):+,} to "
             f"{max((m[9] - m[8] for m in mm), default=0):+,} bp); starts moved by {min((m[10] for m in mm), default=0):+,} to "
             f"{max((m[10] for m in mm), default=0):+,} bp")
L += ["", f"Ends that had to step inward because the base was deleted: {stepped:,}",
      f"Ends whose new position was worked out a second time from the list of changes, and agrees: {checked:,} of {2 * len(moves):,}"]

if a.mask:
    labels = dict(x.split("=", 1) for x in a.mask_list)
    rows = []
    for name, label in labels.items():
        header, lrows, (cs, cb, ce) = read_list(LISTS[name])
        for i, r in enumerate(lrows):
            nb, ne = new[(name, i, "")]
            what = r[3] if header is None and len(r) > 3 else ""
            rows.append((order[r[cs]][0] if order else 0, r[cs], nb, ne, f"{label}:{what}" if what else label))
    rows.sort()
    with open(a.mask, "w") as out:
        for _, seq, b, e, what in rows:
            out.write(f"{seq}\t{b}\t{e}\t{what}\n")
    L += ["", f"The mask ({a.mask.rsplit('/', 1)[-1]}): {len(rows):,} stretches, {merged_bp([(r[1], r[2], r[3]) for r in rows]):,} bp when overlaps are merged"]
    for name, label in labels.items():
        mm = [r for r in rows if r[4].split(":")[0] == label]
        L.append(f"   {label}: {len(mm):,} stretches, {merged_bp([(r[1], r[2], r[3]) for r in mm]):,} bp merged")

if a.summary:
    open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
