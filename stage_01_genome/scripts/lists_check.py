#!/usr/bin/env python
"""The moved lists against the two references themselves.

Run by stage_01_genome/Snakefile (rule lists_check) on the output of `bedtools nuc` for each
list before the move (on the old reference) and after it (on the new one), row by row in the
same order. Two conditions, and the script stops the workflow if either fails:
  1  every stretch has as many bases that are N after the move as before it;
  2  a masked stretch is N at every base of the new reference.
Nothing here names a sequence or a position.
"""
import argparse
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--list", action="append", required=True, metavar="NAME=OLD_NUC,NEW_NUC")
ap.add_argument("--all-n", action="append", default=[], help="a list whose stretches must be N at every base")
ap.add_argument("--out", required=True)
a = ap.parse_args()


def nuc(path):
    """(number of N, length) of every row of a `bedtools nuc` table."""
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    h = rows[0]
    n, length = next(i for i, c in enumerate(h) if c.endswith("num_N")), next(i for i, c in enumerate(h) if c.endswith("seq_len"))
    return [(int(r[n]), int(r[length])) for r in rows[1:]]


L, failed = [], False
for x in a.list:
    name, paths = x.split("=", 1)
    old, new = (nuc(p) for p in paths.split(","))
    if len(old) != len(new):
        sys.exit(f"{name}: {len(old)} stretches before the move and {len(new)} after")
    differ = sum(o[0] != n[0] for o, n in zip(old, new))
    not_all = sum(n[0] != n[1] for n in new)
    L.append(f"{name}: {len(new):,} stretches; {sum(o[1] for o in old):,} bp before the move, {sum(n[1] for n in new):,} bp after; "
             f"bases that are N: {sum(o[0] for o in old):,} before, {sum(n[0] for n in new):,} after; "
             f"stretches whose number of N differs: {differ}"
             + (f"; stretches that are not N at every base: {not_all:,}" if name in a.all_n else ""))
    failed |= differ > 0 or (name in a.all_n and not_all > 0)
open(a.out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
if failed:
    sys.exit("a check failed")
