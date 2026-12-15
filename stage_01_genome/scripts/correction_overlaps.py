#!/usr/bin/env python3
"""The changes that touch the same bases of the reference as another change are taken out: of
such a group none is made. Run by stage_01_genome/Snakefile (rule cor_changes).

Input (standard input): a VCF file of the sites that pass the rule, each in its shortest form
(bcftools norm) and sorted. A record covers the bases of the reference from its position to the
end of its reference allele: for an insertion or deletion that is the base before it and the
bases that are deleted.

Two changes touch the same bases if the bases that their records cover overlap. That includes a
substitution at the base before an insertion or deletion: the two records are at one position.

This is what bcftools consensus needs: of two records that overlap it makes the first and
leaves the second out with a warning (and which of two records at one position comes first
depends on how their alleles sort). Rule cor_apply stops if bcftools consensus leaves any
change out, so this script and bcftools consensus must agree. (The plugin
`bcftools +remove-overlaps` was tried first; it does not mark an overlap at the last base of a
deletion, or two records at one position.)

  --table   output: the changes that are taken out, with the change that each one touches
Standard output: the VCF file without them.
"""
import argparse
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--table", required=True)
a = ap.parse_args()

header, records = [], []
for line in sys.stdin:
    if line.startswith("#"):
        header.append(line)
        continue
    f = line.split("\t", 8)
    records.append((f[0], int(f[1]), int(f[1]) + len(f[3]) - 1, len(f[3]) == len(f[4]), line))


def overlap(x, y):
    """x is before y, or at the same position."""
    return x[0] == y[0] and y[1] <= x[2]


touches = {}
active = []                                           # earlier records that may still reach the next one
for j, y in enumerate(records):
    if j and (y[0], y[1]) < (records[j - 1][0], records[j - 1][1]) and y[0] == records[j - 1][0]:
        sys.exit("the VCF file is not sorted")
    active = [i for i in active if records[i][0] == y[0] and records[i][2] >= y[1]]
    for i in active:
        if overlap(records[i], y):
            touches.setdefault(i, j)
            touches.setdefault(j, i)
    active.append(j)

with open(a.table, "w") as table:
    table.write("seq\tpos\tref\talt\ttouches_the_change_at\tinfo\n")
    sys.stdout.write("".join(header))
    for j, y in enumerate(records):
        if j in touches:
            f = y[4].rstrip("\n").split("\t")
            table.write(f"{f[0]}\t{f[1]}\t{f[3]}\t{f[4]}\t{records[touches[j]][1]}\t{f[7]}\n")
        else:
            sys.stdout.write(y[4])
