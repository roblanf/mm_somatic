#!/usr/bin/env python3
"""The candidate sites for Merfin, as a VCF file.

Merfin takes a list of possible changes to a sequence and says, from the k-mers of the reads,
which of them make the sequence fit the reads better. This script writes that list from the table
of sites (scripts/disagreement_sites.py): every listed site on the haplotypes at which at least
--min-share percent of the reads do not show the reference, with the site's alternative (the
allele that most of the disagreeing reads show). Every line gets the genotype 1/1, which is how
Merfin is told "consider this change"; it is not a call.

The ID of a line is sequence:position:reference:alternative, which is how the answer of Merfin is
joined back to the table of sites.
"""
import argparse
import gzip

ap = argparse.ArgumentParser()
ap.add_argument("--sites", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--min-share", type=float, required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

wanted = set()
for line in open(a.sequence_classes):
    seq, cls = line.rstrip("\n").split("\t")[:2]
    if cls.split(":")[0] in a.haplotypes:
        wanted.add(seq)
order, length = {}, {}
for i, line in enumerate(open(a.fai)):
    f = line.split("\t")
    order[f[0]], length[f[0]] = i, int(f[1])

rows = []
with gzip.open(a.sites, "rt") as fh:
    head = fh.readline().rstrip("\n").split("\t")
    c = {name: i for i, name in enumerate(head)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[c["seq"]] not in wanted or float(f[c["not_reference_pct"]]) < a.min_share:
            continue
        ref, alt = f[c["ref"]], f[c["alt"]]
        if not alt or alt == ref or set(ref + alt) - set("ACGT"):
            continue
        rows.append((order[f[c["seq"]]], int(f[c["pos"]]), f[c["seq"]], ref, alt))
rows.sort()

with open(a.out, "w") as out:
    out.write("##fileformat=VCFv4.2\n")
    for seq in sorted(wanted, key=order.get):
        out.write(f"##contig=<ID={seq},length={length[seq]}>\n")
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tcandidate\n")
    for _, pos, seq, ref, alt in rows:
        out.write(f"{seq}\t{pos}\t{seq}:{pos}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t1/1\n")
print(f"{len(rows):,} candidates")
