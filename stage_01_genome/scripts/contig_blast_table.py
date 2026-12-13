#!/usr/bin/env python
"""Write the table of README.md that lists every contig outside the chromosomes with its BLAST result.

Run by stage_01_genome/Snakefile (rule contig_blast_table). Reads the contig tables written by
unplaced_blast_summary.py (one row per contig; the columns are described there) and writes one
Markdown table, sorted by set and then by length. The set of a contig is its haplotype file (dec or
vir) for an unplaced contig, and its group in unassigned_contigs.tsv for an unassigned one.

Columns of the Markdown table:
  Windows            number of windows that the contig was cut into
  Plant              windows with at least one alignment to a plant
  Second search      windows that only the second, more sensitive search found
  No match           windows without any alignment in either search
  In chromosomes (%) for those windows: the share of their sampled 21-mers that occur in the
                     chromosomes of the assembly; the lowest value among the contig's windows
  Matched (%)        bases of the contig covered by an alignment
  Best match         organism of the best subject in most windows, with the number of those windows
  Identity (%)       identity to the best subject, median of the contig's windows
  Chloroplast (%), Mitochondrion (%), rRNA (%)
                     bases covered by an alignment to such sequence (rough: from the titles of the subjects)
"""
import argparse

import pandas as pd

ORDER = ["dec", "vir", "copy", "copy_lower_quality", "rdna", "telomere", "other_organism"]

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True, nargs="+", help="contig tables of unplaced_blast_summary.py")
ap.add_argument("--out", required=True)
a = ap.parse_args()

rows = []
for path in a.tables:
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    second = [c for c in t.columns if c.startswith("windows_") and c not in
              ("windows_megablast", "windows_plant", "windows_no_match")]
    if len(second) > 1:
        raise SystemExit(f"{path}: expected the windows of one second search at most, found {second}")
    for r in t.to_dict("records"):
        r["set"] = r.get("group") or r["haplotype"]
        r["second"] = r[second[0]] if second else ""              # empty: there was no second search
        rows.append(r)
T = pd.DataFrame(rows)
unknown = set(T.set) - set(ORDER)
if unknown:
    raise SystemExit(f"unknown set: {sorted(unknown)}")
T["length_bp"] = T.length_bp.astype(int)
T["rank"] = T.set.map(ORDER.index)
T = T.sort_values(["rank", "length_bp", "contig"], ascending=[True, False, True])

L = ["| Contig | Set | Length (bp) | GC (%) | Windows | Plant | Second search | No match | In chromosomes (%) | Matched (%) | "
     "Best match | Identity (%) | Chloroplast (%) | Mitochondrion (%) | rRNA (%) |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for r in T.itertuples():
    best = r.best_organisms.split("; ")[0]                       # "<organism> <windows>", the most common one
    if best:
        name, n = best.rsplit(" ", 1)
        best = f"*{name}* ({n})"
    L.append(f"| `{r.contig}` | {r.set} | {r.length_bp:,} | {float(r.gc_pct):.1f} | {r.windows} | {r.windows_plant} | "
             f"{r.second} | {r.windows_no_match} | {getattr(r, 'no_match_kmers_in_chromosomes_pct_min', '')} | "
             f"{r.matched_pct} | {best} | {r.best_identity_pct_median} | "
             f"{r.chloroplast_pct} | {r.mitochondrion_pct} | {r.rrna_pct} |")
with open(a.out, "w") as f:
    f.write("\n".join(L) + "\n")
