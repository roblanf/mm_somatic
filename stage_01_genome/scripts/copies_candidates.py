#!/usr/bin/env python
"""Where does the reference hold the same sequence twice? The evidence from alignments alone.

Run by stage_01_genome/Snakefile (rule copies_candidates). Every input is made by that workflow.
No read depth is used here. scripts/decide_masks.py takes the two tables written here, adds read
depth, and decides what is masked and what is excluded. Its first lines hold all the rules.

Two kinds of evidence:

1  Pair candidates. The nuclear sequences of each haplotype (its chromosomes and the unplaced
   contigs that stage 1 kept) are aligned to those of the other haplotype and to themselves
   (minimap2 -cx asm20 --eqx, with -D for a haplotype against itself, which drops the alignment of
   every sequence to its own position). Every alignment of --candidate-min-bp or more that differs
   at --candidate-max-divergence percent of its positions at most is written as one row: the two
   stretches that it joins. Left out are alignments of a sequence to itself that are shifted by
   less than --tandem-min-shift: they are the echoes of an array of short repeats, not two copies.
   These thresholds are looser than the ones that decide_masks.py applies, so that it can show
   what other thresholds would give.

2  Pieces. A piece is a stretch of a sequence between two gaps, or between a gap and an end of
   the sequence, of --piece-max-bp or less (rule copies_pieces). A piece this small was put into
   its chromosome by scaffolding, so it is tested like a contig outside the chromosomes, by the
   rule of scripts/find_duplicates.py:

     A piece is a duplicate if at least --piece-min-matched percent of it is matched by one other
     sequence, in alignments that each differ at --piece-max-divergence percent of their
     positions at most.

   Each piece is aligned to all nuclear sequences (minimap2 -N 20, so that the piece's own place
   does not hide the others). Alignments to the piece's own place are dropped. `matched` is the
   bases of the piece that the alignments to one other sequence cover, or the bases that they
   cover in that sequence if that is fewer (so an array of repeats is matched only as far as the
   shorter array goes).

It also writes the divergence between the haplotypes (all primary alignments of one haplotype to
the other), as the background against which near-identical stretches stand out.

Columns of --pairs (one row per alignment):
  a_seq, a_start, a_end   one stretch; of the two, the one that comes first in the reference
  b_seq, b_start, b_end   the other stretch
  strand                  + if both run the same way, - if one is reversed
  length_bp               length of the alignment on the sequence that was the query
  divergence_pct          differing positions, each insertion or deletion counted once (minimap2's de)
  differing_bases         mismatches plus every inserted and deleted base (minimap2's NM)
  alignment               the alignment file that the row comes from

Columns of --pieces (one row per piece):
  piece_seq, piece_start, piece_end, length_bp   the piece
  lies_between            what bounds it: gap or sequence end, on each side
  other_sequence          the other sequence that matches most of the piece (empty if none)
  other_start, other_end  the stretch of it from the first to the last matched base
  strand                  of the longest of these alignments
  matched_pct             the number that the rule tests
  divergence_pct, differing_bases, alignments   of the alignments that count
  stretch_ratio           (other_end - other_start) / length of the piece. About 1 for one copy of one place.
  duplicate               yes or no

Columns of --divergence (one row per pair of haplotypes and class of divergence):
  comparison, divergence_pct (class), alignments, aligned_bp, pct_of_aligned; and in the rows of
  class `all`: mean_divergence_pct and median_divergence_pct, both weighted by aligned length
"""
import argparse
import os

import numpy as np
import pandas as pd

from copies_lib import covered, merge, read_bed, read_fai, read_paf

ap = argparse.ArgumentParser()
ap.add_argument("--fai", required=True, help="index of the nuclear sequences, in the order of the reference")
ap.add_argument("--paf", required=True, nargs="+", help="alignments named <query haplotype>_vs_<target haplotype>.paf")
ap.add_argument("--pieces-bed", required=True)
ap.add_argument("--pieces-paf", required=True, help="the pieces against all nuclear sequences")
ap.add_argument("--candidate-min-bp", required=True, type=int)
ap.add_argument("--candidate-max-divergence", required=True, type=float, help="percent")
ap.add_argument("--tandem-min-shift", required=True, type=int)
ap.add_argument("--piece-min-matched", required=True, type=float, help="percent of the piece")
ap.add_argument("--piece-max-divergence", required=True, type=float, help="percent")
ap.add_argument("--pairs", required=True)
ap.add_argument("--pieces", required=True)
ap.add_argument("--divergence", required=True)
a = ap.parse_args()

length = read_fai(a.fai)
order = {s: i for i, s in enumerate(length)}

# ------------------------------------------------------------------------------ pair candidates
BINS = [0, 0.1, 0.5, 1, 2, 3, 4, 5, 7, 10, 100]
LABELS = ["0-0.1", "0.1-0.5", "0.5-1", "1-2", "2-3", "3-4", "4-5", "5-7", "7-10", ">10"]
rows, div_rows = [], []
for path in a.paf:
    name = os.path.basename(path)[:-len(".paf")]
    query_hap, target_hap = name.split("_vs_")
    p = read_paf(path)
    if query_hap != target_hap:
        pr = p[p.tp == "P"]
        tot = pr.qlen.sum()
        cls = pd.cut(pr.de * 100, BINS, labels=LABELS, include_lowest=True)
        t = pr.groupby(cls, observed=False).agg(alignments=("qlen", "size"), aligned_bp=("qlen", "sum")).reset_index()
        t.columns = ["divergence_pct", "alignments", "aligned_bp"]
        t["pct_of_aligned"] = (t.aligned_bp / tot * 100).round(2) if tot else 0.0
        s = pr.sort_values("de")
        median = float(s.de.iloc[int(np.searchsorted(s.qlen.cumsum().to_numpy(), tot / 2))]) * 100 if tot else np.nan
        allrow = pd.DataFrame([dict(divergence_pct="all", alignments=len(pr), aligned_bp=int(tot), pct_of_aligned=100.0,
                                    mean_divergence_pct=round(float(np.average(pr.de, weights=pr.qlen)) * 100, 2) if tot else np.nan,
                                    median_divergence_pct=round(median, 2))])
        t = pd.concat([allrow, t])
        t.insert(0, "comparison", name)
        div_rows.append(t)
    p = p[(p.qlen >= a.candidate_min_bp) & (p.de * 100 <= a.candidate_max_divergence)]
    for r in p.itertuples():
        if r.q == r.t and abs(r.qs - r.ts) < a.tandem_min_shift:
            continue
        x, y = (r.q, r.qs, r.qe), (r.t, r.ts, r.te)
        if (order[y[0]], y[1]) < (order[x[0]], x[1]):
            x, y = y, x
        rows.append(dict(a_seq=x[0], a_start=x[1], a_end=x[2], b_seq=y[0], b_start=y[1], b_end=y[2], strand=r.strand,
                         length_bp=r.qlen, divergence_pct=round(r.de * 100, 4), differing_bases=r.nm, alignment=name))
cols = ["a_seq", "a_start", "a_end", "b_seq", "b_start", "b_end", "strand", "length_bp", "divergence_pct", "differing_bases", "alignment"]
pd.DataFrame(rows, columns=cols).to_csv(a.pairs, sep="\t", index=False)
(pd.concat(div_rows) if div_rows else pd.DataFrame(columns=["comparison", "divergence_pct", "alignments", "aligned_bp", "pct_of_aligned",
                                                            "mean_divergence_pct", "median_divergence_pct"])
 ).to_csv(a.divergence, sep="\t", index=False)

# -------------------------------------------------------------------------------------- pieces
pieces = read_bed(a.pieces_bed)
pp = read_paf(a.pieces_paf)
by_piece = {k: g for k, g in pp.groupby("q", sort=False)}
rows = []
for pc in pieces.itertuples():
    seq, ps, pe = pc.seq, int(pc.start), int(pc.end)
    row = dict(piece_seq=seq, piece_start=ps, piece_end=pe, length_bp=pe - ps,
               lies_between=f"{'sequence start' if ps == 0 else 'gap'} and {'sequence end' if pe == length[seq] else 'gap'}",
               other_sequence="", matched_pct=0.0, duplicate="no")
    g = by_piece.get(f"{seq}:{ps}-{pe}")
    best = None
    if g is not None:
        own = (g.t == seq) & (g.te > ps) & (g.ts < pe)            # the piece's match to its own place
        x = g[~own & (g.de * 100 <= a.piece_max_divergence)]
        for t, al in x.groupby("t"):
            on_piece = covered(merge(list(zip(al.qs, al.qe))), 0, pe - ps)
            on_other = sum(e - b for b, e in merge(list(zip(al.ts, al.te))))
            m = min(on_piece, on_other) / (pe - ps) * 100
            if best is None or m > best[0]:
                best = (m, t, al)
    if best is not None:
        m, t, al = best
        row.update(other_sequence=t, other_start=int(al.ts.min()), other_end=int(al.te.max()),
                   strand=al.sort_values("qlen").strand.iloc[-1], matched_pct=round(m, 2),
                   divergence_pct=round(float(np.average(al.de, weights=al.qlen)) * 100, 4), differing_bases=int(al.nm.sum()),
                   alignments=len(al), stretch_ratio=round((al.te.max() - al.ts.min()) / (pe - ps), 3),
                   duplicate="yes" if m >= a.piece_min_matched else "no")
    rows.append(row)
cols = ["piece_seq", "piece_start", "piece_end", "length_bp", "lies_between", "other_sequence", "other_start", "other_end", "strand",
        "matched_pct", "divergence_pct", "differing_bases", "alignments", "stretch_ratio", "duplicate"]
pt = pd.DataFrame(rows, columns=cols)
for c in ("other_start", "other_end", "differing_bases", "alignments"):
    pt[c] = pt[c].astype("Int64")
pt.to_csv(a.pieces, sep="\t", index=False)
print(f"pair candidates: {len(pd.read_csv(a.pairs, sep=chr(9)))}; pieces: {len(pt)}, duplicates: {(pt.duplicate == 'yes').sum()}")
