#!/usr/bin/env python
"""For one library: the reads that are on a decoy after the second round of mapping, and where
each of them was after the first round.

Run by stage_01_genome/Snakefile (rule round_moved_summary). Two inputs, both written by rule
round_moved from the library's two CRAM files:
  --now      the reads on the decoys in the reference with decoys (primary alignments): name, which
             read of the pair, flag, decoy, position, mapping quality, NM, CIGAR, and where its
             mate is (sequence, position, the mate's mapping quality)
  --before   the same reads, and their mates, in the reference without decoys: name, which read,
             flag, sequence, position, mapping quality, CIGAR, NM
Nothing here names a library, a sequence or a position.

THE WORDS
  on a decoy      a read whose primary alignment is on a decoy (a sequence whose name starts with
                  --decoy-prefix) in the second round
  where it was    in the first round:
    neither         not mapped, and its mate not mapped either
    one_unmapped    not mapped, its mate mapped
    mapped          mapped to the reference. Of these:
      perfect         in a proper pair, the whole read aligned (no clipping), no difference from
                      the reference (NM 0). A read from the reference looks like this; a decoy that
                      takes such reads competes with the reference.
      good            not perfect, at mapping quality 30 or more, at most --good-clip clipped bases
                      and differences (NM) of at most --good-nm percent of the aligned bases
      poor            the rest: low mapping quality, clipped, or many differences. This is what a
                      read looks like that was forced onto the reference for want of a better place.
        part good       a poor read of which a part had mapped well: mapping quality 30 or more,
                        at least --part-min-aligned bases aligned, and differences of at most
                        --good-nm percent of them. The rest of such a read was clipped. It is
                        part reference and part something else (a chimera), and the something
                        else now maps to a decoy and scores higher. Its reference part is still
                        in the second round's file, as a supplementary alignment.
        part good, adapter   of these, the reads that are now on a decoy which holds a
                        sequencing adapter (--adapter): the something else is adapter
  split pair      in the second round, a read on a decoy whose mate is mapped to a sequence that
                  is not a decoy

Writes --summary (one row: the counts) and --windows: for every window of --window bases of the
reference that held, in the first round, a read which is now on a decoy: sequence, start, reads,
and how many of them were perfect, good and poor.
"""
import argparse
import gzip
import re

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--library", required=True)
ap.add_argument("--now", required=True)
ap.add_argument("--before", required=True)
ap.add_argument("--decoy-prefix", required=True)
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--good-clip", type=int, required=True)
ap.add_argument("--good-nm", type=float, required=True)
ap.add_argument("--part-min-aligned", type=int, required=True)
ap.add_argument("--adapter", required=True, help="seqkit locate table of the adapters in the contigs; a contig there is "
                                                  "named <set>_<number>, and its decoy <decoy prefix>_<number>")
ap.add_argument("--window", type=int, required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--windows", required=True)
a = ap.parse_args()

PRE = a.decoy_prefix + "_"
now = pd.read_csv(a.now, sep="\t", header=None, keep_default_na=False,
                  names=["name", "read", "flag", "decoy", "pos", "mapq", "nm", "cigar", "mate_seq", "mate_pos", "mate_mapq"],
                  dtype={"name": str, "decoy": str, "cigar": str, "mate_seq": str, "nm": str, "mate_mapq": str})
now = now[(now.flag & 4) == 0]                       # a read that is not mapped is listed beside its mate
before = pd.read_csv(a.before, sep="\t", header=None, keep_default_na=False,
                     names=["name", "read", "flag", "seq", "pos", "mapq", "cigar", "nm"],
                     dtype={"name": str, "seq": str, "cigar": str, "nm": str})
m = now.merge(before, on=["name", "read"], how="left", suffixes=("", "_before"))
if m.flag_before.isna().any():
    raise SystemExit(f"{a.library}: {int(m.flag_before.isna().sum())} reads on decoys are not in the first round's file")
if len(m) != len(now):
    raise SystemExit(f"{a.library}: a read is listed twice in the first round's file")
flag = m.flag_before.astype(int).to_numpy()
unmapped = (flag & 4) > 0
mate_unmapped = (flag & 8) > 0
was = np.where(unmapped & mate_unmapped, "neither", np.where(unmapped, "one_unmapped", "mapped"))

CLIP = re.compile(r"(\d+)[SH]")
ALIGNED = re.compile(r"(\d+)[M=XI]")
cig = m.cigar_before.to_numpy()
mapped = was == "mapped"
clip = np.zeros(len(m), dtype=int)
aligned = np.ones(len(m), dtype=int)
nm = np.zeros(len(m), dtype=int)
for i in np.flatnonzero(mapped):
    clip[i] = sum(int(x) for x in CLIP.findall(cig[i]))
    aligned[i] = max(1, sum(int(x) for x in ALIGNED.findall(cig[i])))
    nm[i] = int(m.nm_before.iat[i]) if m.nm_before.iat[i] not in ("", ".") else 0
mapq = m.mapq_before.fillna(0).astype(int).to_numpy()
perfect = mapped & ((flag & 2) > 0) & (clip == 0) & (nm == 0)
good = mapped & ~perfect & (mapq >= 30) & (clip <= a.good_clip) & (nm <= a.good_nm / 100 * aligned)
poor = mapped & ~perfect & ~good
part_good = poor & (mapq >= 30) & (aligned >= a.part_min_aligned) & (nm <= a.good_nm / 100 * aligned)
adapter_decoys = {PRE + c.split("_", 1)[1] for c in pd.read_csv(a.adapter, sep="\t", usecols=["seqID"], dtype=str).seqID}
on_adapter = m.decoy.isin(adapter_decoys).to_numpy()

seq = m.seq.fillna("").to_numpy().astype(str)
prefix = np.array([s.split("_", 1)[0] for s in seq])
row = dict(library=a.library, on_decoys=len(m), on_decoys_mapq30=int((m.mapq >= 30).sum()),
           was_neither=int((was == "neither").sum()), was_one_unmapped=int((was == "one_unmapped").sum()),
           was_mapped=int(mapped.sum()), was_perfect=int(perfect.sum()), was_good=int(good.sum()), was_poor=int(poor.sum()),
           was_mapped_mapq30=int((mapped & (mapq >= 30)).sum()),
           was_poor_part_good=int(part_good.sum()), was_poor_part_good_adapter=int((part_good & on_adapter).sum()),
           was_mapped_now_on_adapter=int((mapped & on_adapter).sum()), on_adapter_decoys=int(on_adapter.sum()))
for h in a.haplotypes:
    row[f"was_on_{h}"] = int((mapped & (prefix == h)).sum())
row["was_on_other_parts"] = int((mapped & ~np.isin(prefix, a.haplotypes)).sum())
mate_seq = now.mate_seq.to_numpy().astype(str)
mate_elsewhere = (mate_seq != "=") & (mate_seq != "*") & ~np.char.startswith(mate_seq, PRE) & ((now.flag.to_numpy() & 8) == 0)
mate_q = pd.to_numeric(now.mate_mapq, errors="coerce").fillna(0).to_numpy()
mate_prefix = np.array([s.split("_", 1)[0] for s in mate_seq])
row["split_pairs"] = int(mate_elsewhere.sum())
row["split_pairs_on_haplotypes"] = int((mate_elsewhere & np.isin(mate_prefix, a.haplotypes)).sum())
row["split_pairs_both_mapq30_on_haplotypes"] = int((mate_elsewhere & np.isin(mate_prefix, a.haplotypes)
                                                    & (now.mapq.to_numpy() >= 30) & (mate_q >= 30)).sum())
pd.DataFrame([row]).to_csv(a.summary, sep="\t", index=False)

w = pd.DataFrame(dict(seq=seq[mapped], start=(m.pos_before.to_numpy()[mapped].astype(int) - 1) // a.window * a.window,
                      perfect=perfect[mapped].astype(int), good=good[mapped].astype(int), poor=poor[mapped].astype(int)))
w["reads"] = 1
w = w.groupby(["seq", "start"], sort=True, as_index=False)[["reads", "perfect", "good", "poor"]].sum()
with gzip.open(a.windows, "wt") as fh:
    w.to_csv(fh, sep="\t", index=False)
