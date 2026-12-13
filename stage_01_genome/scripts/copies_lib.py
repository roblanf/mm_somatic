"""Shared by copies_candidates.py, decide_masks.py and copies_figures.py: reading minimap2's PAF
files, interval arithmetic, and read depth in windows.

Coordinates are as in a BED file everywhere: start counted from 0, end not included.
"""
import numpy as np
import pandas as pd

PAF_COLUMNS = "q qlen_total qs qe strand t tlen_total ts te mapq tp de nm".split()


def read_paf(path, keep=None):
    """A PAF file of `minimap2 -c --eqx` as a table, one row per alignment.

    q, qs, qe      query sequence and the stretch of it that is aligned
    t, ts, te      target sequence and stretch
    strand         + or -
    tp             P for a primary alignment (the best place of that part of the query), S for a secondary one
    de             divergence: mismatches and gaps over alignment columns, each gap counted once
    nm             differing bases: mismatches plus every inserted and deleted base
    `keep(row_fields)` may drop rows early, to save memory on large files.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = {x[:2]: x[5:] for x in f[12:] if x[:2] in ("tp", "de", "NM")}
            row = (f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8]), int(f[11]),
                   tags.get("tp", ""), float(tags.get("de", "nan")), int(tags.get("NM", 0)))
            if keep is None or keep(row):
                rows.append(row)
    d = pd.DataFrame(rows, columns=PAF_COLUMNS)
    d["qlen"] = d.qe - d.qs
    d["tlen"] = d.te - d.ts
    return d


def read_fai(path):
    """Sequence names and lengths of a FASTA index, in the order of the file."""
    t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
    return dict(zip(t.seq, t.length))


def read_bed(path, names=("seq", "start", "end")):
    """A BED file, which may be empty."""
    try:
        return pd.read_csv(path, sep="\t", header=None, usecols=range(len(names)), names=list(names), dtype={"seq": str})
    except pd.errors.EmptyDataError:
        return pd.DataFrame({n: pd.Series(dtype=str if n == "seq" else int) for n in names})


def merge(intervals):
    """Sorted, non-overlapping intervals that cover the same bases as the list given."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def covered(merged, s, e):
    """Bases of [s, e) that lie inside a list of merged intervals."""
    return sum(max(0, min(e, b) - max(s, a)) for a, b in merged)


def subtract(s, e, merged):
    """The parts of [s, e) that lie outside a list of merged intervals."""
    out, pos = [], s
    for a, b in merged:
        if b <= pos or a >= e:
            continue
        if a > pos:
            out.append((pos, a))
        pos = max(pos, b)
    if pos < e:
        out.append((pos, e))
    return out


class IntervalSet:
    """Intervals per sequence, kept merged."""

    def __init__(self):
        self.by = {}

    def add(self, seq, s, e):
        self.by[seq] = merge(self.by.get(seq, []) + [[int(s), int(e)]])

    def covered(self, seq, s, e):
        return covered(self.by.get(seq, []), s, e)

    def outside(self, seq, s, e):
        return subtract(int(s), int(e), self.by.get(seq, []))

    def total(self):
        return sum(e - s for iv in self.by.values() for s, e in iv)

    def rows(self):
        return [(seq, s, e) for seq, iv in self.by.items() for s, e in iv]


def read_depth(q0_files, q30_files):
    """Depth in windows, summed over the probe libraries: all reads (q0) and reads at mapping
    quality 30 or more (q30). The files are mosdepth's <prefix>.regions.bed.gz, all made with the
    same windows."""
    out = None
    for col, files in (("q0", q0_files), ("q30", q30_files)):
        for f in files:
            x = pd.read_csv(f, sep="\t", header=None, names=["seq", "start", "end", "d"], dtype={"seq": str})
            if out is None:
                out = x[["seq", "start", "end"]].copy()
                out["q0"] = 0.0
                out["q30"] = 0.0
            elif not (len(x) == len(out) and (x.start.to_numpy() == out.start.to_numpy()).all()):
                raise SystemExit(f"{f}: windows differ from those of the first depth file")
            out[col] += x.d.to_numpy()
    return out


class Depth:
    """Mean depth of any stretch, from depth in windows. Bases that are N (gaps) do not count: a
    window's depth is taken per base that is not N, and a stretch's mean is weighted by those bases."""

    def __init__(self, table, window):
        self.window = window
        self.by = {k: g.reset_index(drop=True) for k, g in table.groupby("seq", sort=False)}

    def mean(self, seq, s, e, col="depth"):
        g = self.by.get(seq)
        if g is None or e <= s:
            return np.nan
        x = g.iloc[int(s // self.window): int((e - 1) // self.window) + 1]
        w = (np.minimum(x.end, e) - np.maximum(x.start, s)) * x.acgt_share
        v = x[col].to_numpy()
        ok = ~np.isnan(v)
        return float((v[ok] * w[ok]).sum() / w[ok].sum()) if w[ok].sum() > 0 else np.nan

    def union_mean(self, stretches, col="depth"):
        """Mean over several stretches together; stretches on one sequence are merged first, so
        that bases in two overlapping stretches count once."""
        per = {}
        for seq, s, e in stretches:
            per.setdefault(seq, []).append((s, e))
        tot = n = 0.0
        for seq, iv in per.items():
            for s, e in merge(iv):
                m = self.mean(seq, s, e, col)
                if not np.isnan(m):
                    tot += m * (e - s)
                    n += e - s
        return tot / n if n else np.nan


def fmt(seq, s, e):
    return f"{seq}:{int(s):,}-{int(e):,}"
