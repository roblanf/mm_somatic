"""Shared by mapping_library_stats.py and mapping_depth_checks.py: read depth of many libraries
in windows, with the definitions that scripts/decide_masks.py uses for the probe libraries.

  window             mosdepth's windows (rule depth; `depth_window` bases) or a multiple of them
  depth              mean depth per base that is not N. A window that is N for more than half has
                     no depth.
  single-copy depth  the median depth of the full windows (no N) of the chromosomes
  relative depth     depth divided by single-copy depth

share_inside() and to_windows() are the same as in decide_masks.py. They are repeated here, and
not moved to copies_lib.py, because decide_masks.py and copies_lib.py are inputs of the rule that
decides the masks: touching either would make Snakemake repeat the masking and every mapping.

Coordinates are as in a BED file: start counted from 0, end not included.
"""
import re

import numpy as np
import pandas as pd


def read_windows(path):
    """The windows of one mosdepth <prefix>.regions.bed.gz: seq, start, end (without the depth)."""
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["seq", "start", "end"], dtype={"seq": str})


def read_depth_column(path, windows):
    """The depth column of one mosdepth <prefix>.regions.bed.gz, after checking that its windows
    are those of `windows`."""
    x = pd.read_csv(path, sep="\t", header=None, names=["seq", "start", "end", "d"], dtype={"seq": str, "d": np.float32})
    if not (len(x) == len(windows) and (x.start.to_numpy() == windows.start.to_numpy()).all()
            and (x.seq.to_numpy() == windows.seq.to_numpy()).all()):
        raise SystemExit(f"{path}: windows differ from those of the first depth file")
    return x.d.to_numpy()


def share_inside(table, by_seq):
    """For every window of a table, the share of its bases that lie inside a set of intervals
    (`by_seq`: sequence -> list of merged [start, end))."""
    out = np.zeros(len(table))
    start, end = table.start.to_numpy(), table.end.to_numpy()
    for seq, idx in table.groupby("seq", sort=False).indices.items():
        iv = by_seq.get(seq, [])
        if not iv:
            continue
        b, e = start[idx], end[idx]
        n = np.zeros(len(idx))
        for s0, e0 in iv:
            n += np.clip(np.minimum(e, e0) - np.maximum(b, s0), 0, None)
        out[idx] = n / (e - b)
    return out


class Windows:
    """The small windows of the depth files, their share of bases that are not N, and how they
    join into larger windows."""

    def __init__(self, table, n_by_seq):
        self.small = table.reset_index(drop=True)
        self.size = int((self.small.end - self.small.start).max())
        self.acgt_share = 1 - share_inside(self.small, n_by_seq)
        self.ok = self.acgt_share >= 0.5
        self.acgt = (self.small.end - self.small.start).to_numpy() * self.acgt_share

    def per_base(self, raw):
        """mosdepth's mean depth of a window (N included) as depth per base that is not N."""
        return np.where(self.ok, raw / np.where(self.ok, self.acgt_share, 1), np.nan)

    def join(self, size):
        """Larger windows of `size` bases: a table (seq, start, end, acgt_share) and a function
        that turns a depth array of the small windows into one of the larger windows."""
        if size % self.size:
            raise SystemExit(f"a window of {size} is not a multiple of the window of the depth files ({self.size})")
        key = self.small.seq + "\t" + (self.small.start // size).astype(str)
        codes, _ = pd.factorize(key, sort=False)
        n = codes.max() + 1
        first = np.full(n, len(codes))
        np.minimum.at(first, codes, np.arange(len(codes)))
        big = pd.DataFrame(dict(seq=self.small.seq.to_numpy()[first], start=self.small.start.to_numpy()[first]))
        end = np.zeros(n, dtype=np.int64)
        np.maximum.at(end, codes, self.small.end.to_numpy())
        big["end"] = end
        acgt = np.bincount(codes, weights=self.acgt, minlength=n)
        big["acgt_share"] = acgt / (big.end - big.start)

        def to_big(depth):
            has = ~np.isnan(depth)
            w = np.where(has, self.acgt, 0.0)
            num = np.bincount(codes, weights=np.where(has, depth, 0.0) * w, minlength=n)
            den = np.bincount(codes, weights=w, minlength=n)
            good = (big.acgt_share.to_numpy() >= 0.5) & (den > 0)
            return np.where(good, num / np.where(good, den, 1), np.nan)

        return big, to_big

    def mean(self, depth, seq_index, seq, s, e):
        """Mean depth of [s, e) of a sequence, weighted by the bases that are not N."""
        lo = seq_index[seq]
        i, j = lo + int(s // self.size), lo + int((e - 1) // self.size) + 1
        st, en = self.small.start.to_numpy()[i:j], self.small.end.to_numpy()[i:j]
        w = (np.minimum(en, e) - np.maximum(st, s)) * self.acgt_share[i:j]
        v = depth[i:j]
        ok = ~np.isnan(v)
        return float((v[ok] * w[ok]).sum() / w[ok].sum()) if w[ok].sum() > 0 else np.nan

    def seq_index(self):
        """Row of the first small window of every sequence."""
        return {s: int(i[0]) for s, i in self.small.groupby("seq", sort=False).indices.items()}


def single_copy_depth(big, values, chromosomes, size):
    """Median of the full windows (no N, full length) of the chromosomes."""
    full = big.seq.isin(chromosomes).to_numpy() & ((big.end - big.start).to_numpy() == size) & (big.acgt_share.to_numpy() == 1)
    return float(np.nanmedian(values[full]))


def find_runs(table, values, smooth, min_bp, classify):
    """Runs of windows of one class, as in rule E3 of decide_masks.py. `values` are smoothed per
    sequence with a running median of `smooth` windows; `classify` turns the smoothed values into
    class names ("ok" for nothing to report; windows without a value never join a run).
    Returns rows (seq, start, end, class, first window, last window) for runs of `min_bp` or more."""
    out = []
    v_all = pd.Series(values)
    for seq, idx in table.groupby("seq", sort=False).indices.items():
        v = v_all.iloc[idx]
        sm = v.rolling(smooth, center=True, min_periods=1).median().to_numpy()
        cls = np.where(v.isna().to_numpy(), "n", classify(sm))
        start, end = table.start.to_numpy()[idx], table.end.to_numpy()[idx]
        i = 0
        while i < len(idx):
            j = i
            while j + 1 < len(idx) and cls[j + 1] == cls[i]:
                j += 1
            if cls[i] not in ("ok", "n") and end[j] - start[i] >= min_bp:
                out.append((seq, int(start[i]), int(end[j]), str(cls[i]), int(idx[i]), int(idx[j])))
            i = j + 1
    return out


def chromosome_test(pattern):
    """A sequence is a chromosome if its name, without the part's prefix, matches `pattern`."""
    rx = re.compile(pattern)
    return lambda seq: "_" in seq and bool(rx.search(seq.split("_", 1)[1]))


def read_n_bed(paths):
    """Merged intervals per sequence from one or more BED files (the N of the reference)."""
    by = {}
    for p in paths:
        try:
            t = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["seq", "start", "end"], dtype={"seq": str}, comment="#")
        except pd.errors.EmptyDataError:
            continue
        for r in t.itertuples():
            by.setdefault(r.seq, []).append([int(r.start), int(r.end)])
    for seq, iv in by.items():
        merged = []
        for s, e in sorted(iv):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        by[seq] = merged
    return by
