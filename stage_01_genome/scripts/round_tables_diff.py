#!/usr/bin/env python
"""Two rounds of mapping: the tables of the same checks, set against each other row by row.

Run by stage_01_genome/Snakefile (rule round_tables_diff). Each pair of tables comes from the same
script run on the two rounds. Rows are matched on the columns that hold text (names, positions
written as text, classes) and on the integer columns named start and end; every other numeric
column is compared. Nothing here names a library, a sequence or a position.

For every table: rows in both, rows only before, rows only after; text columns outside the key
that differ; and for every numeric column the largest change, with the row it is in. A column
that exists in only one of the two tables is listed and not compared.
"""
import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--names", required=True, nargs="+")
ap.add_argument("--before", required=True, nargs="+")
ap.add_argument("--after", required=True, nargs="+")
ap.add_argument("--label-before", required=True)
ap.add_argument("--label-after", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
if not len(a.names) == len(a.before) == len(a.after):
    raise SystemExit("--names, --before and --after must be equally long")

KEY_HINTS = ("library", "branch", "seq", "sequence", "mask", "start", "end", "stretch", "run", "class", "rule", "name", "id")
L = [f"The checks of the mapping, {a.label_after} against {a.label_before}", "=" * 60, ""]
for name, pb, pa in zip(a.names, a.before, a.after):
    b = pd.read_csv(pb, sep="\t", keep_default_na=False, na_values=[""])
    t = pd.read_csv(pa, sep="\t", keep_default_na=False, na_values=[""])
    shared = [c for c in b.columns if c in t.columns]
    # a column is text if it is not a number in either table (pandas names the type of a text
    # column differently from version to version, so ask what it is not)
    text = [c for c in shared if not (pd.api.types.is_numeric_dtype(b[c]) and pd.api.types.is_numeric_dtype(t[c]))]
    for c in text:                                              # an all-empty column reads as numbers
        b[c], t[c] = b[c].astype("string").fillna(""), t[c].astype("string").fillna("")
    key = [c for c in shared if (c in text and c.lower() in KEY_HINTS) or c.lower() in ("start", "end")]
    if not key:
        key = [shared[0]]
    if b.duplicated(key).any() or t.duplicated(key).any():      # the key does not single out a row: use every text column
        key = [c for c in shared if c in text or c.lower() in ("start", "end")]
    if not key or b.duplicated(key).any() or t.duplicated(key).any():
        raise SystemExit(f"{name}: no set of columns singles out a row")
    m = b.merge(t, on=key, how="outer", suffixes=("_b", "_a"), indicator=True)
    both = m[m._merge == "both"]
    L.append(f"{name}: rows before {len(b):,}, after {len(t):,}; in both {len(both):,}; only before {(m._merge == 'left_only').sum():,}; "
             f"only after {(m._merge == 'right_only').sum():,}   (rows matched on: {', '.join(key)})")
    only_b, only_a = [c for c in b.columns if c not in t.columns], [c for c in t.columns if c not in b.columns]
    if only_b:
        L.append(f"   columns only before: {', '.join(only_b)}")
    if only_a:
        L.append(f"   columns only after: {', '.join(only_a)}")
    for side, label in (("left_only", "only before"), ("right_only", "only after")):
        for r in m[m._merge == side].head(10).itertuples(index=False):
            L.append(f"   {label}: " + ", ".join(f"{k}={getattr(r, k)}" for k in key))
    changes = []
    for c in shared:
        if c in key:
            continue
        x, y = both[f"{c}_b"], both[f"{c}_a"]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            d = (y - x).abs()
            if d.notna().any() and d.max() > 0:
                i = d.idxmax()
                changes.append((c, float(d.max()), int((d > 0).sum()), ", ".join(f"{k}={both.loc[i, k]}" for k in key),
                                both.loc[i, f"{c}_b"], both.loc[i, f"{c}_a"]))
            nan_differs = int((x.isna() != y.isna()).sum())
            if nan_differs:
                L.append(f"   {c}: empty in one round and not in the other in {nan_differs} rows")
        else:
            differs = (x.astype(str) != y.astype(str))
            if differs.any():
                i = differs.idxmax()
                L.append(f"   {c}: differs in {int(differs.sum())} rows, e.g. {', '.join(f'{k}={both.loc[i, k]}' for k in key)}: "
                         f"{both.loc[i, f'{c}_b']} -> {both.loc[i, f'{c}_a']}")
    if changes:
        L.append("   numeric columns that changed (largest change; rows changed; where; before -> after):")
        for c, d, k, where, vb, va in sorted(changes, key=lambda r: -r[1]):
            L.append(f"     {c:<34} {d:>12.4g}   {k:>6,}   {where}: {vb} -> {va}")
    else:
        L.append("   no numeric column changed")
    L.append("")
open(a.out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
