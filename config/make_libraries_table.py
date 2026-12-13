#!/usr/bin/env python
"""Write config/libraries.tsv: one row per library per sequencing run (96 rows).

Built from the manifest of raw files, notes/mm_short_read_files.tsv. Run from the repository root:
  python config/make_libraries_table.py > config/libraries.tsv

Three quirks of the raw file names are resolved here (see notes/mm_short_reads_summary.md):
  - eight libraries in runs 426 and 427 lack the "MM" prefix (BA, BB, GB, KB, NA, NB, SA, SB);
  - "MMB" has no letter for the leaf. It gets the name MMBC, the one library of its runs that is
    not present under its own name. That was a guess, and read depth has since shown that it is
    not a leaf of branch B: the library is listed in config/libraries_not_used.tsv and not used;
  - "NA" is a library name, so the manifest is read without missing-value conversion.
"""
import sys
import pandas as pd

# branch -> stem (from the field data sheet)
STEM = dict(A=2, B=3, D=7, E=8, G=13, H=14, J=16, K=17, L=19, N=20, O=22, P=28, Q=17, R=19, S=23, T=23)
# folder prefix -> (run number, flowcell), both from the read headers. Folder SN8777_0430 holds run 435.
RUN = {"SN877_0426": (426, "H23GWBCXY"), "SN877_0427": (427, "H3MK2BCXY"),
       "SN8777_0429": (429, "H3FFMBCXY"), "SN8777_0430": (435, "H3FJGBCXY")}

m = pd.read_csv("notes/mm_short_read_files.tsv", sep="\t", keep_default_na=False)
m["folder"] = m["file"].str.split("/").str[0]
m["fname"] = m["file"].str.split("/").str[1]
m["raw_name"] = m["fname"].str.split("_").str[0]
core = m["raw_name"].str.removeprefix("MM")
core = core.where(core.str.len() == 2, core + "C")
m["library"] = "MM" + core
m["read"] = m["fname"].str.extract(r"_(R[12])_", expand=False)

rows = []
for (lib, folder), g in m.groupby(["library", "folder"]):
    g = g.set_index("read")
    assert set(g.index) == {"R1", "R2"} and g.loc["R1", "reads"] == g.loc["R2", "reads"], (lib, folder)
    run, flowcell = RUN[folder.split("_RLanfear")[0]]
    branch, leaf = lib[2], lib[3]
    rows.append(dict(library=lib, branch=branch, stem=STEM[branch], sample="ABC".index(leaf) + 1, leaf=leaf,
                     run=run, flowcell=flowcell, read_pairs=g.loc["R1", "reads"],
                     r1=g.loc["R1", "file"], r2=g.loc["R2", "file"]))
t = pd.DataFrame(rows).sort_values(["branch", "sample", "run"])
assert len(t) == 96 and t["library"].nunique() == 48 and (t.groupby("library").size() == 2).all()
assert (t.groupby("branch")["library"].nunique() == 3).all() and t["branch"].nunique() == 16
t.to_csv(sys.stdout, sep="\t", index=False)
