"""Shared by blast_summary.py and unplaced_blast_summary.py: read blastn's tabular output and add up
the alignments of one query per database sequence (subject).

For one query (a contig or a window of a contig) and one subject:
  matched_bp      bases of the query covered by at least one alignment to the subject
  identical_bp    of those, the bases that are identical. Each base of the query is counted once,
                  with the identity of the highest-scoring alignment that covers it, so a subject
                  that matches one repeat many times gains nothing from it
  identity_pct    mean identity of the subject's alignments, weighted by their length
  bitscore_best   bit score of its best single alignment
Subjects are ranked by identical_bp. organism_group and kingdom are BLAST's own labels for the
subject's organism (sblastnames and sskingdoms, from the taxonomy files beside the database).
taxid is the organism's number in NCBI's taxonomy, the key to its class, order and family.
"""
import numpy as np
import pandas as pd

# BLAST's name for each field -> the name used here
FIELDS = dict(qseqid="query", sacc="accession", pident="identity", length="length", mismatch="mismatch",
              gapopen="gapopen", qstart="qstart", qend="qend", sstart="sstart", send="send", evalue="evalue",
              bitscore="bitscore", staxids="taxid", sscinames="organism", sblastnames="organism_group",
              sskingdoms="kingdom", stitle="title")


def columns_of(outfmt):
    """Column names for an -outfmt string such as '6 qseqid sacc ...'. An unknown field stops the script."""
    return [FIELDS[f] for f in outfmt.split()[1:]]


def read_hits(path, columns):
    """The alignments of one search, one row each. An empty file gives an empty table."""
    try:
        hits = pd.read_csv(path, sep="\t", header=None, keep_default_na=False, quoting=3)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=columns)
    if hits.shape[1] != len(columns):
        raise SystemExit(f"{path} has {hits.shape[1]} columns, but the column list names {len(columns)}")
    hits.columns = columns
    return hits


def mask(df, length):
    """True for each base of the query covered by at least one of these alignments (qstart and qend count from 1)."""
    m = np.zeros(length, dtype=bool)
    for s, e in zip(df.qstart, df.qend):
        m[s - 1:e] = True
    return m


def covered(df, length):
    """Bases of the query covered by at least one of these alignments."""
    return int(mask(df, length).sum())


def identical(df, length):
    """Identical bases of the query, each base counted once with its highest-scoring alignment."""
    done, total = np.zeros(length, dtype=bool), 0.0
    for r in df.sort_values("bitscore", ascending=False).itertuples():
        new = ~done[r.qstart - 1:r.qend]
        total += new.sum() * r.identity / 100
        done[r.qstart - 1:r.qend] = True
    return round(total)


def first_taxid(taxids):
    """BLAST gives a subject that stands for several organisms all their taxids, joined by ";". The first is used."""
    return str(taxids).split(";")[0]


def read_lineage(path):
    """Class, order, family, genus and species of each taxid: the table that TaxonKit writes (rule una_blast_lineage)."""
    return pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False,
                       names=["taxid", "class", "order", "family", "genus", "species"]).set_index("taxid")


def subjects(hits, length):
    """One row per subject for the alignments of one query of this length, best subject first."""
    per = []
    for acc, s in hits.groupby("accession"):
        bp = covered(s, length)
        per.append(dict(accession=acc, taxid=first_taxid(s.taxid.iloc[0]), organism=s.organism.iloc[0],
                        organism_group=s.organism_group.iloc[0],
                        kingdom=s.kingdom.iloc[0], matched_bp=bp, matched_pct=round(bp / length * 100, 1),
                        identical_bp=identical(s, length),
                        identity_pct=round((s.identity * s.length).sum() / s.length.sum(), 1),
                        bitscore_best=round(s.bitscore.max()), title=s.title.iloc[0]))
    per = pd.DataFrame(per).sort_values(["identical_bp", "bitscore_best", "accession"], ascending=[False, False, True])
    per.insert(0, "rank", range(1, len(per) + 1))
    return per.reset_index(drop=True)
