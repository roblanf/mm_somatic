#!/usr/bin/env python
"""Check local copies of NCBI BLAST databases against NCBI's own description of them.

Run by stage_01_genome/Snakefile (rule blast_db_check). By hand, from the repository root:
  python stage_01_genome/scripts/check_blast_db.py --db-dir results/stage_01_genome/blastdb --source aws \
      --databases core_nt taxdb mito --out stage_01_genome/report_files/blast_databases.tsv

update_blastdb.pl fetches the files with curl and does not compare them with anything afterwards, so
a file cut short or replaced by an error page would go unnoticed. NCBI publishes a description of every
database beside the files (<database>-nucl-metadata.json, or <database>-metadata.json for the taxonomy
files): the names of its files and its numbers of sequences and bases. This script fetches that
description and compares:
  files      every file named is in the folder, and has the size of the published file
             (asked of the server for each file; nothing is downloaded)
  sequences  the number that `blastdbcmd -info` reads from the local files equals the published one
  bases      the same for the number of bases
It writes one row per database and stops with an error if anything differs. NCBI replaces the cloud
copies every few weeks. If that has happened since the download, the check fails although the files
are sound; the folder of the published copy (`snapshot`) is in the table to show it.

Databases fetched from NCBI's own server (source ncbi) come as archives, each with an MD5 checksum that
update_blastdb.pl verifies itself, so for that source this script only writes a note.
"""
import argparse
import json
import re
import subprocess
import sys
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BUCKET = {"aws": "https://ncbi-blast-databases.s3.amazonaws.com", "gcp": "https://storage.googleapis.com/blast-db"}

ap = argparse.ArgumentParser()
ap.add_argument("--db-dir", required=True)
ap.add_argument("--source", required=True, choices=sorted(BUCKET) + ["ncbi"])
ap.add_argument("--databases", required=True, nargs="+")
ap.add_argument("--out", required=True)
a = ap.parse_args()
db_dir = Path(a.db_dir)


if a.source == "ncbi":
    Path(a.out).write_text("database\tok\n" + "".join(f"{db}\tchecked by update_blastdb.pl (MD5 of each archive)\n"
                                                      for db in a.databases))
    sys.exit(0)


def fetch(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read().decode()


def published_size(name):
    """Size in bytes of a file of the published copy, from the server's answer to a HEAD request."""
    request = urllib.request.Request(f"{BUCKET[a.source]}/{snapshot}/{name}", method="HEAD")
    with urllib.request.urlopen(request, timeout=120) as r:
        return int(r.headers["Content-Length"])


def description(db):
    for kind in ("-nucl", "-prot", ""):
        try:
            return json.loads(fetch(f"{BUCKET[a.source]}/{snapshot}/{db}{kind}-metadata.json"))
        except urllib.error.HTTPError:
            pass
    return None


snapshot = fetch(f"{BUCKET[a.source]}/latest-dir").strip()
rows, bad = [], []
for db in a.databases:
    meta = description(db)
    if meta is None:
        print(f"{db}: no description published")
        rows.append(dict(database=db, snapshot=snapshot, ok="no"))
        bad.append(db)
        continue
    names = [f.rsplit("/", 1)[1] for f in meta["files"]]
    with ThreadPoolExecutor(8) as pool:
        published = dict(zip(names, pool.map(published_size, names)))
    missing = [n for n in names if not (db_dir / n).is_file()]
    wrong = [n for n in names if n not in missing and (db_dir / n).stat().st_size != published[n]]
    found_bytes = sum((db_dir / n).stat().st_size for n in names if n not in missing)
    sequences = bases = None
    if meta["number-of-sequences"]:          # the taxonomy files hold no sequences
        info = subprocess.run(["blastdbcmd", "-db", str(db_dir / db), "-info"], capture_output=True, text=True)
        m = re.search(r"([\d,]+) sequences; ([\d,]+) total (?:bases|letters)", info.stdout)
        sequences, bases = (int(x.replace(",", "")) for x in m.groups()) if m else (-1, -1)
        if not m:
            print(f"{db}: blastdbcmd -info failed: {info.stderr.strip()}")
    ok = (not missing and not wrong and (sequences is None or
          (sequences == meta["number-of-sequences"] and bases == meta["number-of-letters"])))
    rows.append(dict(database=db, snapshot=snapshot, last_updated=meta["last-updated"][:10], files=len(names),
                     files_missing=len(missing), files_wrong_size=len(wrong),
                     bytes_published=sum(published.values()), bytes_found=found_bytes,
                     sequences_published=meta["number-of-sequences"] or "", sequences_found="" if sequences is None else sequences,
                     bases_published=meta["number-of-letters"] or "", bases_found="" if bases is None else bases,
                     ok="yes" if ok else "no"))
    if not ok:
        bad.append(db)
        for label, files in (("missing", missing), ("of the wrong size", wrong)):
            if files:
                print(f"{db}: files {label}: {', '.join(files[:10])}{' ...' if len(files) > 10 else ''}")

cols = ["database", "snapshot", "last_updated", "files", "files_missing", "files_wrong_size", "bytes_published",
        "bytes_found", "sequences_published", "sequences_found", "bases_published", "bases_found", "ok"]
with open(a.out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
print(f"checked {len(rows)} databases against {a.source} snapshot {snapshot}; not as published: {', '.join(bad) or 'none'}")
if bad:
    sys.exit(1)
