# Meelup Mallee short reads

Written 2026-12-11. This describes `/home/raw_data/MM/2018_short_reads` on nova (219 GB), which is read in place and not copied into the repository. Per-file read counts and checksums are in [mm_short_read_files.tsv](mm_short_read_files.tsv).

The plant's location is confidential under the collecting permit. The field survey, the stem map and everything else about where the stems stand are therefore kept out of this repository, in the gitignored folder `notes_private/`.

## What is there

| Item | Contents |
|---|---|
| Four `SN*_RLanfear_RSB_Eucalyptus_gDNA` folders | 192 gzipped FASTQ files: 4 runs × 24 libraries × 2 reads |
| `sample_data.xlsx` | Sheet `Mallees data`: one row per stem (size, condition, sampled or not, branch IDs, position, notes). Sheet `Pairwise dist`: three within-stem distances |
| `notes+photos/field_notes/` | Five photographs (2014-10-23) of field-notebook pages |
| `notes+photos/permit/` | The permit to take leaves, and the application with its project outline |

## Sampling design

- **Stems.** The plant is one clone growing as separate stems from a lignotuber. Stems are numbered, from 1 to 28 with some numbers unused.
- **Branches.** A branch ID is a letter, A to T (no M). Sixteen stems were sampled, giving 19 branches: one branch on most stems, and two on stems 17, 19 and 23.
- **Leaves.** Each branch gave three terminal leaves, A, B and C, and each leaf is one library.
- **Sequencing.** Sixteen of the 19 branches were sequenced (48 libraries), and every library was sequenced on two runs. Branches C, F and I (stems 4, 10 and 15) were never sequenced.
- **Names.** A library is `MM` + branch + leaf, so `MMAB` is leaf B of branch A. A branch's data is therefore 12 files: 3 leaves × 2 runs × 2 reads.
- **Dates.** The leaves were collected on 23 October 2014, under a permit that ran from 5 September 2014 to 30 October 2015. The sequencing date is not recorded: every file here has a modification date of 2017-06-02, and the folder name says 2018.

The three stems with two branches are the within-stem comparisons. The distance between the two samples was measured along the branches with string:

| Stem | Branches | Distance along the branches (m) |
|---|---|---|
| 17 | K (17.1), Q (17.2) | 6.8 |
| 19 | L (19.1), R (19.2) | 4.78 |
| 23 | S (23.1), T (23.2) | 5.0 |

## Sequencing runs

Folder names all end in `_RLanfear_RSB_Eucalyptus_gDNA`. The run, flowcell, lanes and index come from the read headers.

| Folder | Instrument, run, flowcell | Libraries | Read pairs (M) | Bases (Gbp) |
|---|---|---|---|---|
| `SN877_0426` | SN877, 426, H23GWBCXY | 24, from branches B, G, K, L, N, O, S, T | 248.1 | 74.9 |
| `SN877_0427` | SN877, 427, H3MK2BCXY | the same 24 | 260.8 | 78.8 |
| `SN8777_0429` | SN877, 429, H3FFMBCXY | 24, from branches A, D, E, H, J, P, Q, R | 256.2 | 77.4 |
| `SN8777_0430` | SN877, 435, H3FJGBCXY | the same 24 | 267.1 | 80.7 |
| Total |  | 48 | 1,032.1 | 311.7 |

- **Layout.** Paired reads, and every read is exactly 151 bp, so nothing has been trimmed. Each R1 file has the same number of reads as its R2 file.
- **Lanes and indexes.** Every file holds reads from lanes 1 and 2 of its flowcell and carries a single 6 bp index. A library has the same index in both of its runs, and the 24 indexes within a run are all different.
- **Library type.** Whole-genome shotgun. In 100,000 reads from one file, no 6-mer at the start of the read is in more than 0.4% of reads. The permit application had planned reduced-representation sequencing.
- **Quality.** 94% to 96% of bases are Q30 or better in R1 files, and 86% to 92% in R2 files. N makes up 0.04% of bases.
- **GC.** 38.6% to 39.6% per file, close to the 39.6% of the nuclear assembly. `MMQB` is the highest in all four of its files (39.4% to 39.6%, against at most 39.4% elsewhere).
- **Integrity.** All 192 files decompress to the end without error, and no two have the same checksum.
- **Folder names.** The instrument is SN877 in every header, so `SN8777` in two folder names has a 7 too many, and folder `SN8777_0430` holds run 435.

Not looked at, because they need trimming or mapping: adapter content, duplication, insert size, contamination, and whether every library is the same genotype.

## Libraries and depth

Read pairs are in millions per library, with its two runs added together. Depth is raw bases divided by 1,089 Mbp, the two nuclear haplotypes together, so it is the depth to expect on each haplotype before any filtering.

| Branch | Stem | Leaf A | Leaf B | Leaf C | All three | Bases (Gbp) | Depth (×) |
|---|---|---|---|---|---|---|---|
| A | 2 | 23.0 | 22.4 | 25.2 | 70.6 | 21.3 | 19.6 |
| B | 3 | 22.6 | 26.3 | 24.8 | 73.7 | 22.3 | 20.4 |
| D | 7 | 25.6 | 24.0 | 21.8 | 71.4 | 21.6 | 19.8 |
| E | 8 | 27.4 | 21.2 | 22.3 | 70.8 | 21.4 | 19.6 |
| G | 13 | 17.1 | 21.2 | 17.3 | 55.7 | 16.8 | 15.4 |
| H | 14 | 27.4 | 21.2 | 16.7 | 65.4 | 19.7 | 18.1 |
| J | 16 | 20.6 | 19.3 | 22.4 | 62.4 | 18.8 | 17.3 |
| K | 17 | 20.2 | 24.0 | 17.7 | 62.0 | 18.7 | 17.2 |
| L | 19 | 16.3 | 18.4 | 25.8 | 60.6 | 18.3 | 16.8 |
| N | 20 | 27.1 | 25.8 | 20.5 | 73.4 | 22.2 | 20.4 |
| O | 22 | 19.0 | 21.2 | 20.3 | 60.5 | 18.3 | 16.8 |
| P | 28 | 16.6 | 15.4 | 21.8 | 53.8 | 16.2 | 14.9 |
| Q | 17 | 21.2 | 23.5 | 19.3 | 64.0 | 19.3 | 17.7 |
| R | 19 | 20.8 | 22.4 | 21.7 | 64.8 | 19.6 | 18.0 |
| S | 23 | 23.2 | 23.0 | 17.6 | 63.8 | 19.3 | 17.7 |
| T | 23 | 17.7 | 19.0 | 22.6 | 59.3 | 17.9 | 16.4 |

- **Per library.** From 15.4 M pairs (`MMPB`) to 27.4 M (`MMHA`), with a median of 21.5 M. That is 4.3× to 7.6× per haplotype.
- **Balance between runs.** In runs 429 and 435, every library has 4% to 5% more reads in the second run. In runs 426 and 427, 23 libraries have the same yield in both runs to within 0.3%.
- **`MMLC` is suspect.** It is the 24th library of runs 426 and 427, with 6.9 M pairs in the first and 18.9 M in the second, and nobody knows why. Its index is the same in both runs and its GC and base quality are alike, so nothing in the reads explains it. It may have to be dropped unless a later check can clear it.
- **Missing prefix.** Eight libraries in runs 426 and 427 are named without `MM`: `BA`, `BB`, `GB`, `KB`, `NA`, `NB`, `SA` and `SB`.
- **`MMB`.** This library, in runs 426 and 427, has no letter for the leaf. It was taken for leaf C of branch B (`MMBC`), because leaves A and B of that branch are present under their names and leaf C is not. That was a guess, and read depth after mapping is evidence against it (stage 1, *Every leaf against its branch*). The library is not used (`config/libraries_not_used.tsv`). Its files keep the name `MMBC`.
- **`NA`.** This is a library name (branch N, leaf A). R and pandas read it as a missing value unless told not to.

## Reproducing this note

Run from the repository root on nova, in the `mm_somatic` environment (`environment.yml`). Each of the three passes over the reads takes tens of minutes when the files are not already cached.

```bash
reads=/home/raw_data/MM/2018_short_reads
out=exploration/short_reads                    # gitignored
bind="numactl --cpunodebind=0 --preferred=0"   # keeps jobs on socket 0 of nova; set to "" if not needed
mkdir -p $out

# read count, bases, length, Q20/Q30 and GC of every file
(cd $reads && $bind seqkit stats -a -T -j 16 SN*/*.fastq.gz) > $out/seqkit_stats.tsv

# instrument:run:flowcell:lane and index of every read, counted per R1 file
(cd $reads && ls SN*/*_R1_001.fastq.gz | $bind xargs -P 8 -I{} sh -c \
  'zcat "{}" | awk -v f="{}" -F: "NR%4==1{c[\$1\":\"\$2\":\"\$3\":\"\$4\"\t\"\$10]++} END{for(k in c) print f\"\t\"k\"\t\"c[k]}"') \
  > $out/header_counts.tsv

# checksums
(cd $reads && ls SN*/*.fastq.gz | $bind xargs -P 4 -n 1 md5sum | sort -k2) > $out/md5.txt

# the manifest kept in the repository
(printf 'file\treads\tbases\tQ30_pct\tGC_pct\tmd5\n'
 join -t$'\t' <(tail -n +2 $out/seqkit_stats.tsv | cut -f1,4,5,16,18 | sort) \
              <(awk '{print $2"\t"$1}' $out/md5.txt | sort)) > notes/mm_short_read_files.tsv

# first six bases after position 1, in 100,000 reads of one file
zcat $reads/SN8777_0429_RLanfear_RSB_Eucalyptus_gDNA/MMAA_S1_R1_001.fastq.gz | head -400000 |
  awk 'NR%4==2{print substr($0,2,6)}' | sort | uniq -c | sort -k1,1nr | head
```

The run, library and branch tables above are sums over `notes/mm_short_read_files.tsv`. The stem of each branch and the within-stem distances come from `sample_data.xlsx`.
