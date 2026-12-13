# Meelup Mallee genome summary

Written 2026-12-11. The unassigned contigs arrived on 2026-12-12 and are summarised here; their check is part of stage 1 (`stage_01_genome/`). This describes the files in `raw_data/`, which is not in the repository; the files are identified by the checksums below.

## What is there

The *Eucalyptus* × *phylacis* (Meelup Mallee) genome in four FASTA files: the nuclear genome as two haplotypes, one per parental species, and the two organelle genomes. A fifth file holds the contigs that the assembly left out.

| File | Contents | Size | md5 |
|---|---|---|---|
| `E_phylacis_decipiens_like.scaffolds.fa` | Nuclear haplotype from *E. decipiens* | 550 MB | `d40d5715928737613533eafd2159267a` |
| `E_phylacis_virginea_like.scaffolds.fa` | Nuclear haplotype from *E. virginea* | 507 MB | `bfac9b6e33626bae4e13bf60076f658e` |
| `E_phylacis.pltd.ctg.fasta` | Chloroplast genome | 159 kB | `f598db75bd7b37f3653bd6d231d3e954` |
| `E_phylacis.mito.ctg.fasta` | Mitochondrial genome | 455 kB | `ff5004fc087c90cbb3fb17bcdc0dba5c` |
| `E_phylacis_unassigned_contigs.fa` | The 117 contigs not assigned to a parent; see [Unassigned contigs](#unassigned-contigs) | 9.8 MB | `c99ae5659fee482620dd8e9a888ab507` |
| `unnamed.jpg` | Map of the samples for short-read sequencing; not covered here | 110 kB | `19dd4a2ba4ce08a23f0f42c12463dc31` |

Each nuclear file holds 11 chromosome scaffolds plus unplaced contigs. Both organelle genomes come from the *E. virginea* (maternal) parent. There is no annotation and no read data.

## Background from the assembly manuscript

Everything in this section comes from the unpublished manuscript (`pdfs/Meelup Mallee Genome.pdf`, not in the repository), and was not recomputed here. Assembly code: <https://github.com/jeremiasivan/E_phylacis_Genome_Assembly>.

- **Sample:** the single known clone, a putative F1 hybrid of *E. decipiens* and *E. virginea*.
- **Data:** ONT only (one PromethION FLO-PRO114M flow cell), 34.0 Gbp of reads ≥ 15 kb and Q ≥ 10, about 31× per haplotype.
- **Genome profile:** GenomeScope2 estimates 533.7 Mbp and 4.33% heterozygosity.
- **Assembly:** hifiasm v0.25.0 (`--ont --dual-scaf`), then removal of organellar contigs, haplotigs, rDNA fragments and cross-haplotype duplicates.
- **Parental assignment:** each contig was assigned by alignment identity to the two parental reference genomes and by parent-specific 31-mers. Contigs where the two criteria disagreed or were ambiguous (117 contigs, 10.1 Mbp) were excluded, so they are in none of the files.
- **Scaffolding:** RagTag v2.1.1 against the T2T *E. regnans* genome, so chromosome numbering and orientation follow *E. regnans*.
- **Organelles:** assembled separately with Oatk v1.0 from hifiasm's corrected reads. The chloroplast tree places *E. × phylacis* with *E. virginea*, the likely maternal parent.

| Quality metric (manuscript) | *decipiens*-like | *virginea*-like |
|---|---|---|
| BUSCO complete, eudicotyledons_odb12 (%) | 99.64 | 99.64 |
| BUSCO single-copy / duplicated (%) | 96.40 / 3.24 | 97.22 / 2.42 |
| QV, raw / adjusted | 57.57 / 58.12 | 59.05 / 60.16 |
| Parent-specific k-mers with the expected label (%) | 92.4 | 88.8 |
| Clean opposite-parent blocks ≥ 100 kb | 8 (2.3 Mbp) | 17 (5.4 Mbp) |

Between the two haplotypes the manuscript reports 51.5% syntenic sequence, about 21% unaligned, 11.13 M SNPs, 1.00 M insertions (7.3 Mbp), 0.82 M deletions (7.2 Mbp), and a ~12.5 Mbp inversion at the end of Chr06.

## Setup

```bash
mamba env create -f environment.yml   # seqkit 2.14.0, gfastats 1.3.11, tidk 0.5.0, blast 2.17.0
conda activate mm_somatic
out=exploration/genome_summary        # gitignored
mkdir -p $out
md5sum raw_data/* > $out/md5.txt
```

All commands below are run from the repository root. They take a few minutes in total.

## Nuclear genome

### Assembly statistics

```bash
seqkit stats -a -T raw_data/*.fa > $out/seqkit_stats.tsv
for h in decipiens virginea; do
  fa=raw_data/E_phylacis_${h}_like.scaffolds.fa
  gfastats $fa > $out/gfastats_${h}.txt                            # scaffold, contig and gap summary
  gfastats -b g $fa > $out/gaps_${h}.bed                           # gap coordinates
  seqkit fx2tab -n -l -g -B N -H $fa > $out/per_seq_${h}.tsv       # per-sequence length, GC%, N%
  seqkit grep -n -r -p '^Chr' $fa | seqkit stats -a -T             # chromosomes only
  seqkit grep -n -v -r -p '^Chr' $fa | seqkit stats -a -T          # unplaced only
done
```

| Metric | *decipiens*-like | *virginea*-like |
|---|---|---|
| Sequences | 111 | 82 |
| Total length (bp) | 566,937,098 | 522,192,019 |
| Chromosomes: number, length (bp) | 11, 547,422,051 (96.6%) | 11, 513,891,671 (98.4%) |
| Unplaced: number, length (bp) | 100, 19,515,047 (3.4%) | 71, 8,300,348 (1.6%) |
| Scaffold N50 / L50 | 54,055,999 / 5 | 51,144,739 / 5 |
| Contig N50 (bp) | 39,819,196 | 45,190,885 |
| Largest / smallest sequence (bp) | 65,682,488 / 24,809 | 61,689,065 / 44,039 |
| Gaps: number, total N (bp) | 12, 1,485,495 | 4, 600,509 |
| GC of non-N bases (%) | 39.57 | 39.57 |
| Soft-masked bases | 0 | 0 |

Totals, N50, sequence counts and gaps match Table 2 of the manuscript exactly. Both files are upper-case A/C/G/T/N only, wrapped at 60 bp.

### Chromosomes

Telomere columns give the number of 10 kb windows at the start / end that are telomeric (see Telomeres).

| Chr | *decipiens*-like length (bp) | Gaps | Telomere start / end | *virginea*-like length (bp) | Gaps | Telomere start / end |
|---|---|---|---|---|---|---|
| Chr01 | 43,773,715 | 1 | 3 / 5 | 41,957,528 | 0 | 3 / 7 |
| Chr02 | 54,846,818 | 5 | 3 / 3 | 51,985,287 | 4 | 2 / 8 |
| Chr03 | 56,208,152 | 2 | 3 / 6 | 56,324,520 | 0 | 2 / 7 |
| Chr04 | 38,016,435 | 0 | 3 / 3 | 35,395,541 | 0 | 3 / 3 |
| Chr05 | 62,999,077 | 4 | 3 (internal) / **0** | 59,378,016 | 0 | 3 / 1 |
| Chr06 | 54,055,999 | 0 | 4 / 2 | 51,144,739 | 0 | 4 / 3 |
| Chr07 | 51,317,226 | 0 | 3 / 5 | 45,190,885 | 0 | 3 / 4 |
| Chr08 | 65,682,488 | 0 | 3 / 3 | 61,689,065 | 0 | 4 / 3 |
| Chr09 | 39,819,196 | 0 | 2 / 3 | 36,556,964 | 0 | 3 / 7 |
| Chr10 | 38,505,927 | 0 | 3 / 4 | 34,622,961 | 0 | 4 / 5 |
| Chr11 | 42,197,018 | 0 | 6 / **0** | 39,646,165 | 0 | 4 / 3 |

Every *decipiens*-like chromosome is longer than its *virginea*-like partner except Chr03. Chromosome GC ranges from 39.3% to 39.9% in both haplotypes.

### Gaps

Coordinates are 0-based, half-open (BED).

| Haplotype | Chr | Start | End | Length (bp) |
|---|---|---|---|---|
| *decipiens*-like | Chr01 | 29,900,735 | 29,900,835 | 100 |
| | Chr02 | 20,390,589 | 20,390,689 | 100 |
| | Chr02 | 20,465,396 | 20,465,496 | 100 |
| | Chr02 | 20,570,593 | 20,570,693 | 100 |
| | Chr02 | 20,640,104 | 20,640,204 | 100 |
| | Chr02 | 51,347,687 | 51,347,787 | 100 |
| | Chr03 | 31,240,739 | 31,240,839 | 100 |
| | Chr03 | 31,335,995 | 31,336,095 | 100 |
| | Chr05 | 70,166 | 90,225 | 20,059 |
| | Chr05 | 57,945,128 | 57,945,228 | 100 |
| | Chr05 | 60,943,432 | 62,033,945 | 1,090,513 |
| | Chr05 | 62,452,533 | 62,826,556 | 374,023 |
| *virginea*-like | Chr02 | 17,294,200 | 17,894,409 | 600,209 |
| | Chr02 | 18,263,728 | 18,263,828 | 100 |
| | Chr02 | 18,330,524 | 18,330,624 | 100 |
| | Chr02 | 18,392,075 | 18,392,175 | 100 |

All gaps are in chromosomes; no unplaced contig contains N.

Ten of the sixteen gaps are RagTag joins, by inference from the manuscript's contig counts (its Tables S3 and S4): five in *decipiens*-like Chr02, two in Chr03, and the three 100 bp gaps in *virginea*-like Chr02. The other six lie inside sequences the manuscript counts as single contigs, so they presumably come from hifiasm `--dual-scaf`.

### Telomeres

```bash
for h in decipiens virginea; do
  tidk search -s AAACCCT -w 10000 -o tidk_${h} -d $out raw_data/E_phylacis_${h}_like.scaffolds.fa
  awk '$3 >= 100 || $4 >= 100' $out/tidk_${h}_telomeric_repeat_windows.tsv   # telomeric windows
done
```

A window is called telomeric if it has ≥ 100 copies of the motif on either strand, the threshold used in the manuscript. The final window of each sequence is shorter than 10 kb.

- ***virginea*-like:** all 22 chromosome ends are telomeric, and no unplaced contig is.
- ***decipiens*-like:** 20 of 22 ends are telomeric. Chr05 and Chr11 have no telomere at their end.
- ***decipiens*-like Chr05 start:** the telomere array sits at 90–120 kb, not at the first base. It is preceded by 70 kb of sequence and the 20 kb gap.
- **Unplaced *decipiens*-like contigs with a telomere array:** `h2tg000022l` (1.85 Mbp, array at its end), `h1tg000050l` (0.89 Mbp, at its start) and `h1tg000357l_RagTag` (82 kb, at its start). These are candidates for the two missing ends. The duplicate check of stage 1 (13 December 2026, `stage_01_genome/README.md`) adds two facts, and no more than that has been tested:
  - `h1tg000050l` lies whole inside `h2tg000022l` (bases 932,412–1,818,953, opposite strand), so the two are one end assembled twice.
  - The first 260 kb of `h2tg000022l` repeat Chr05 at 57,688,469–57,945,128 at 99.98% identity. That stretch ends at the 100 bp gap of Chr05 (table above), about 5 Mbp before the end of the chromosome.
- Arrays span roughly 10–80 kb per end, and all are in the expected orientation (`AAACCCT` at starts, `AGGGTTT` at ends).

### Unplaced contigs

- **Names:** hifiasm contig IDs (`h1tg…`/`h2tg…`), and both prefixes occur in both files because hifiasm's haplotype labels are arbitrary with respect to parent.
- ***decipiens*-like:** 100 contigs, 24,809 bp to 6,681,314 bp, N50 1.31 Mbp. Three exceed 1 Mbp and 22 exceed 100 kb.
- ***virginea*-like:** 71 contigs, 44,039 bp to 732,536 bp, N50 123 kb. Twenty exceed 100 kb.
- **GC:** 34.7–42.8% and 35.4–43.9%, respectively.
- **Three names lack the `_RagTag` suffix:** `h2tg000022l` and `h1tg000050l` (*decipiens*-like), and `h1tg000013l_head` (*virginea*-like, 360 kb). The manuscript does not explain these names.

## Organelle genomes

```bash
pt=raw_data/E_phylacis.pltd.ctg.fasta
mt=raw_data/E_phylacis.mito.ctg.fasta
fmt='6 qseqid sseqid pident length qstart qend sstart send sstrand evalue'
seqkit stats -a -T $pt $mt > $out/seqkit_stats_organelles.tsv
seqkit fx2tab -n -i -l -g -B N -H $pt $mt > $out/per_seq_organelles.tsv
blastn -task megablast -query $pt -subject $pt -outfmt "$fmt" -evalue 1e-20 > $out/blast_pltd_self.tsv      # inverted repeat
blastn -task megablast -query $mt -subject $mt -outfmt "$fmt" -evalue 1e-20 > $out/blast_mito_self.tsv      # mitochondrial repeats
blastn -task megablast -query $mt -subject $pt -outfmt "$fmt" -evalue 1e-20 > $out/blast_mito_vs_pltd.tsv   # shared sequence
```

| Genome | Sequence | Length (bp) | Topology | GC (%) |
|---|---|---|---|---|
| Chloroplast | `ctg000001c` | 160,190 | circular | 36.85 |
| Mitochondrion | `ctg000001l` | 355,146 | linear | 45.07 |
| | `ctg000002l` | 23,355 | linear | 44.66 |
| | `ctg000003c` | 79,427 | circular | 45.15 |
| | total | 457,928 | | 45.06 |

Lengths and topologies match the manuscript. Both files are upper-case A/C/G/T with no N, wrapped at 60 bp. Topology comes from the Oatk header (`circular=true/false`).

**Chloroplast structure** (1-based coordinates), from the self-alignment:

| Region | Start | End | Length (bp) |
|---|---|---|---|
| Large single copy | 1 | 89,693 | 89,693 |
| Inverted repeat, copy 1 | 89,694 | 115,737 | 26,044 |
| Small single copy | 115,738 | 134,146 | 18,409 |
| Inverted repeat, copy 2 | 134,147 | 160,190 | 26,044 |

The two inverted-repeat copies are 100% identical.

**Mitochondrial repeats** of ≥ 1 kb are all within `ctg000001l`; the three contigs share no hit ≥ 1 kb with each other.

| Length (bp) | Copy 1 | Copy 2 | Orientation | Identity (%) |
|---|---|---|---|---|
| 8,998 | 149,773–158,770 | 270,415–279,411 | direct | 99.98 |
| 1,421 | 938–2,358 | 258,964–260,384 | inverted | 100 |
| 1,160 | 1–1,160 | 65,693–66,852 | direct | 99.83 |

**Chloroplast-derived sequence in the mitochondrion:** four segments of `ctg000001l` match the chloroplast over ≥ 1 kb: 2,609 bp (93.2%), 1,695 bp (100%), 1,206 bp (100%) and 1,019 bp (99.5%).

### Organelle-like sequence in the nuclear files

```bash
for h in decipiens virginea; do
  makeblastdb -in raw_data/E_phylacis_${h}_like.scaffolds.fa -dbtype nucl -out $out/blastdb_${h}
  for o in pltd mito; do
    blastn -task megablast -query raw_data/E_phylacis.${o}.ctg.fasta -db $out/blastdb_${h} \
      -outfmt "$fmt" -evalue 1e-20 -num_threads 16 > $out/blast_${o}_vs_${h}.tsv
    awk '$4 >= 1000' $out/blast_${o}_vs_${h}.tsv | wc -l               # hits >= 1 kb
    awk '$4 >= 1000 && $3 >= 99' $out/blast_${o}_vs_${h}.tsv | wc -l   # ... at >= 99% identity
    sort -k4,4nr $out/blast_${o}_vs_${h}.tsv | head -1                 # longest hit
  done
done
```

| | *decipiens*-like | *virginea*-like |
|---|---|---|
| Chloroplast hits ≥ 1 kb | 131 | 109 |
| … at ≥ 99% identity | 5 | 0 |
| Longest chloroplast hit | 10,085 bp, 98.7%, Chr01 at 30.56 Mbp | 37,062 bp, 97.7%, Chr06 at 21.92–21.96 Mbp |
| Mitochondrial hits ≥ 1 kb | 56 | 69 |
| … at ≥ 99% identity | 6 | 8 |
| Longest mitochondrial hit | 11,200 bp, 99.3%, Chr03 at 53.16–53.17 Mbp | 14,931 bp, 97.6%, Chr04 at 16.61–16.62 Mbp |

- Counts are BLAST hits, not loci: a nuclear locus matching the chloroplast inverted repeat is counted once per copy.
- No nuclear sequence is mostly organellar. The most affected is the unplaced *virginea*-like contig `h1tg000069l_RagTag` (122.5 kb), at most a third of which is mitochondrion-like, mostly at 87–94% identity.

## Unassigned contigs

Added 2026-12-12. `E_phylacis_unassigned_contigs.fa` holds the 117 contigs that the manuscript could not assign to a parent: 10,123,330 bp, 30,917 bp to 593,056 bp each. They were checked as the first part of stage 1. The method, the commands and the full results are in [`stage_01_genome/`](../stage_01_genome/), and every contig is listed with its group in [`unassigned_contigs.tsv`](../stage_01_genome/report_files/unassigned_contigs.tsv).

| Group | Contigs | Length (bp) | GC (%) | 21-mers also in the assembly (%) |
|---|---|---|---|---|
| Copy of sequence already in a haplotype file | 106 | 8,742,580 | 36.3–42.1 | 99.8–100 |
| Copy of lower quality (`h1tg000311l`) | 1 | 217,880 | 40.8 | 97.8 |
| rDNA array (`h1tg000095l`) | 1 | 593,056 | 54.7 | 80.9 |
| Telomere array (`h1tg000388l`) | 1 | 35,155 | 42.9 | 100 |
| Another organism: seven nuclear contigs and a mitochondrial genome | 8 | 534,659 | 55.0–55.5 and 30.7 | 0.1–0.7 |

- **Copies:** each of the 106 is matched from its first base to its last by one stretch of one haplotype (59 *decipiens*-like, 47 *virginea*-like), with 1 to 20 differences. They are second assemblies of stretches that are already in the files.
- **Not copies:** an array of 45S rDNA units, 35 kb of telomere repeat, and eight contigs of another organism that is also in the short reads of every library looked at. BLAST against NCBI's `core_nt` places it in the fungal order Mycosphaerellales, with no close relative in the database (best matches 70–87% identical; `stage_01_genome/README.md`).
- **In the mapping reference:** the ten contigs that are not copies. The 107 copies are left out.

## Things to know before using these files

```bash
seqkit seq -n -i raw_data/*.fa raw_data/*.fasta | sort | uniq -d   # names present in more than one file
cat raw_data/*.fa raw_data/*.fasta | seqkit rmdup -s > /dev/null   # reports identical sequences
```

- **Name collision:** `Chr01_RagTag` to `Chr11_RagTag` occur in both nuclear files, so sequences must be renamed before the files are combined into one reference. All other names are unique, and no sequence is duplicated across the four files.
- **Organelle names:** `ctg000001l` (mitochondrion) and `ctg000001c` (chloroplast) differ only in their last letter. The header lines also carry tab-separated Oatk metadata after the name.
- **Unassigned contigs:** 107 of the 117 (8.96 Mbp) are second copies of sequence that is already in the two haplotype files. Adding them to a mapping reference would give the reads from those stretches of chromosome two equally good targets. The other ten are an rDNA array, a telomere array and eight contigs from another organism (see [Unassigned contigs](#unassigned-contigs)).
- **Unplaced contigs:** 167 of the 171 (19.06 of 27.82 Mbp) are duplicates too: at least 90% of each is matched by a chromosome or by a longer contig at 99% identity or more. 155 repeat a chromosome of their own haplotype, 11 a chromosome of the other haplotype and one another unplaced contig. The four that are not are `h2tg000013l_RagTag` (6.68 Mbp), `h2tg000022l` (1.85 Mbp) and `h1tg000357l_RagTag` (82 kb) in the *decipiens*-like file, and `h1tg000089l_RagTag` (140 kb) in the *virginea*-like file. Method and tables: `stage_01_genome/README.md`, *Duplicate contigs*.
- **No repeat masking** of any kind.
- **Sequence that is not unique across the files:** the two chloroplast inverted-repeat copies, the chloroplast-derived segments in the mitochondrion, and the near-identical organelle-like insertions in the nuclear haplotypes.
- **Least reliable nuclear regions:** the last ~5 Mbp of *decipiens*-like Chr05 (three gaps totalling 1.46 Mbp, no telomere), and Chr02 at about 17–21 Mbp in both haplotypes (a cluster of gaps and 60–370 kb contigs).
