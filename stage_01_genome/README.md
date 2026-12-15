# Stage 1: Genome

Status on 15 December 2026: the stage is closed, and every part of it has been run. The contigs outside the chromosomes have been checked, and the duplicates among them left out of the reference. The three libraries of one branch have been mapped as a probe. With their depth, the stretches that the reference holds more often or less often than the tree have been found, and each has been masked or listed as not to be used. The mapping reference is built, all 48 libraries are mapped to it, and the mapping has been checked. One library is no longer used. The reads that did not map have been assembled into decoys, and all libraries have been mapped a second time, to the reference with the decoys. The decoys have been named. Where the reads disagree with the reference has been measured, read by read and position by position. The reference has been corrected at 79,527 sites, by a rule decided on 15 December 2026 (*The reference, corrected*). All libraries have been mapped a third time, to the corrected reference, and that mapping has been checked. The lists of stretches have been moved to its positions, and the mask for the later stages is written (*The third mapping*). The rule of the correction has been applied to the third mapping once more, and every library has been checked against the sites that are private to a branch (*Libraries that are watched*). What the later stages take from this stage is listed in *What the stage hands on*.

## Summary

- **Most contigs outside the chromosomes are duplicates.** 274 of the 288 contigs that are not chromosomes (28.02 of 37.94 Mbp) repeat sequence that the reference already has. They are 107 of the 117 contigs that the assembly could not assign to a parent, and 167 of the 171 unplaced contigs inside the two haplotype files.
- **One rule decides, for every contig alike.** A contig is a duplicate if at least 90% of it is matched by one other sequence of the reference at 99% identity or more. The answer does not hang on these two numbers: no contig is between 61% and 94% matched.
- **The duplicates stay out of the mapping reference.** With them in, the reads from 28 Mbp would have two equally good places to map, and those stretches would be lost to the analysis for no reason.
- **Fourteen contigs are not duplicates and stay in:** four unplaced contigs (8.75 Mbp, of which one of 6.68 Mbp and one of 1.85 Mbp), an array of rDNA units (0.59 Mbp), an array of telomere repeats (35 kb), and eight contigs of another organism (0.53 Mbp).
- **The other organism is in the leaves, not only in the assembly.** Its contigs are found in the short reads of all eight libraries screened, at a depth of 0.2× to 1.8×, where the plant's own sequence is at about 10× on the same measure. It has a nuclear genome at 55% GC and its own mitochondrial genome.
- **It is a fungus of the order Mycosphaerellales.** In BLAST searches against NCBI's `core_nt`, the best match of all eight contigs is a fungus of this order, which holds many leaf fungi of eucalypts. No species in the database is close (70–87% identity), so the species and even the family stay open.
- **Nothing else outside the chromosomes is foreign.** All 288 contigs that are not in a chromosome (the 117, and the 171 unplaced contigs inside the two haplotype files) were searched against `core_nt` in 10 kb windows. The search picks out the eight fungal contigs, window by window, and nothing else. 2.6 Mbp of the unplaced contigs match nothing in the database, but share their 21-mers with the chromosomes, so they are the plant's own.
- **16 stretches of the reference are masked: 7,132,368 bp, 0.67% of the nuclear genome.** The reference held each of them twice and the tree has it once, so their reads had two equally good places to map. Most of it is 2.6 Mbp inside the *decipiens*-like chromosome 3 and 3.7 Mbp at the two ends of the *decipiens*-like chromosome 5, which are copies of the *virginea*-like chromosomes (*Copy number*).
- **13,619,377 bp more (1.28%) are excluded from calling** and stay in the reference: near-identical stretches that the tree really has twice, arrays of repeats, and runs of odd depth.
- **Written rules decide both,** from alignments of the reference to itself and from the read depth of one branch, mapped as a probe. No rule names a sequence or a position, so the stage can be run again on a new version of the assembly (*How to re-run with a new genome*).
- **The mapping reference** is the 22 chromosomes, the chloroplast, the mitochondrion, these fourteen contigs and PhiX, with the masked stretches replaced by N: 41 sequences, 1,071,851,498 bp, of which 9,321,448 are N.
- **All 48 libraries are mapped to it,** and no read was lost. A median of 99.44% of a library's reads map. Depth per branch is 15.4× on each haplotype (*Mapping all libraries*).
- **The masking did what it was for.** The copies that stay went from 0.55 to 1.03 of single-copy depth, and from 0.01 to 0.88 for reads at mapping quality 30 or more.
- **Branches differ in the number of copies at seven large stretches,** and the same groups of branches come up each time: A with D; G, H and P; K with Q; L, R, S and T; N with O. One is a deletion of about 100 kb that L, R, S and T share. This is the first signal of how the stems are related.
- **One library is not used.** Its files are labelled `MMB`, without a leaf letter, and it had been taken for the third leaf of branch B. At these stretches it has the copy numbers of L, R, S and T, not of B. Branch B has two libraries.
- **1,084,264 bp are added to the stretches that are not used,** from the depth of all libraries. That brought the stretches excluded from calling to 14,703,641 bp (1.37%).
- **0.82% of the reads did not map** (16.9 million). Two thirds of them are in pairs of which neither end mapped, and five libraries hold half of those pairs (*Decoys from the reads that did not map*).
- **They were assembled into 92,020 decoys, 106.9 Mbp.** None of the contigs copies the plant's genome. Most of the sequence comes from four libraries, MMQB above all.
- **With the decoys in the reference, 0.48% of the reads do not map.** 7.7 million reads are on a decoy. In the library with most, the unmapped reads fell from 4.45% to 2.26%.
- **The decoys took nothing from the plant.** Of 2,059 million reads, 579,921 moved from the reference to a decoy. None of them had mapped as the plant's own reads do, and two had mapped well. Depth on the chromosomes changed by 0.014% at most in a library, and every check of the first mapping gives the same result on the second.
- **14 stretches on the haplotypes lost depth to the decoys and are no longer used** (rule E7). That adds 11,000 bp: 14,714,641 bp (1.37%) are now excluded from calling.
- **35 of the decoys are sequencing adapter,** from read pairs with no insert. One library has most of them (MMNC, 1.5% of its reads). They stay in, and the decoys take them.
- **Most decoys are fungal.** 34% of their bases match fungi, at a median identity of 79%, and 63% match nothing. Of the long decoys that match nothing in the first search, three quarters are fungi by a second, more sensitive one. The main fungus is the organism of the eight contigs. It is in nearly every library, and its rRNA genes are closest to *Phaeothecoidea*, of the order Mycosphaerellales (*What the decoys are*).
- **How much of it a leaf carries follows its branch.** The leaves of branches E and N have 5 to 11 fungal reads per million, those of branch Q 5,469 to 12,054. Three libraries carry something of their own: MMSC other fungi, MMJC an insect whose best matches are parasitoid wasps, and MMAC one whose best matches are whiteflies.
- **No decoy is sequence of the tree that the assembly lacks.** None has reads from every library, evenly, at the depth of the plant.
- **What still does not map is of two kinds.** 6.0 million reads are second reads of poor quality whose mate maps: the plant's own, failed on the sequencer. 3.7 million are in pairs of which neither end maps. In a sample of those, 93% match nothing in the database and have the GC content of the decoys, and about 1% are human DNA, which is in 42 of the 48 libraries. No human genome is added as a decoy (*What still does not map*).
- **Duplicates.** 2.6% of read pairs are copies of another pair. Most are made within a sequencing run. 0.44% were already in the tube, which does not settle whether the libraries are PCR-free. At most 0.16% of a library's read pairs come from another library of its run.
- **Where the reads disagree with the reference has been measured** (*Where the reads disagree with the genome*). Every cutoff that the correction and the calling need is shown as a curve against what it keeps or changes. The cutoffs of the correction were decided from these curves. Those of the calling are left for stage 2 (*What the stage hands on*).
- **Mapping quality, pairing and clipping together keep 90.3% of the reads.** Mapping quality decides most, and in steps: cutoffs of 1, 30 and 60 keep 95.0%, 92.1% and 79.7%. 97.8% of the reads have no clipped base. The clipped ones are 2.4% of the reads and bring errors far out of proportion.
- **The reference has very few wrong bases.** In the 975 Mbp of normal depth, 115 substitutions have 90% or more of the reads against the reference.
- **Its errors are runs of one base that are a base short,** the known weakness of Nanopore reads. At 145,523 runs most reads show another length, nearly always a longer one: a fifth of all runs of 10 bases, and half of all runs of 12.
- **No single cutoff on the share of reads fits those runs,** because short reads lose bases in long runs too. At a run of 9 that is wrong in the reference, 97% of the reads agree on the longer run. At a run of 11 it is 90%, and at 14 it is 79%.
- **The k-mers of the reads say the same without any mapping.** They confirm the wrong bases, and the runs of 9 to 12 at any share from 50% up. From 14 bases they cannot tell. By Merqury the reference has a quality value of 56.3, a measure that does not see the short runs.
- **14,275 sites differ cleanly among branches,** and they are found here without a caller. They fall into the groups of branches that the changes in copy number gave. At 2,444 of them the reference has the allele of a minority of the branches, with groups that exclude each other: the reference is not the image of one stem. By the base changes, the reference has the mutated base at those sites.
- **The disagreements are spread evenly** over the 22 chromosomes and along them. There is no region to set aside.
- **The organelles have no wrong base, and the same short runs.** At 5,000 to 60,000 reads, the share of the reads that agree at a wrong run is what it is at 230 reads: it is the reads' error, and not a lack of depth. The mitochondrion differs among branches at 16 sites, mostly in the groups of the chromosomes. The chloroplast differs at none.
- **The reference is corrected at 79,527 sites** (*The reference, corrected*). A site is changed if at least 90% of the reads do not show the reference, at least 50% agree on one alternative, and its depth is between a quarter and double the usual depth. Length changes in short repeats are left as they are. It is one rule for every kind of change, and for the organelles.
- **Nearly all changes make a run of one base longer.** 78,935 are length changes in runs of one base, 421 are other insertions and deletions, and 171 are substitutions. The reference is 133,338 bp longer.
- **The changes are spread evenly:** 69 to 84 per Mbp on every chromosome. The chloroplast has 10 and the mitochondrion 9.
- **Everything about the correction is inferred from the reads.** A change is a site at which the reads pass the rule. Where stems differ, the corrected reference has the allele that most sampled stems show: at 71 of the 171 substitutions, one or two branches keep the old base.
- **The new reference was checked three ways.** The changes were made a second time in separate code, with the same result. The chain file, which moves positions from the old reference to the new one, was tested with liftOver on 1.2 million positions. And the k-mers of the reads fit the new reference better: the quality value by Merqury went from 56.3 to 58.0, and more than a third of the runs of k-mers that the reads rarely have are gone.
- **The lower limit on depth was lowered from a half to a quarter** after a first run. At half, 9,462 sites that pass both shares were left, most of them runs in ordinary sequence: beside a run fewer reads are counted, so these sites have a median depth of 0.74 of the usual depth. At a quarter, 675 are left (*The lower limit on depth*).
- **200 changes lie beside a site that was left,** within 20 bases, although at least half of the reads do not show the reference there either. At 19 changes the new sequence has a k-mer that no read has, and all 19 are of that sort. They are left as they are, and judged when the calls are made.
- **Changes in long runs cannot be checked.** 8,060 changes are in runs of 14 bases or more, which the k-mers cannot judge. 722 of them make the run shorter, the direction of the short reads' own error, among them 79 of the 82 in runs of 20 bases or more.
- **All libraries are mapped a third time, to the corrected reference** (*The third mapping*). No read was lost. Every library maps slightly better than before the correction: mismatches fell from a median of 0.319 to 0.312 per 100 mapped bases. Depth and every depth check are as they were.
- **The mask is 21,971,814 bp, 2.05% of the haplotypes' sequences.** No somatic mutation is called in it. It is the 16 masked stretches (7,132,368 bp) and the excluded stretches (14,854,629 bp), in positions of the corrected reference. The three rules that read a mapping were applied to the third mapping once more, which added 127,018 bp.
- **No change is undone by the third mapping, and a second correction would change 469 sites.** With the rule applied to the third mapping, none of the 79,527 changes has 90% or more of the reads against the new sequence, and at 58% of them under 10% of the reads disagree. 469 other sites pass the rule now: 375 runs of one base close to the cutoff, and 83 substitutions beside a change. They are left.
- **Three libraries are watched** (*Libraries that are watched*). MMBC is not used: it has the reads of L or R. MMGA holds reads of branch O, about a tenth of its reads. MMEA differs from the other leaves of E in depth at three stretches, and its reads are those of E. MMGA and MMEA stay in their branches.
- **The stage is closed.** The read filters for calling, repeats, and the limits on depth at a site are left for stage 2 (*What the stage hands on*).

## What this stage does

| Part | Target | What | Status |
|---|---|---|---|
| Left-out contigs | `contigs` | Sorts the 117 unassigned contigs into groups, and screens the short reads of eight libraries for them | Run, 12 December 2026 |
| Duplicate contigs | `duplicates` | Aligns all 288 contigs outside the chromosomes to the chromosomes, the organelles and each other, and marks those that repeat sequence the reference already has | Run, 13 December 2026 |
| Unmasked reference | `unmasked` | Joins the haplotypes, the organelles, the unassigned contigs and PhiX into one FASTA file, without the duplicates, and checks that the 21-mers of what was left out are still in it | Run, 13 December 2026 |
| Probe | `probe` | Maps the three leaves of one branch to the unmasked reference, for read depth | Run, 13 December 2026 |
| Copy number | `copies` | Finds the stretches that the reference holds more often or less often than the tree, and applies the rules that mask them or exclude them from calling | Run, 13 December 2026 |
| Mapping reference | `reference` | Replaces the masked stretches by N, and checks the result | Run, 13 December 2026 |
| Mapping | `mapping` | Maps the trimmed reads of stage 0 to the mapping reference with bwa-mem2, marks duplicates, and measures depth | Run, 13 December 2026 |
| Mapping, checked | `mapping_report` | What each library and each branch gave, depth on the masked reference, branches and leaves against each other, what is added to the stretches that are not used, and where the duplicates come from | Run, 13 December 2026 |
| Reads that did not map | `unmapped_reads` | Collects from the mapping the read pairs with an end that did not map | Run, 13 December 2026 |
| Assemblies | `unmapped_assembly` | Assembles them two ways, and maps the collected reads back to the contigs | Run, 13 December 2026 |
| Contigs, described | `unmapped_describe` | One row per contig, the tests for copies of the reference, and the rule for decoys | Run, 14 December 2026 |
| Reference with decoys | `decoy_reference` | Adds the decoys to the mapping reference | Run, 13 December 2026 |
| Trial | `decoy_trial` | Maps two libraries to it and compares them with the first mapping | Run, 13 December 2026 |
| Mapping with decoys | `mapping_decoys` | Maps all libraries to the reference with decoys, with the rules of `mapping` | Run, 14 December 2026 |
| Mapping with decoys, checked | `mapping_decoys_report` | What the decoys changed, read by read and window by window, what that adds to the stretches that are not used, and the checks of `mapping_report` again | Run, 14 December 2026 |
| Naming the decoys | `unmapped_names` | Searches the contigs against `core_nt` and the fungal rRNA databases, gives each a class, and counts the reads of every library on each class | Run, 14 December 2026 |
| What still does not map | `unmapped_left` | Searches a sample of the reads that do not map to the reference with decoys against `core_nt`, and measures the base quality of the reads that did not map while their mate did | Run, 14 December 2026 |
| Reads, tallied | `read_classes` | Tallies every alignment of the mapping with decoys by everything a read filter could use, and every position where clipped reads pile up. Nothing is filtered | Run, 14 December 2026 |
| Pileups | `pileups` | `bcftools mpileup` with the reads of each branch as one sample: on the whole nuclear genome under one setting of the read filters, and on a quarter of it under seventeen others | Run, 14 December 2026 |
| Sites | `disagreement_sites` | The positions where the reads disagree with the reference: kind, share of the reads, what each branch says, depth, and the count at every cutoff | Run, 15 December 2026 |
| Organelles | `organelles` | The same for the chloroplast and the mitochondrion, with their own depth limit, on all read pairs and on random shares of them | Run, 15 December 2026 |
| K-mers | `kmers` | A check that does not go through the mapping: the 21-mers of all reads against the reference (meryl, Merqury, Merfin) | Run, 15 December 2026 |
| Pileups for the correction | `correction_pileups` | `bcftools mpileup` on the whole of the two haplotypes and on the organelles, with the reads that the rule of the correction counts | Run, 15 December 2026 |
| Correction | `correction` | Applies the rule, makes the changes, writes the chain file, and checks the corrected reference: against a second making of the changes, with liftOver, and with the k-mers of the reads | Run, 15 December 2026 |
| Mapping to the corrected reference | `mapping_corrected` | Maps all libraries to the corrected reference, with the rules of `mapping` | Run, 15 December 2026 |
| Lists, moved | `lists_corrected` | Moves the masked and the excluded stretches to the positions of the corrected reference with liftOver, and checks them against the reference itself | Run, 15 December 2026 |
| Third mapping, checked | `mapping_corrected_report` | The checks of `mapping_report` on the third mapping, and every table against that of the second mapping | Run, 15 December 2026 |
| Mask | `mask` | Applies the three rules that read a mapping to the third mapping, and writes the mask that the later stages start from | Run, 15 December 2026 |
| Recount | `correction_recount` | Applies the rule of the correction to the third mapping: what the reads show now at the changes, and what a second correction would change. It changes nothing | Run, 15 December 2026 |
| Libraries, checked | `library_check` | Counts the reads of every library at sites that are private to a branch, and writes the table of the libraries that are watched | Run, 15 December 2026 |
| BLAST databases | `blast_db_check` | Fetches NCBI's `core_nt` and five small BLAST databases (319 GB), and compares every file with the published copy | Run, 12 December 2026 |
| Naming the other organism | `blast_contigs` | Searches the eight contigs of the other organism against `core_nt` and against the mitochondrial reference genomes, and looks up the class, order and family of what they match | Run, 12 December 2026 |
| Unplaced contigs | `blast_unplaced` | Searches the 171 unplaced contigs of the two haplotypes against `core_nt` in 10 kb windows, to see whether any of them is not plant | Run, 12 December 2026 |
| Unassigned contigs | `blast_unassigned` | The same search for all 117 unassigned contigs, and one table of all 288 contigs outside the chromosomes | Run, 12 December 2026 |

The first fifteen parts build on each other and are run in this order. The naming of the decoys, the part on what still does not map and the four BLAST parts describe sequence that is not the plant's, and do not change the reference. The five parts from `read_classes` to `kmers` measure where the reads disagree with the reference. They read the alignments of the mapping with decoys and change nothing. `correction_pileups` and `correction` make the corrected reference from the same alignments, and `mapping_corrected` maps all libraries to it. The five parts from `lists_corrected` to `library_check` check that mapping, write the mask and close the stage.

The stage was closed on 15 December 2026. Masking repeats was planned as its last part and is now part of stage 2 (*What the stage hands on*).

**Background.** The genome of the Meelup Mallee was assembled from Nanopore reads into two *haplotypes*, one from each parent species: the *decipiens*-like haplotype (`dec`) and the *virginea*-like haplotype (`vir`). Each has 11 chromosomes and some unplaced contigs. 117 contigs could not be assigned to either parent and were left out of both (*unassigned contigs*). We expected them to be sequence that is missing from the haplotypes, and planned to add them to the mapping reference as *decoys*: sequences that are not analysed, but give reads from them a correct place to map, so that those reads are not forced onto a chromosome. This stage first checks what the 117 contigs are.

## How to reproduce it

Everything is run from the top folder of the repository. To run the stage on a new version of the assembly, see *How to re-run with a new genome* near the end of this report.

```bash
# once: the software
mamba env create -f environment.yml
conda activate mm_somatic

# the left-out contigs: 25 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 contigs

# the duplicate contigs: 8 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 duplicates

# the unmasked reference: 5 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 unmasked

# the probe, three libraries mapped to the unmasked reference: 20 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 probe --config 'threads={"bwa": 16, "sort": 4, "samtools": 8}'

# the copies, what is masked and what is excluded: 12 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 copies

# the mapping reference: 4 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 reference

# all libraries mapped to the mapping reference: 291 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 mapping --config 'threads={"bwa": 20, "sort": 4, "samtools": 8}'

# the mapping, checked: 152 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 mapping_report

# the reads that did not map, collected: 50 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 unmapped_reads

# the two assemblies, and the reads mapped back to them: 103 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 unmapped_assembly

# the contigs described, and the rule for decoys: 20 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 unmapped_describe

# the reference with decoys: 4 jobs
snakemake -s stage_01_genome/Snakefile --cores 28 decoy_reference

# two libraries mapped to it and compared: 21 jobs
snakemake -s stage_01_genome/Snakefile --cores 28 decoy_trial --config 'threads={"bwa": 20, "sort": 4, "samtools": 8}'

# all libraries mapped to the reference with decoys: 278 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 mapping_decoys --config 'threads={"bwa": 20, "sort": 4, "samtools": 8}'

# the mapping with decoys, checked: 100 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 mapping_decoys_report

# what the decoys are, by BLAST (needs the BLAST databases): 60 jobs
snakemake -s stage_01_genome/Snakefile --cores 32 unmapped_names

# what still does not map, a sample searched (needs the BLAST databases): 102 jobs
snakemake -s stage_01_genome/Snakefile --cores 32 unmapped_left

# every alignment tallied, and the positions where clipped reads pile up: 51 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 read_classes

# the pileups, central setting on the whole genome and seventeen others on a quarter: 3,654 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 --resources merge=8 pileups

# the sites, described: 7 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 disagreement_sites

# the organelles: 12 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 --resources merge=1 organelles

# the k-mers of the reads against the reference, with its own software: 58 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 kmers --sdm conda

# the pileups for the correction, the two haplotypes and the organelles: 1,165 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 --resources merge=8 correction_pileups

# the corrected reference, the chain file and the checks, with their own software: 16 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 correction --sdm conda

# all libraries mapped to the corrected reference: 291 jobs
snakemake -s stage_01_genome/Snakefile --cores 48 mapping_corrected --config 'threads={"bwa": 20, "sort": 4, "samtools": 8}'

# the masked and the excluded stretches moved to the corrected reference, with liftOver: 7 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 lists_corrected --sdm conda

# the third mapping, checked, and set against the second: 12 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 mapping_corrected_report --sdm conda

# the mask for the later stages: 2 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 mask

# the rule of the correction applied to the third mapping: 1,171 jobs
snakemake -s stage_01_genome/Snakefile --cores 24 correction_recount --resources merge=6

# every library at the sites that are private to a branch, and the libraries that are watched: 6 jobs
snakemake -s stage_01_genome/Snakefile --cores 2 library_check

# local BLAST databases, 319 GB: 2 jobs
snakemake -s stage_01_genome/Snakefile --cores 8 blast_db_check

# BLAST of the eight contigs of the other organism: 7 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 blast_contigs

# BLAST of the 171 unplaced contigs of the two haplotypes: 6 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 blast_unplaced

# BLAST of the 117 unassigned contigs, and the table of all 288 contigs: 7 jobs
snakemake -s stage_01_genome/Snakefile --cores 40 blast_unassigned
```

- **Job counts** are for the commands run in this order. A command also runs any earlier step that it needs and that has not been run.
- **The probe's thread setting** lets two mapping jobs run at once on 40 cores. The default in `config.yaml` (22 threads for bwa-mem2) is for the mapping of all libraries on 52 cores; on 48 cores it was run with 20, which again gives two mapping jobs at once. The number of threads does not change the result. On the command line the target comes before `--config`.
- **On our server** each command is prefixed with `numactl --physcpubind=48-87 --preferred=0`, which holds it to 40 cores of one CPU socket, and the three mapping commands, the two of the correction and the five that close the stage with `numactl --cpunodebind=0 --preferred=0`.
- **`--resources merge=8`** lets at most eight jobs read the CRAM files of all libraries at once. Each of them merges the alignments of one 2 Mbp chunk, and every setting of the read filters then reads that one file.
- **The `kmers` and `correction` targets build their software themselves** (`--sdm conda`): both from `stage_01_genome/envs/kmers.yaml`, and `correction` also from `stage_01_genome/envs/liftover.yaml`. `lists_corrected` and `mapping_corrected_report` use liftOver from the same file. On the command line the target comes before `--sdm` and before `--resources`.
- **`correction_pileups` merges the alignments of every chunk again** (548 of its jobs), because the merged files of the `pileups` target are deleted when that target is done.

**Inputs**, all set in `stage_01_genome/config.yaml`:

| Input | Where | In the repository? |
|---|---|---|
| The two haplotypes | `raw_data/E_phylacis_decipiens_like.scaffolds.fa` (md5 `d40d5715928737613533eafd2159267a`), `raw_data/E_phylacis_virginea_like.scaffolds.fa` (`bfac9b6e33626bae4e13bf60076f658e`) | no |
| Chloroplast and mitochondrion | `raw_data/E_phylacis.pltd.ctg.fasta` (`f598db75bd7b37f3653bd6d231d3e954`), `raw_data/E_phylacis.mito.ctg.fasta` (`ff5004fc087c90cbb3fb17bcdc0dba5c`) | no |
| Unassigned contigs | `raw_data/E_phylacis_unassigned_contigs.fa` (`c99ae5659fee482620dd8e9a888ab507`) | no |
| Trimmed reads of the eight libraries screened and of the three probe libraries | `results/stage_00_read_qc/trimmed/`, made by the `trim` target of stage 0 | no |
| Table of libraries | `config/libraries.tsv` | yes |
| Libraries that are not used, with the reason | `config/libraries_not_used.tsv` | yes |
| Trimmed reads of all libraries | `results/stage_00_read_qc/trimmed/`, made by the `trim` target of stage 0 | no |
| Two tables of stage 0: reads written per run, and k-mers that are not in the assembly | `stage_00_read_qc/report_files/fastp_summary.tsv`, `stage_00_read_qc/report_files/mash_hash_classes_per_library.tsv` | yes |
| PhiX genome | fetched from NCBI by the workflow (accession `NC_001422.1`) | no |
| NCBI BLAST databases | fetched by the workflow into `results/stage_01_genome/blastdb/`; their versions are in `report_files/blast_databases.tsv` | no |
| NCBI taxonomy | fetched by the workflow: the archive of 1 December 2026, `taxdmp_2026-12-01.zip` | no |

The assembly files are described in `notes/mm_genome_summary.md`.

**Software:** minimap2 2.31, Mash 2.3, barrnap 0.9, tidk 0.5.0, BLAST 2.17.0, TaxonKit 0.20.0, bedtools 2.31.1, SeqKit 2.14.0, samtools 1.24, gfastats 1.3.11, bwa-mem2 2.3, mosdepth 0.3.14, MEGAHIT 1.2.9, Snakemake 9.27.2 and Python 3.14 with pandas, NumPy and Matplotlib, all pinned in `environment.yml`. The mapping part also uses MultiQC 1.35. The pileups use bcftools 1.24, also pinned there. The k-mer part uses meryl 1.4.2, Merqury 1.4.1, Merfin 1.1 and GenomeScope 2.1.0, pinned in `stage_01_genome/envs/kmers.yaml`: installed beside the other tools they would bring their own awk and sed, which every other rule would then use. The correction uses bcftools and SeqKit, and tests its chain file with UCSC liftOver 502, pinned in `stage_01_genome/envs/liftover.yaml`.

**Outputs:** alignments, sketches, the references, the mapped reads (one CRAM file per library and round, 91 GB for each round), the assemblies of the unmapped reads and logs go to `results/stage_01_genome/`, which is not tracked by git. The small tables and the figures used in this report go to `stage_01_genome/report_files/`, which is tracked.

**Time:**

| Target | Time | Cores | Most of it is |
|---|---|---|---|
| `contigs` | 3 minutes 45 seconds | 40 | |
| `duplicates` | 3.5 minutes | 40 | 75 seconds for the alignment to the chromosomes on 16 threads, 2 minutes for the alignments among the contigs left |
| `unmasked` | 27 seconds | 40 | |
| `probe` | 32 minutes | 40 | 7 minutes for the bwa-mem2 index of the unmasked reference, 25 minutes for mapping three libraries and measuring depth |
| `copies` | 23 minutes | 8 | The four alignments of the haplotypes to each other and to themselves. Applying the rules and drawing the figures takes 15 seconds |
| `reference` | 16 seconds | 8 | |
| `mapping` | 5 hours 26 minutes | 48 | 7 minutes for the bwa-mem2 index, then two mapping jobs at a time |
| `mapping_report` | 15 minutes | 48 | The three passes over each CRAM file. The tables and figures alone take 3 minutes on 8 cores |
| `unmapped_reads` | 2 minutes | 48 | |
| `unmapped_assembly` | 21 minutes for `neither`, 46 minutes for `either` | 24 each | MEGAHIT. `either` is slower because the mates that mapped bring plant sequence at high depth into the assembly |
| `unmapped_describe` | 3 minutes for each assembly | 8 | |
| `decoy_reference` and `decoy_trial` | 57 minutes | 28 | 8 minutes for the bwa-mem2 index, then the mapping of two libraries |
| `mapping_decoys` | 5 hours 53 minutes | 48 | The 46 libraries that were not in the trial, two mapping jobs at a time |
| `mapping_decoys_report` | 16 minutes | 48 | Looking up, in the CRAM file of round 1, every read that is on a decoy in round 2. The tables alone take 6 minutes on 8 cores |
| `unmapped_names` | 6 hours 50 minutes | 32 | megablast of the 93,155 windows (107 Mbp) took 2 hours 19 minutes, and the second search of 1,009 windows (6.1 Mbp) 4 hours 30 minutes. The tables and the figure take 1 minute |
| `unmapped_left` | 12 minutes | 32 | 6 minutes to draw the sample from the 48 CRAM files, 4.5 minutes for megablast of the 28,800 reads (with the database already in memory), 1 minute for the base qualities |
| `read_classes` | 42 minutes | 40 | One pass over each CRAM file. The tables and figures alone take 2 minutes |
| `pileups` | 43 minutes for the central setting, 2 hours 11 minutes for the seventeen others | 34, then 30 | Merging the alignments of each chunk once, then `bcftools mpileup` under every setting |
| `disagreement_sites` | 3 minutes | 6 | Reading the pileups of all settings |
| `organelles` | 3 hours 20 minutes | 2 | The two pileups of all read pairs, 1 hour 55 minutes and 1 hour 13 minutes: one process each, at up to 80,000 reads per position. The rest takes 12 minutes |
| `kmers` | 3 hours | 16 to 24 | 2 hours 36 minutes to count the k-mers of the 47 libraries, two at a time. Then 8 minutes to add them up, 4 minutes for Merqury, 10 minutes per haplotype for the count at every position, 2 minutes for Merfin |
| `correction_pileups` | 43 minutes | 48 | Merging the alignments of each chunk, then `bcftools mpileup` on each |
| `correction` | 15 minutes | 48 | The k-mers of the reads in the new reference: 10 minutes per haplotype for the count at every position, 3.5 minutes for Merqury. Applying the rule, making the changes and checking the new reference take 1.5 minutes |
| `mapping_corrected` | 6 hours 36 minutes | 48 | Two mapping jobs at a time |
| `lists_corrected` | under 1 minute | 4 | |
| `mapping_corrected_report` | 6 minutes | 4 | The depth checks, which read the depth of all 48 libraries in windows |
| `mask` | 2 seconds | 1 | |
| `correction_recount` | 1 hour 9 minutes | 24 | Merging the alignments of each chunk, six at a time, then `bcftools mpileup` on each |
| `library_check` | 11 minutes | 2 | The two pileups, which read the CRAM files of all 48 libraries at 2,004 sites |

Fetching the BLAST databases took 57 minutes in 8 streams, and checking them 1.5 minutes. The BLAST of the eight contigs of the other organism took 19 minutes on 32 threads. The searches of the contigs outside the chromosomes took:

| Search | Windows | Bases | Threads | Time |
|---|---|---|---|---|
| megablast, 171 unplaced contigs | 2,865 | 27,815,395 | 32 | 26 minutes |
| Discontiguous megablast of their windows without a match | 386 | 3,665,189 | 32 | 4 hours 21 minutes |
| megablast, 117 unassigned contigs | 1,071 | 10,123,330 | 8 | 38 minutes |
| Discontiguous megablast of their windows without a match | 75 | 563,463 | 8 | 54 minutes |

The 21-mer check and the summaries took under 2 minutes for each set.

## Left-out contigs: method

| Step | Rule | Command |
|---|---|---|
| Length, GC content and gaps of each contig | `una_stats` | `seqkit fx2tab -n -i -l -g -C N` (GC content is counted over the bases that are not N) |
| Nanopore adapter in the contigs | `una_stats` | `seqkit locate -i -p GTTACGTATTGCT` (the last 13 bases of the sequencing adapter, either strand) |
| Align the contigs to each haplotype, to the two organelles, and to each other | `una_align_haplotype`, `una_align_organelles`, `una_align_self` | `minimap2 -cx asm20 --eqx <target> <contigs>` (with `-X` for the contigs against each other, which writes each pair of contigs once) |
| 21-mers of each contig that occur anywhere in the assembly | `una_sketch`, `una_kmers_in_assembly` | `mash sketch -i -k 21 -s 5000`, then `cat <4 FASTA files> \| mash screen <sketches> -` |
| rRNA genes | `una_rrna` | `barrnap --kingdom euk`, `barrnap --kingdom mito` |
| Telomere repeats in 10 kb windows | `una_telomere` | `tidk search -s AAACCCT -w 10000` |
| Group of each contig | `una_classify` | `scripts/classify_unassigned.py` |
| Repeats inside the contigs of the other organism | `una_repeats` | `blastn -task megablast -evalue 1e-20` of each contig against itself; each pair of matching stretches is counted once |
| Controls for the read screen | `una_flanks`, `una_screen_sketch` | `bedtools getfasta`, `mash sketch -i -k 21 -s 5000`, `mash paste` |
| Screen the reads of a library | `una_read_screen` | `zcat <4 trimmed FASTQ files> \| mash screen -p 4 <sketches> -` |
| Tables and figure | `una_report` | `scripts/unassigned_report.py` |

**Groups.** Each contig gets the first group in this list whose rule it meets:

| Group | Rule | In the reference? |
|---|---|---|
| `copy` | One alignment to one haplotype covers the contig from its first base to its last, with at most 0.1% of positions differing (each insertion or deletion counted once, whatever its length) | no |
| `rdna` | At least 10 nuclear rRNA genes, partial ones included | yes |
| `telomere` | At least half of its 10 kb windows hold 100 or more copies of the telomere repeat | yes |
| `copy_lower_quality` | At least 95% of its length is covered by its best alignments to one haplotype, each differing at 1% of positions at most | no |
| `other_organism` | Under 1% of its length aligns to either haplotype or to the organelles, and under 5% of its 21-mers occur in the assembly | yes |
| `unclassified` | Anything else (no contig) | yes |

"Best alignments" are the ones minimap2 marks as primary: for each part of a contig, the one place in the target that it matches best.

These groups describe the 117 contigs. What is left out of the reference is decided by one rule for all 288 contigs outside the chromosomes (*Duplicate contigs*, below). For the 117 it gives the same answer as the last column of this table.

**21-mers.** A 21-mer is a stretch of 21 bases. Mash keeps a fixed sample of each contig's 21-mers (a sketch, here up to 5,000) and reports how many of them occur in another data set. This compares sequences without aligning them, and it works on reads as well as on assemblies.

**Read screen.** The reads of a library are searched for each contig's sampled 21-mers. This gives the share of them that is found, and the median number of times those are seen, which is the contig's *21-mer depth* in that library. It counts every place in the genome that has the 21-mer, and it is about 13% lower than the depth of reads, because a read of 151 bases holds only 131 21-mers. In one library a stretch found once in one haplotype has a 21-mer depth of about 5, and sequence shared by both haplotypes about 10. As controls, the same is done for the chromosome on each side of every clean copy, over the copy's own length (*flanks*). If a copy were a second place in the genome, and not a second assembly of the same place, its 21-mers would be seen twice as often as those of its flanks.

Eight of the 48 libraries were screened: the three leaves of branch B and of branch Q, and MMSC and MMJC. Branch Q, MMSC and MMJC have the most DNA that is not in the assembly (stage 0).

## Left-out contigs: results

The file holds 117 contigs and 10,123,330 bp. The contigs are 30,917 bp to 593,056 bp long. One has a gap (`h1tg000095l`, 103,076 N). No contig name is used in the other assembly files. Every contig is listed with its group and measurements in [`report_files/unassigned_contigs.tsv`](report_files/unassigned_contigs.tsv), and all numbers below are in [`report_files/unassigned_contigs_summary.txt`](report_files/unassigned_contigs_summary.txt).

| Group | Contigs | Length (bp) | GC (%) | 21-mers also in the assembly (%) | In the reference? |
|---|---|---|---|---|---|
| Copy | 106 | 8,742,580 | 36.3–42.1 | 99.8–100 | no |
| Copy of lower quality (`h1tg000311l`) | 1 | 217,880 | 40.8 | 97.8 | no |
| rDNA array (`h1tg000095l`) | 1 | 593,056 | 54.7 | 80.9 | yes |
| Telomere array (`h1tg000388l`) | 1 | 35,155 | 42.9 | 100 | yes |
| Other organism | 8 | 534,659 | 55.0–55.5, and 30.7 for its mitochondrion | 0.1–0.7 | yes |

![The 117 unassigned contigs by GC content and by the share of their 21-mers that is also in the assembly, and the 21-mer depth of the other organism in eight libraries](report_files/unassigned_contigs.png)

*Left: each point is one contig. Right: 21-mer depth of the other organism in the short reads of each library screened; the square is the median of its seven nuclear contigs and the line their range.*

### Copies

- **End to end.** Each of the 106 contigs (41,737 bp to 273,399 bp, median 68,551 bp) is matched from its first base to its last by one stretch of one haplotype. 59 match the *decipiens*-like haplotype (4,493,417 bp) and 47 the *virginea*-like (4,249,163 bp). All match a chromosome except `h1tg000363l`, which matches an unplaced contig.
- **Nearly identical.** Each has 1 to 20 differences from its stretch of chromosome (median 6 per 100 kb). In total there are 202 mismatches, 189 insertions (493 bp that the contig has and the chromosome lacks) and 195 deletions (10,908 bp that the chromosome has and the contig lacks, of which 10,418 bp are three single deletions of 1,582 bp, 1,698 bp and 7,138 bp).
- **The other haplotype is clearly different.** Its best alignments to the same contigs cover a median of 73% of their length, at 87.8–98.2% identity (median 93.4%, each insertion or deletion counted once). So each copy is a copy of its own haplotype, and not the other parent's version of the stretch.
- **The reads see them once.** The 21-mers of a copy are seen as often as those of its flanks. With the three leaves of a branch added up, the ratio of a copy to the mean of its two flanks has a median of 1.03 in both branches (quartiles 0.81–1.33 in branch B and 0.84–1.32 in branch Q). Neighbouring stretches differ from each other just as much: the ratio of a copy to one of its flanks is 2 or more in 8.5% (B) and 9.9% (Q) of cases, and the ratio of one flank to the other in 9.4%.
- **So they are second assemblies of the same place**, not second places in the genome. The reads from each stretch already have their correct target on the chromosome.
- **`h1tg000311l`** matches the *virginea*-like chromosome 5 at 21.73–21.95 Mbp at 99.8% identity. The 21-mers that it does not share with the assembly are not in the reads either (96.1–97.5% of its 21-mers are found in each library, against a median of 98.7–99.7% for the other copies), so its differences are errors in this contig.

### rDNA and telomere

- **`h1tg000095l`** is an array of 45S rDNA units about 9.5 kb apart, with 51 genes for 18S rRNA, 45 for 28S and 45 for 5.8S (partial genes included). 83% of it aligns to chromosome 2 of each haplotype, so the assembly already has rDNA arrays there. In the reads its 21-mers are seen 318–525 times per library, against about 10 times for ordinary sequence.
- **`h1tg000388l`** is 35 kb of the telomere repeat `AAACCCT` and nothing else. Its 21-mers are seen 2,400–4,900 times per library.
- **Both go into the reference.** They are not copies of one place, and reads from such arrays cannot be placed anyway.

### Another organism

- **Seven contigs** of 31–116 kb with 55.0–55.5% GC share almost no 21-mers with the assembly (0.1–0.2%). They do not align to it or to each other, and they contain no rRNA genes and no repeat longer than about 200 bp.
- **One contig is a mitochondrial genome.** `h2tg000145l` (50 kb, 30.7% GC) is a 25 kb unit present twice (the two are 97.2% identical), and each unit has a complete gene for the small rRNA of a mitochondrion and part of the gene for the large one. It does not align to the plant's mitochondrion or chloroplast.
- **Built from single reads.** Five of the eight contigs end in the Nanopore sequencing adapter, so each ends where a read ended. The organism was rare in the Nanopore data.
- **It is in the short reads of all eight libraries**, in amounts that differ about tenfold, while the plant's own 21-mer depth in the same libraries is 8 to 12:

| Library | 21-mers of the seven contigs found (%, median and range) | 21-mer depth of the organism (×) | 21-mer depth of its mitochondrial contig (×) |
|---|---|---|---|
| MMBA | 16 (13–16) | 0.17 | 5 |
| MMBB | 17 (12–21) | 0.18 | 5 |
| MMJC | 19 (11–22) | 0.21 | 6 |
| MMSC | 22 (17–24) | 0.25 | 7 |
| MMBC | 48 (38–52) | 0.65 | 21 |
| MMQC | 52 (44–62) | 0.74 | 21 |
| MMQA | 64 (56–73) | 1.02 | 31 |
| MMQB | 84 (76–92) | 1.82 | 72 |

- **The organism's 21-mer depth** is estimated from the share of its 21-mers that is found, as −ln(1 − share). At these depths many of its 21-mers are not seen at all, so the number of times the others are seen says little. It is an underestimate, because sequencing errors in contigs built from single Nanopore reads remove 21-mers.
- **The plant's 8 to 12** is the 21-mer depth of the flanks. It is about twice what one haplotype alone gives (these libraries have 5× to 7× of reads per haplotype, stage 0), because most 21-mers of the flanks occur in both haplotypes or more than once in the genome.
- **One organism.** The seven contigs rise and fall together across the libraries, and the mitochondrial contig follows them (r = 0.99).
- **A microbe with a nucleus.** A nuclear genome at 55% GC with its own small mitochondrial genome points to a fungus or a similar organism, and not to a bacterium. The BLAST searches below confirm a fungus.
- **In two samples, years apart.** The short reads were sequenced in 2018 and the Nanopore reads in 2025, from different leaves of the tree.
- **Not all of the foreign DNA.** Stage 0 found that MMSC and MMJC have the second and third most DNA that is not in the assembly. They have little of this organism, so there is at least one other source.

### Naming the other organism

The eight contigs were searched against local copies of NCBI's databases with `blastn` (rule `una_blast`), in two modes:

| Mode | How it starts an alignment | What it finds | Time against `core_nt`, 32 threads |
|---|---|---|---|
| megablast | From 28 bases in a row that are identical | The same species, or a very close one | 1 minute 15 seconds |
| Discontiguous megablast (`dc-megablast`) | From 11 identical bases spread over a stretch of 18, twice within 40 bases | Also more distant relatives, down to about 70% identity | 17 minutes 20 seconds |

- **Searches.** Both modes against `core_nt`, and discontiguous megablast against the mitochondrial reference genomes (`mito`). Settings: `-evalue 1e-10 -max_target_seqs 50 -max_hsps 20`, so up to 50 database sequences per contig and 20 alignments for each.
- **Adding up.** For each contig and database sequence, `scripts/blast_summary.py` counts the bases of the contig that are matched and how many of them are identical. The best match is the database sequence with most identical bases.
- **Class, order and family** of each matched organism are looked up with TaxonKit in NCBI's taxonomy of 1 December 2026 (rules `taxdump`, `una_blast_lineage`).

| Contig | Length (bp) | megablast: matched (%) | megablast: best match | dc-megablast: matched (%) | dc-megablast: best match |
|---|---|---|---|---|---|
| `h2tg000145l` (mitochondrial) | 50,302 | 74.8 | *Neocatenulostroma microsporum* (Teratosphaeriaceae), 48.1% at 85.1% | 74.5 | *Neocatenulostroma microsporum* (Teratosphaeriaceae), 61.6% at 82.8% |
| `h1tg000016l` | 56,568 | 15.3 | *Pseudocercospora fijiensis* (Mycosphaerellaceae), 4.2% at 76.8% | 18.1 | *Zymoseptoria tritici* (Mycosphaerellaceae), 18.0% at 72.0% |
| `h1tg000197l` | 86,306 | 4.0 | *Zasmidium cellare* (Mycosphaerellaceae), 1.8% at 72.7% | 8.5 | *Baudoinia panamericana* (Teratosphaeriaceae), 3.4% at 69.7% |
| `h1tg000251l` | 116,421 | 5.6 | *Zymoseptoria tritici* (Mycosphaerellaceae), 5.4% at 78.4% | 26.0 | *Zymoseptoria tritici* (Mycosphaerellaceae), 25.0% at 71.5% |
| `h1tg000257l` | 54,413 | 16.9 | *Zymoseptoria tritici* (Mycosphaerellaceae), 9.1% at 77.9% | 39.7 | *Zymoseptoria tritici* (Mycosphaerellaceae), 24.4% at 73.6% |
| `h1tg000308l` | 30,917 | 21.5 | *Zymoseptoria tritici* (Mycosphaerellaceae), 16.9% at 77.1% | 34.8 | *Zymoseptoria tritici* (Mycosphaerellaceae), 34.8% at 75.0% |
| `h1tg000343l` | 86,414 | 9.2 | *Zymoseptoria tritici* (Mycosphaerellaceae), 9.0% at 77.5% | 33.9 | *Zymoseptoria tritici* (Mycosphaerellaceae), 32.6% at 70.6% |
| `h1tg000344l` | 53,318 | 3.0 | *Zymoseptoria tritici* (Mycosphaerellaceae), 2.9% at 86.5% | 6.6 | *Zymoseptoria tritici* (Mycosphaerellaceae), 6.5% at 79.7% |

*Matched: share of the contig covered by an alignment to any of the 50 database sequences. Best match: its organism and family, the share of the contig that this one sequence covers, and the identity of its alignments.*

- **A fungus, in every search.** Of the 4,020 alignments, 4,017 are to fungi. The other three are to two cDNA clones filed under rice, which the contigs match at 71% and 89%. The best match of each of the eight contigs is in the class Dothideomycetes and the order Mycosphaerellales, in both modes. Of the 80 sequences in the contigs' ten-best lists, 52 (megablast) and 67 (discontiguous megablast) are of this order.
- **No close relative in the database.** The best matches are 70–87% identical and cover 2–35% of a nuclear contig. The same species would match at close to 100% over most of each contig. Among the best matches are genes that change slowly, such as those for the tubulins, a DNA polymerase and DNA repair proteins.
- **The family stays open.** The nuclear contigs match *Zymoseptoria tritici* (family Mycosphaerellaceae) best, but that species has whole chromosomes in the database while most of its relatives have only their genes. The mitochondrial contig is closest to three species of the family Teratosphaeriaceae (*Neocatenulostroma microsporum* 85.1%, *Baudoinia panamericana* 83.4%, *Teratosphaeria gauchensis* 84.4%), and over all alignments the Teratosphaeriaceae are slightly more alike than the Mycosphaerellaceae (83.6% against 82.2% in megablast, 79.4% against 77.8% in discontiguous megablast). Both families hold well-known leaf fungi of eucalypts.
- **The mitochondrial genomes alone** (`mito`) match only the mitochondrial contig, and best a species of Mycosphaerellaceae (*Zasmidium cellare*, 78.7%). This database holds five species of the order, all of them Mycosphaerellaceae, and no Teratosphaeriaceae (`blastdbcmd -db mito -entry all -outfmt %T`, then TaxonKit).
- **What the second mode added.** Discontiguous megablast matched 150,539 bp of the eight contigs (28.2%) where megablast matched 81,621 bp (15.3%), in 14 times the time. It did not change the answer.
- **Nothing in the database is nearly identical.** In the two searches of `core_nt`, no alignment of 1 kb or more is over 90.7% identical, and the 44 alignments at 95% or more (all found by megablast) are 443 bp long at most. So this is not one of the organisms that commonly contaminate sequencing data, whose genomes are in the database.

All numbers are in [`report_files/other_organism_blast_summary.txt`](report_files/other_organism_blast_summary.txt), and the ten best matches of each contig in [`report_files/other_organism_blast.tsv`](report_files/other_organism_blast.tsv).

### Are the contigs outside the chromosomes plant?

The eight fungal contigs came to light only because the 117 unassigned contigs were checked. The two haplotype files also hold 171 *unplaced contigs* (sequences that are not chromosomes, 27.8 Mbp), which were to go into the mapping reference with their haplotype and had not been checked. So all 288 contigs outside the chromosomes were searched against `core_nt`.

| Step | Rule | Command |
|---|---|---|
| The unplaced contigs of each haplotype, named with its prefix | `unplaced_fasta` | `seqkit grep -v -r -p '^Chr'`, `seqkit replace -p '^' -r 'dec_'` |
| Windows of 10 kb (the last of a contig is shorter) | `unplaced_fasta` | `seqkit sliding -g -W 10000 -s 10000` |
| megablast of every window | `unplaced_blast` | `blastn -task megablast -db core_nt -evalue 1e-10 -max_target_seqs 50 -max_hsps 20` |
| Discontiguous megablast of the windows that megablast left without any alignment | `unplaced_no_match`, `unplaced_blast_second` | `blastn -task dc-megablast`, same settings |
| 21-mers of the windows that neither search matched: how many occur in the 22 chromosomes | `no_match_kmers` | `mash sketch -i -k 21 -s 5000`, then `cat <2 haplotype files> \| seqkit grep -r -p '^Chr' \| mash screen <sketches> -` |
| Adding up per window and per contig | `contig_blast_summary` | `scripts/unplaced_blast_summary.py` |
| The same for the 117 unassigned contigs (prefix `una_`) | `unassigned_fasta`, `unassigned_blast`, `unassigned_no_match`, `unassigned_blast_second` | |
| One table of all 288 contigs | `contig_blast_table` | `scripts/contig_blast_table.py` |

- **Why windows.** A search keeps the 50 best database sequences for each query. For a whole contig these would all be eucalypt chromosomes, and a foreign stretch inside it could go unseen. Each 10 kb window gets its own list of 50.
- **Best match** of a window: the database sequence with most identical bases, added up over its alignments.
- **Plant.** A match counts as plant if BLAST's organism group for it is one of the 13 groups inside the green plants in NCBI's taxonomy of 1 December 2026 (eudicots, monocots, flowering plants and ten more, listed in `config.yaml`).
- **Why the 21-mers.** BLAST finds only what is similar to something in the database. A window without any match could be foreign, or it could be sequence of this plant that no database sequence resembles. The chromosomes settle it: the plant's own repeats occur there too, and the fungal contigs share 0.1–0.7% of their 21-mers with the assembly (above).

**Result by set.** Windows are counted by their best match after both searches.

| Set | Contigs | Length (bp) | Windows | Best match a plant | Best match not a plant | No match | Bases matched only by other organisms |
|---|---|---|---|---|---|---|---|
| Unplaced, *decipiens*-like haplotype | 100 | 19,515,047 | 2,001 | 1,773 | 0 | 228 | 596 |
| Unplaced, *virginea*-like haplotype | 71 | 8,300,348 | 864 | 823 | 1 | 40 | 122 |
| Unassigned: copy | 106 | 8,742,580 | 927 | 917 | 0 | 10 | 0 |
| Unassigned: copy of lower quality | 1 | 217,880 | 22 | 22 | 0 | 0 | 0 |
| Unassigned: rDNA array | 1 | 593,056 | 60 | 49 | 1 | 10 | 234 |
| Unassigned: telomere array | 1 | 35,155 | 4 | 0 | 0 | 4 | 0 |
| Unassigned: other organism | 8 | 534,659 | 58 | 0 | 58 | 0 | 138,223 |

- **The 171 unplaced contigs are eucalypt sequence.** 2,596 of their 2,865 windows have a plant as best match: *Eucalyptus grandis* in 1,985 windows, then two other Myrtaceae, *Syzygium oleosum* (286) and *Rhodamnia argentea* (85). No window has only matches that are not plants. 153 of the contigs have a plant match in every window.
- **One window has a best match that is not a plant**, and it means nothing: in `vir_h1tg000341l_RagTag` at 20–30 kb, 322 bp are matched in all, 118 bp of them by a wasp gene at 77% and 201 bp by plants.
- **Bases matched only by other organisms: 718 of 27.8 million**, in nine windows of six contigs. The two largest stretches (279 bp and 275 bp, in `dec_h2tg000013l_RagTag`) match one sequence filed under a fungus at 87%, in windows whose other matches are eucalypt genes. 75 alignments are to viruses. In the window of this kind that the summary lists, a plant virus with a reverse transcriptase gene matches 1.6 kb at 67%, plant chromosomes match the same stretch as well, and 9 bp are matched by the virus alone.
- **The eight fungal contigs are found again, window by window.** All 58 of their windows have an ascomycete fungus as best match (52 by megablast, 6 more by discontiguous megablast), and none a plant. So the search does pick out a foreign contig among plant contigs, and no unplaced contig looks like these.
- **The copies and the rDNA array are plant in every window that has a match.** The one exception is the last 3 kb of the rDNA contig, where 234 bp match a bacterial genome at 70%.

**Windows without any match.** After both searches 292 windows are left, 2,729,843 bp: 268 in the unplaced contigs (2,571,870 bp, 9.2% of their bases) and 24 in the unassigned contigs.

| Contig | Length (bp) | Windows | Without a match | Longest such stretch (bp) | Their 21-mers found in the chromosomes (%, lowest and median) |
|---|---|---|---|---|---|
| `dec_h2tg000022l` | 1,848,943 | 185 | 151 | 1,170,000 | 10.1, 62.6 |
| `dec_h1tg000050l` | 890,562 | 90 | 57 | 240,562 | 9.8, 50.7 |
| `vir_h1tg000013l_head` | 359,963 | 36 | 33 | 330,000 | 91.2, 100 |
| `dec_h1tg000357l_RagTag` | 81,593 | 9 | 9 | 81,593 | 51.9, 71.7 |
| `una_h1tg000388l` (telomere array) | 35,155 | 4 | 4 | 35,155 | 100, 100 |
| `una_h1tg000095l` (rDNA array) | 593,056 | 60 | 10 | 100,000 | made of N: the gap |
| 14 other unplaced contigs | | | 18 | 40,000 | 99.6 or more |
| 10 copies | | | 10 | 10,000 | 99.9 or more |

- **None of them is foreign.** Every one of these windows that has 21-mers shares at least 9.8% of them with the chromosomes. The median is 62% in the unplaced contigs and 100% in the unassigned ones. The fungal contigs share 0.1–0.7% with the assembly.
- **Four unplaced contigs hold 250 of the 268 windows** (2,481,098 bp). They are long runs of sequence that the database does not have and the chromosomes do. A look at one window of each, outside the workflow, showed tandem repeats with units of about 180 bp, which is what satellite DNA looks like. No file here holds that number.
- **The other 28 windows** are scattered over 24 contigs, one to four in each. 19 of them are the short last window of a contig. All share 99.6% of their 21-mers or more with the chromosomes, except one that is 14 bp long and has none.
- **What the second search added.** Discontiguous megablast found a match for 118 of the 386 windows of the unplaced contigs that megablast had left, at a median identity of 74%: 117 to plants and the one to the wasp gene. In the unassigned contigs it found one for 51 of 75. For the unplaced contigs it took ten times as long as megablast of all their windows, and it changed no conclusion.

**Organelle sequence.** One unplaced contig is largely mitochondrion-like: `vir_h1tg000069l_RagTag` (122,550 bp), where 31.2% of the bases match mitochondrial sequence of plants. `dec_h2tg000187l_RagTag` (59,148 bp) is next at 14.1%. No unplaced contig is more than 4.3% chloroplast-like. These shares come from the titles of the database sequences and are rough.

All numbers are in [`report_files/unplaced_blast_summary.txt`](report_files/unplaced_blast_summary.txt) and [`report_files/unassigned_blast_summary.txt`](report_files/unassigned_blast_summary.txt). The contig tables are [`report_files/unplaced_blast.tsv`](report_files/unplaced_blast.tsv) and [`report_files/unassigned_blast.tsv`](report_files/unassigned_blast.tsv), and the window tables have the same names with `_windows`.

<details>
<summary>All 288 contigs</summary>

*Set: `dec` or `vir` for an unplaced contig, the group for an unassigned one. Windows: 10 kb windows of the contig. Plant: windows with at least one alignment to a plant. Second search: windows that only discontiguous megablast matched. No match: windows without any alignment. In chromosomes: for those windows, the share of their 21-mers found in the chromosomes, lowest of the contig. Matched: bases covered by an alignment. Best match: the most common organism of the best match, with its number of windows. Identity: to the best match, median of the windows. Chloroplast, Mitochondrion, rRNA: bases matching such sequence, from database titles.*

| Contig | Set | Length (bp) | GC (%) | Windows | Plant | Second search | No match | In chromosomes (%) | Matched (%) | Best match | Identity (%) | Chloroplast (%) | Mitochondrion (%) | rRNA (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `dec_h2tg000013l_RagTag` | dec | 6,681,314 | 39.4 | 669 | 669 | 37 | 0 |  | 24.4 | *Eucalyptus grandis* (502) | 85.6 | 0.1 | 0.3 | 0.0 |
| `dec_h2tg000022l` | dec | 1,848,943 | 42.4 | 185 | 34 | 5 | 151 | 10.1 | 3.8 | *Eucalyptus grandis* (29) | 84.0 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000015l_RagTag` | dec | 1,307,943 | 38.9 | 131 | 131 | 3 | 0 |  | 24.6 | *Eucalyptus grandis* (90) | 86.1 | 1.0 | 0.2 | 0.0 |
| `dec_h1tg000050l` | dec | 890,562 | 41.5 | 90 | 33 | 5 | 57 | 9.8 | 7.9 | *Eucalyptus grandis* (29) | 84.7 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000136l_RagTag` | dec | 523,800 | 38.5 | 53 | 53 | 0 | 0 |  | 40.2 | *Eucalyptus grandis* (43) | 89.8 | 0.0 | 2.5 | 0.0 |
| `dec_h1tg000026l_RagTag` | dec | 373,533 | 40.1 | 38 | 38 | 0 | 0 |  | 39.7 | *Eucalyptus grandis* (37) | 84.2 | 0.6 | 0.5 | 0.0 |
| `dec_h1tg000265l_RagTag` | dec | 216,522 | 39.9 | 22 | 22 | 1 | 0 |  | 20.0 | *Eucalyptus grandis* (20) | 96.4 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000078l_RagTag` | dec | 195,052 | 38.1 | 20 | 20 | 0 | 0 |  | 22.9 | *Eucalyptus grandis* (16) | 89.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000185l_RagTag` | dec | 184,473 | 38.2 | 19 | 19 | 0 | 0 |  | 20.7 | *Eucalyptus grandis* (13) | 86.9 | 0.0 | 0.2 | 0.0 |
| `dec_h1tg000173l_RagTag` | dec | 181,629 | 38.7 | 19 | 19 | 0 | 0 |  | 29.8 | *Eucalyptus grandis* (16) | 93.9 | 0.8 | 0.0 | 0.0 |
| `dec_h1tg000207l_RagTag` | dec | 167,444 | 39.9 | 17 | 17 | 1 | 0 |  | 20.1 | *Eucalyptus grandis* (16) | 89.2 | 0.2 | 0.0 | 0.0 |
| `dec_h1tg000138l_RagTag` | dec | 162,650 | 38.7 | 17 | 16 | 2 | 1 | 100.0 | 12.0 | *Eucalyptus grandis* (11) | 84.0 | 0.0 | 0.6 | 0.0 |
| `dec_h2tg000258l_RagTag` | dec | 157,988 | 38.7 | 16 | 16 | 2 | 0 |  | 24.0 | *Eucalyptus grandis* (10) | 84.2 | 0.2 | 0.0 | 0.0 |
| `dec_h2tg000138l_RagTag` | dec | 153,418 | 36.4 | 16 | 12 | 1 | 4 | 99.6 | 19.4 | *Eucalyptus grandis* (11) | 84.3 | 0.0 | 0.5 | 0.0 |
| `dec_h1tg000351l_RagTag` | dec | 152,637 | 39.4 | 16 | 16 | 0 | 0 |  | 23.9 | *Eucalyptus grandis* (15) | 87.6 | 0.0 | 0.1 | 0.0 |
| `dec_h2tg000073l_RagTag` | dec | 147,000 | 37.2 | 15 | 15 | 0 | 0 |  | 19.6 | *Eucalyptus grandis* (12) | 86.7 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000027l_RagTag` | dec | 144,589 | 37.7 | 15 | 15 | 2 | 0 |  | 25.7 | *Eucalyptus grandis* (8) | 88.7 | 0.3 | 0.6 | 0.0 |
| `dec_h2tg000090l_RagTag` | dec | 121,867 | 37.6 | 13 | 13 | 1 | 0 |  | 21.7 | *Eucalyptus grandis* (13) | 94.0 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000057l_RagTag` | dec | 117,344 | 38.4 | 12 | 12 | 0 | 0 |  | 48.1 | *Eucalyptus grandis* (9) | 92.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000180l_RagTag` | dec | 115,049 | 40.3 | 12 | 12 | 0 | 0 |  | 14.7 | *Eucalyptus grandis* (9) | 93.8 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000292l_RagTag` | dec | 109,400 | 38.6 | 11 | 11 | 0 | 0 |  | 33.2 | *Eucalyptus grandis* (8) | 90.2 | 2.9 | 0.0 | 0.0 |
| `dec_h1tg000077l_RagTag` | dec | 103,763 | 37.9 | 11 | 11 | 0 | 0 |  | 17.5 | *Eucalyptus grandis* (9) | 88.2 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000270l_RagTag` | dec | 96,783 | 39.1 | 10 | 10 | 0 | 0 |  | 36.2 | *Eucalyptus grandis* (8) | 87.4 | 0.0 | 0.6 | 0.0 |
| `dec_h2tg000126l_RagTag` | dec | 94,967 | 39.4 | 10 | 10 | 0 | 0 |  | 37.6 | *Eucalyptus grandis* (7) | 88.4 | 0.0 | 0.6 | 0.0 |
| `dec_h2tg000337l_RagTag` | dec | 94,551 | 39.6 | 10 | 10 | 0 | 0 |  | 33.1 | *Eucalyptus grandis* (6) | 81.5 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000322l_RagTag` | dec | 94,335 | 39.3 | 10 | 10 | 0 | 0 |  | 15.4 | *Eucalyptus grandis* (8) | 92.8 | 0.0 | 1.3 | 0.0 |
| `dec_h1tg000148l_RagTag` | dec | 93,358 | 38.9 | 10 | 10 | 0 | 0 |  | 21.2 | *Eucalyptus grandis* (7) | 89.8 | 0.0 | 0.5 | 0.0 |
| `dec_h1tg000124l_RagTag` | dec | 92,350 | 40.4 | 10 | 10 | 0 | 0 |  | 22.7 | *Eucalyptus grandis* (10) | 96.8 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000113l_RagTag` | dec | 91,863 | 39.0 | 10 | 10 | 1 | 0 |  | 20.3 | *Eucalyptus grandis* (6) | 87.3 | 0.2 | 0.0 | 0.0 |
| `dec_h2tg000241l_RagTag` | dec | 90,463 | 40.6 | 10 | 9 | 0 | 1 | 100.0 | 23.7 | *Syzygium oleosum* (3) | 82.1 | 1.0 | 0.0 | 0.0 |
| `dec_h2tg000063l_RagTag` | dec | 88,651 | 39.7 | 9 | 9 | 0 | 0 |  | 40.6 | *Eucalyptus grandis* (7) | 88.2 | 0.1 | 0.0 | 0.0 |
| `dec_h2tg000019l_RagTag` | dec | 87,119 | 38.7 | 9 | 9 | 1 | 0 |  | 21.8 | *Eucalyptus grandis* (6) | 81.4 | 0.0 | 0.5 | 0.0 |
| `dec_h2tg000143l_RagTag` | dec | 86,261 | 38.5 | 9 | 9 | 0 | 0 |  | 25.8 | *Eucalyptus grandis* (4) | 81.7 | 0.0 | 0.6 | 0.0 |
| `dec_h1tg000145l_RagTag` | dec | 84,040 | 38.0 | 9 | 9 | 1 | 0 |  | 21.5 | *Eucalyptus grandis* (8) | 91.8 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000278l_RagTag` | dec | 83,888 | 38.7 | 9 | 9 | 1 | 0 |  | 23.5 | *Eucalyptus grandis* (7) | 86.0 | 4.3 | 0.0 | 0.0 |
| `dec_h2tg000018l_RagTag` | dec | 81,993 | 39.7 | 9 | 8 | 0 | 1 | 100.0 | 15.5 | *Eucalyptus grandis* (8) | 93.8 | 0.0 | 0.1 | 0.0 |
| `dec_h1tg000160l_RagTag` | dec | 81,907 | 39.7 | 9 | 8 | 0 | 1 | 100.0 | 30.5 | *Syzygium oleosum* (4) | 86.8 | 0.0 | 0.3 | 0.0 |
| `dec_h1tg000357l_RagTag` | dec | 81,593 | 42.8 | 9 | 0 | 0 | 9 | 51.9 | 0.0 |  |  | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000241l_RagTag` | dec | 80,624 | 39.3 | 9 | 9 | 0 | 0 |  | 20.3 | *Eucalyptus grandis* (8) | 85.9 | 0.0 | 0.5 | 0.0 |
| `dec_h2tg000329l_RagTag` | dec | 79,093 | 37.8 | 8 | 8 | 1 | 0 |  | 23.0 | *Eucalyptus grandis* (7) | 86.2 | 1.6 | 0.0 | 0.0 |
| `dec_h2tg000321l_RagTag` | dec | 78,648 | 37.0 | 8 | 8 | 1 | 0 |  | 26.2 | *Eucalyptus grandis* (2) | 85.1 | 0.6 | 1.7 | 0.0 |
| `dec_h2tg000044l_RagTag` | dec | 77,393 | 40.1 | 8 | 8 | 0 | 0 |  | 35.6 | *Eucalyptus grandis* (7) | 86.0 | 0.1 | 0.0 | 0.0 |
| `dec_h1tg000296l_RagTag` | dec | 77,262 | 38.0 | 8 | 8 | 1 | 0 |  | 19.5 | *Eucalyptus grandis* (6) | 86.6 | 0.0 | 0.5 | 0.0 |
| `dec_h1tg000236l_RagTag` | dec | 76,810 | 37.5 | 8 | 8 | 0 | 0 |  | 25.9 | *Eucalyptus grandis* (5) | 89.0 | 0.1 | 0.6 | 0.0 |
| `dec_h1tg000332l_RagTag` | dec | 75,770 | 39.5 | 8 | 8 | 0 | 0 |  | 34.8 | *Eucalyptus grandis* (5) | 82.6 | 0.0 | 1.6 | 0.0 |
| `dec_h1tg000342l_RagTag` | dec | 75,628 | 39.6 | 8 | 8 | 0 | 0 |  | 21.4 | *Eucalyptus grandis* (7) | 89.6 | 0.2 | 0.0 | 0.0 |
| `dec_h1tg000152l_RagTag` | dec | 75,613 | 40.7 | 8 | 8 | 1 | 0 |  | 19.7 | *Eucalyptus grandis* (6) | 96.8 | 0.4 | 0.5 | 0.0 |
| `dec_h1tg000034l_RagTag` | dec | 75,285 | 36.3 | 8 | 8 | 1 | 0 |  | 22.4 | *Eucalyptus grandis* (6) | 84.2 | 0.1 | 0.4 | 0.0 |
| `dec_h1tg000164l_RagTag` | dec | 75,200 | 39.7 | 8 | 8 | 0 | 0 |  | 26.4 | *Syzygium oleosum* (3) | 86.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000196l_RagTag` | dec | 74,906 | 40.1 | 8 | 8 | 0 | 0 |  | 24.9 | *Eucalyptus grandis* (8) | 85.4 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000173l_RagTag` | dec | 74,901 | 41.1 | 8 | 8 | 0 | 0 |  | 40.8 | *Eucalyptus grandis* (8) | 91.9 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000216l_RagTag` | dec | 74,715 | 37.6 | 8 | 8 | 2 | 0 |  | 25.7 | *Syzygium oleosum* (3) | 82.9 | 0.0 | 4.3 | 0.0 |
| `dec_h1tg000150l_RagTag` | dec | 74,368 | 39.3 | 8 | 8 | 0 | 0 |  | 39.4 | *Eucalyptus grandis* (7) | 85.7 | 1.1 | 0.0 | 0.0 |
| `dec_h2tg000261l_RagTag` | dec | 74,029 | 36.6 | 8 | 8 | 2 | 0 |  | 40.6 | *Eucalyptus grandis* (5) | 89.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000160l_RagTag` | dec | 74,003 | 38.1 | 8 | 8 | 1 | 0 |  | 7.0 | *Eucalyptus grandis* (8) | 85.0 | 0.0 | 0.5 | 0.0 |
| `dec_h1tg000133l_RagTag` | dec | 73,679 | 40.2 | 8 | 8 | 0 | 0 |  | 27.0 | *Eucalyptus grandis* (5) | 86.6 | 0.1 | 0.0 | 0.1 |
| `dec_h1tg000220l_RagTag` | dec | 73,195 | 39.7 | 8 | 8 | 0 | 0 |  | 20.1 | *Eucalyptus grandis* (7) | 89.1 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000327l_RagTag` | dec | 72,560 | 39.8 | 8 | 8 | 0 | 0 |  | 27.7 | *Eucalyptus grandis* (8) | 79.3 | 0.0 | 0.1 | 0.0 |
| `dec_h2tg000290l_RagTag` | dec | 72,462 | 40.5 | 8 | 8 | 0 | 0 |  | 19.7 | *Eucalyptus grandis* (6) | 90.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000233l_RagTag` | dec | 71,970 | 38.5 | 8 | 8 | 1 | 0 |  | 12.5 | *Eucalyptus grandis* (8) | 84.8 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000325l_RagTag` | dec | 71,623 | 38.2 | 8 | 8 | 0 | 0 |  | 30.5 | *Eucalyptus grandis* (7) | 89.2 | 0.9 | 0.1 | 0.0 |
| `dec_h2tg000179l_RagTag` | dec | 71,242 | 39.8 | 8 | 8 | 0 | 0 |  | 34.2 | *Eucalyptus grandis* (8) | 89.9 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000263l_RagTag` | dec | 69,200 | 39.7 | 7 | 7 | 0 | 0 |  | 16.2 | *Eucalyptus grandis* (3) | 82.0 | 0.0 | 0.5 | 0.0 |
| `dec_h2tg000028l_RagTag` | dec | 68,513 | 38.2 | 7 | 7 | 0 | 0 |  | 33.9 | *Eucalyptus grandis* (6) | 93.3 | 0.6 | 0.7 | 0.0 |
| `dec_h2tg000132l_RagTag` | dec | 68,423 | 37.9 | 7 | 7 | 1 | 0 |  | 41.6 | *Eucalyptus grandis* (6) | 83.4 | 0.3 | 0.0 | 0.0 |
| `dec_h1tg000294l_RagTag` | dec | 68,091 | 40.1 | 7 | 7 | 0 | 0 |  | 26.4 | *Eucalyptus grandis* (3) | 76.6 | 0.0 | 0.3 | 0.0 |
| `dec_h2tg000106l_RagTag` | dec | 67,149 | 37.9 | 7 | 7 | 0 | 0 |  | 15.4 | *Eucalyptus grandis* (5) | 96.5 | 0.2 | 0.3 | 0.0 |
| `dec_h1tg000140l_RagTag` | dec | 65,540 | 40.3 | 7 | 7 | 0 | 0 |  | 32.7 | *Eucalyptus grandis* (6) | 94.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000233l_RagTag` | dec | 64,728 | 39.9 | 7 | 7 | 0 | 0 |  | 25.5 | *Eucalyptus grandis* (6) | 93.8 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000238l_RagTag` | dec | 64,242 | 39.0 | 7 | 7 | 0 | 0 |  | 32.2 | *Eucalyptus grandis* (7) | 82.2 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000089l_RagTag` | dec | 64,130 | 39.8 | 7 | 7 | 0 | 0 |  | 30.0 | *Eucalyptus grandis* (7) | 90.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000137l_RagTag` | dec | 63,646 | 40.2 | 7 | 7 | 0 | 0 |  | 21.3 | *Eucalyptus grandis* (5) | 91.5 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000389l_RagTag` | dec | 63,558 | 39.4 | 7 | 7 | 1 | 0 |  | 36.7 | *Eucalyptus grandis* (5) | 83.1 | 1.9 | 0.0 | 0.0 |
| `dec_h2tg000280l_RagTag` | dec | 63,114 | 40.8 | 7 | 7 | 0 | 0 |  | 42.8 | *Eucalyptus grandis* (5) | 85.7 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000330l_RagTag` | dec | 62,850 | 37.8 | 7 | 7 | 0 | 0 |  | 48.2 | *Eucalyptus grandis* (5) | 89.5 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000153l_RagTag` | dec | 62,457 | 34.7 | 7 | 7 | 0 | 0 |  | 17.0 | *Syzygium oleosum* (6) | 81.3 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000313l_RagTag` | dec | 61,957 | 40.5 | 7 | 5 | 0 | 2 | 99.8 | 21.4 | *Eucalyptus grandis* (4) | 87.9 | 0.3 | 2.2 | 0.0 |
| `dec_h2tg000285l_RagTag` | dec | 61,704 | 39.2 | 7 | 7 | 0 | 0 |  | 35.1 | *Eucalyptus grandis* (6) | 89.3 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000228l_RagTag` | dec | 60,961 | 35.7 | 7 | 7 | 1 | 0 |  | 18.5 | *Eucalyptus grandis* (6) | 89.2 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000209l_RagTag` | dec | 59,907 | 39.4 | 6 | 6 | 0 | 0 |  | 38.4 | *Eucalyptus grandis* (6) | 91.6 | 2.2 | 0.0 | 0.0 |
| `dec_h1tg000371l_RagTag` | dec | 59,624 | 40.2 | 6 | 6 | 0 | 0 |  | 33.4 | *Eucalyptus grandis* (5) | 83.0 | 0.2 | 0.0 | 0.0 |
| `dec_h1tg000280l_RagTag` | dec | 59,294 | 37.8 | 6 | 6 | 0 | 0 |  | 47.2 | *Eucalyptus grandis* (6) | 84.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000187l_RagTag` | dec | 59,148 | 39.4 | 6 | 6 | 0 | 0 |  | 30.3 | *Eucalyptus grandis* (3) | 93.5 | 3.5 | 14.1 | 0.0 |
| `dec_h2tg000230l_RagTag` | dec | 58,922 | 39.4 | 6 | 6 | 0 | 0 |  | 41.2 | *Eucalyptus grandis* (6) | 86.5 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000170l_RagTag` | dec | 58,776 | 37.2 | 6 | 6 | 0 | 0 |  | 40.3 | *Eucalyptus grandis* (5) | 86.0 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000158l_RagTag` | dec | 58,740 | 40.2 | 6 | 6 | 1 | 0 |  | 20.6 | *Eucalyptus grandis* (5) | 83.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000359l_RagTag` | dec | 58,099 | 38.2 | 6 | 6 | 0 | 0 |  | 12.8 | *Eucalyptus grandis* (5) | 98.1 | 2.4 | 0.0 | 0.0 |
| `dec_h1tg000326l_RagTag` | dec | 57,717 | 40.4 | 6 | 6 | 0 | 0 |  | 22.2 | *Eucalyptus grandis* (3) | 87.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000346l_RagTag` | dec | 57,448 | 37.4 | 6 | 6 | 0 | 0 |  | 13.2 | *Eucalyptus grandis* (5) | 92.4 | 0.2 | 0.0 | 0.0 |
| `dec_h2tg000049l_RagTag` | dec | 57,024 | 38.2 | 6 | 6 | 0 | 0 |  | 27.7 | *Eucalyptus grandis* (3) | 82.8 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000120l_RagTag` | dec | 54,777 | 37.5 | 6 | 6 | 0 | 0 |  | 22.4 | *Eucalyptus grandis* (4) | 89.6 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000234l_RagTag` | dec | 54,620 | 35.5 | 6 | 6 | 0 | 0 |  | 30.3 | *Eucalyptus grandis* (3) | 85.0 | 0.6 | 0.0 | 0.0 |
| `dec_h1tg000068l_RagTag` | dec | 53,211 | 39.9 | 6 | 6 | 0 | 0 |  | 26.2 | *Eucalyptus grandis* (4) | 92.5 | 0.0 | 2.3 | 0.0 |
| `dec_h1tg000252l_RagTag` | dec | 52,582 | 40.1 | 6 | 6 | 1 | 0 |  | 12.9 | *Eucalyptus grandis* (4) | 82.1 | 0.0 | 0.4 | 0.0 |
| `dec_h2tg000175l_RagTag` | dec | 50,361 | 38.5 | 6 | 6 | 0 | 0 |  | 47.1 | *Eucalyptus grandis* (4) | 86.3 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000215l_RagTag` | dec | 50,026 | 36.6 | 6 | 5 | 0 | 1 | 100.0 | 21.9 | *Eucalyptus grandis* (3) | 84.0 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000041l_RagTag` | dec | 49,453 | 39.6 | 5 | 5 | 0 | 0 |  | 33.0 | *Eucalyptus grandis* (5) | 96.7 | 0.0 | 2.6 | 0.0 |
| `dec_h1tg000159l_RagTag` | dec | 49,192 | 39.5 | 5 | 5 | 0 | 0 |  | 17.9 | *Eucalyptus grandis* (5) | 85.6 | 0.0 | 0.0 | 0.0 |
| `dec_h2tg000229l_RagTag` | dec | 49,033 | 40.4 | 5 | 5 | 0 | 0 |  | 49.6 | *Eucalyptus grandis* (4) | 91.4 | 0.0 | 0.0 | 0.0 |
| `dec_h1tg000283l_RagTag` | dec | 24,809 | 39.4 | 3 | 3 | 0 | 0 |  | 18.5 | *Eucalyptus grandis* (3) | 94.8 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000005l_RagTag` | vir | 732,536 | 39.3 | 74 | 74 | 1 | 0 |  | 28.0 | *Eucalyptus grandis* (55) | 93.4 | 0.7 | 0.8 | 0.0 |
| `vir_h2tg000057l_RagTag` | vir | 674,550 | 39.4 | 68 | 68 | 3 | 0 |  | 28.5 | *Eucalyptus grandis* (58) | 85.4 | 0.0 | 0.1 | 0.0 |
| `vir_h1tg000048l_RagTag` | vir | 576,070 | 39.7 | 58 | 58 | 3 | 0 |  | 26.9 | *Eucalyptus grandis* (41) | 84.8 | 0.1 | 0.0 | 0.0 |
| `vir_h1tg000037l_RagTag` | vir | 365,422 | 38.3 | 37 | 36 | 1 | 1 | 100.0 | 26.2 | *Eucalyptus grandis* (33) | 88.0 | 0.3 | 0.0 | 0.0 |
| `vir_h1tg000013l_head` | vir | 359,963 | 41.7 | 36 | 3 | 0 | 33 | 91.2 | 2.6 | *Eucalyptus grandis* (2) | 81.2 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000075l_RagTag` | vir | 234,310 | 39.1 | 24 | 24 | 2 | 0 |  | 27.6 | *Eucalyptus grandis* (20) | 91.3 | 0.6 | 0.3 | 0.0 |
| `vir_h1tg000277l_RagTag` | vir | 224,856 | 38.6 | 23 | 23 | 0 | 0 |  | 13.4 | *Eucalyptus grandis* (16) | 93.8 | 0.6 | 0.0 | 0.0 |
| `vir_h1tg000088l_RagTag` | vir | 166,648 | 39.6 | 17 | 17 | 0 | 0 |  | 25.4 | *Eucalyptus grandis* (12) | 86.7 | 0.9 | 0.3 | 0.0 |
| `vir_h1tg000268l_RagTag` | vir | 159,337 | 40.5 | 16 | 16 | 0 | 0 |  | 49.4 | *Eucalyptus grandis* (14) | 87.3 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000055l_RagTag` | vir | 150,044 | 40.6 | 16 | 15 | 3 | 1 | 100.0 | 21.9 | *Eucalyptus grandis* (13) | 94.7 | 0.1 | 0.4 | 0.0 |
| `vir_h1tg000345l_RagTag` | vir | 143,362 | 37.6 | 15 | 15 | 0 | 0 |  | 23.7 | *Eucalyptus grandis* (14) | 93.5 | 0.1 | 0.0 | 0.0 |
| `vir_h1tg000089l_RagTag` | vir | 139,552 | 39.4 | 14 | 14 | 1 | 0 |  | 20.5 | *Eucalyptus grandis* (9) | 88.8 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000157l_RagTag` | vir | 129,770 | 38.5 | 13 | 13 | 0 | 0 |  | 20.2 | *Eucalyptus grandis* (9) | 91.5 | 0.0 | 0.3 | 0.0 |
| `vir_h1tg000069l_RagTag` | vir | 122,550 | 41.0 | 13 | 12 | 0 | 1 | 100.0 | 43.8 | *Eucalyptus grandis* (3) | 92.2 | 1.0 | 31.2 | 0.0 |
| `vir_h2tg000184l_RagTag` | vir | 118,498 | 36.8 | 12 | 12 | 1 | 0 |  | 18.2 | *Eucalyptus grandis* (11) | 89.4 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000064l_RagTag` | vir | 115,206 | 39.3 | 12 | 12 | 0 | 0 |  | 26.4 | *Eucalyptus grandis* (10) | 89.2 | 0.2 | 0.0 | 0.0 |
| `vir_h1tg000110l_RagTag` | vir | 108,286 | 39.9 | 11 | 11 | 0 | 0 |  | 21.9 | *Eucalyptus grandis* (8) | 85.6 | 0.1 | 0.0 | 0.0 |
| `vir_h2tg000227l_RagTag` | vir | 106,878 | 36.8 | 11 | 11 | 1 | 0 |  | 21.6 | *Eucalyptus grandis* (7) | 82.3 | 0.6 | 0.0 | 0.0 |
| `vir_h1tg000112l_RagTag` | vir | 105,571 | 42.2 | 11 | 11 | 0 | 0 |  | 32.1 | *Eucalyptus grandis* (10) | 96.3 | 0.5 | 0.0 | 0.0 |
| `vir_h1tg000302l_RagTag` | vir | 101,233 | 40.2 | 11 | 10 | 1 | 1 | 100.0 | 17.3 | *Eucalyptus grandis* (9) | 83.6 | 0.0 | 0.1 | 0.0 |
| `vir_h2tg000248l_RagTag` | vir | 94,561 | 39.5 | 10 | 10 | 0 | 0 |  | 34.8 | *Eucalyptus grandis* (8) | 85.4 | 0.8 | 0.0 | 0.0 |
| `vir_h1tg000027l_RagTag` | vir | 93,280 | 38.8 | 10 | 10 | 1 | 0 |  | 39.6 | *Eucalyptus grandis* (7) | 88.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000215l_RagTag` | vir | 92,011 | 43.9 | 10 | 10 | 1 | 0 |  | 34.5 | *Eucalyptus grandis* (7) | 91.2 | 0.0 | 1.2 | 0.0 |
| `vir_h2tg000122l_RagTag` | vir | 91,669 | 37.5 | 10 | 10 | 2 | 0 |  | 20.5 | *Eucalyptus grandis* (8) | 95.8 | 0.2 | 1.4 | 0.0 |
| `vir_h2tg000021l_RagTag` | vir | 91,315 | 40.0 | 10 | 10 | 2 | 0 |  | 13.9 | *Eucalyptus grandis* (9) | 88.4 | 0.0 | 0.9 | 0.0 |
| `vir_h1tg000167l_RagTag` | vir | 86,517 | 40.7 | 9 | 9 | 0 | 0 |  | 14.5 | *Eucalyptus grandis* (9) | 88.4 | 0.0 | 1.5 | 0.0 |
| `vir_h1tg000169l_RagTag` | vir | 86,328 | 40.6 | 9 | 9 | 0 | 0 |  | 18.1 | *Eucalyptus grandis* (7) | 96.3 | 0.3 | 0.1 | 0.0 |
| `vir_h2tg000025l_RagTag` | vir | 85,740 | 39.6 | 9 | 9 | 0 | 0 |  | 34.5 | *Eucalyptus grandis* (4) | 87.1 | 0.0 | 0.3 | 0.0 |
| `vir_h2tg000323l_RagTag` | vir | 84,528 | 39.3 | 9 | 9 | 1 | 0 |  | 19.1 | *Eucalyptus grandis* (7) | 84.0 | 0.0 | 0.5 | 0.0 |
| `vir_h1tg000125l_RagTag` | vir | 83,151 | 37.5 | 9 | 9 | 0 | 0 |  | 12.4 | *Eucalyptus grandis* (4) | 87.2 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000099l_RagTag` | vir | 83,090 | 40.1 | 9 | 9 | 0 | 0 |  | 37.4 | *Eucalyptus grandis* (8) | 96.1 | 0.7 | 0.0 | 0.0 |
| `vir_h2tg000076l_RagTag` | vir | 81,443 | 39.5 | 9 | 9 | 1 | 0 |  | 25.5 | *Eucalyptus grandis* (7) | 87.7 | 0.0 | 0.9 | 0.0 |
| `vir_h1tg000278l_RagTag` | vir | 80,803 | 40.3 | 9 | 8 | 0 | 1 | 100.0 | 28.8 | *Eucalyptus grandis* (6) | 93.8 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000189l_RagTag` | vir | 79,356 | 40.0 | 8 | 8 | 0 | 0 |  | 34.7 | *Eucalyptus grandis* (5) | 84.0 | 3.1 | 0.0 | 0.0 |
| `vir_h2tg000035l_RagTag` | vir | 78,921 | 40.0 | 8 | 8 | 0 | 0 |  | 34.6 | *Eucalyptus grandis* (7) | 92.4 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000341l_RagTag` | vir | 75,927 | 38.9 | 8 | 8 | 2 | 0 |  | 23.0 | *Eucalyptus grandis* (7) | 86.1 | 0.0 | 0.6 | 0.0 |
| `vir_h1tg000151l_RagTag` | vir | 75,139 | 37.2 | 8 | 8 | 0 | 0 |  | 64.7 | *Eucalyptus grandis* (6) | 89.1 | 0.0 | 4.6 | 0.0 |
| `vir_h2tg000052l_RagTag` | vir | 73,890 | 38.1 | 8 | 8 | 0 | 0 |  | 20.3 | *Eucalyptus grandis* (7) | 90.0 | 0.0 | 1.7 | 0.0 |
| `vir_h2tg000255l_RagTag` | vir | 73,031 | 39.1 | 8 | 8 | 0 | 0 |  | 30.7 | *Eucalyptus grandis* (6) | 89.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000142l_RagTag` | vir | 72,868 | 39.1 | 8 | 8 | 1 | 0 |  | 22.6 | *Eucalyptus grandis* (6) | 93.2 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000287l_RagTag` | vir | 71,082 | 39.8 | 8 | 7 | 0 | 1 | 100.0 | 26.1 | *Eucalyptus grandis* (5) | 88.5 | 0.3 | 0.5 | 0.0 |
| `vir_h1tg000390l_RagTag` | vir | 69,858 | 39.8 | 7 | 7 | 0 | 0 |  | 52.1 | *Eucalyptus grandis* (4) | 85.2 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000114l_RagTag` | vir | 69,559 | 41.0 | 7 | 7 | 0 | 0 |  | 35.0 | *Eucalyptus grandis* (6) | 94.4 | 0.0 | 0.2 | 0.0 |
| `vir_h1tg000202l_RagTag` | vir | 67,619 | 38.4 | 7 | 7 | 1 | 0 |  | 39.3 | *Eucalyptus grandis* (5) | 86.4 | 0.2 | 0.0 | 0.0 |
| `vir_h2tg000254l_RagTag` | vir | 67,032 | 39.1 | 7 | 7 | 0 | 0 |  | 16.7 | *Eucalyptus grandis* (7) | 94.9 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000216l_RagTag` | vir | 64,257 | 40.2 | 7 | 7 | 0 | 0 |  | 39.3 | *Eucalyptus grandis* (7) | 86.3 | 0.0 | 0.5 | 0.0 |
| `vir_h1tg000301l_RagTag` | vir | 63,721 | 39.4 | 7 | 7 | 0 | 0 |  | 14.9 | *Eucalyptus grandis* (6) | 82.9 | 0.2 | 0.2 | 0.0 |
| `vir_h1tg000325l_RagTag` | vir | 61,340 | 37.9 | 7 | 7 | 0 | 0 |  | 60.6 | *Eucalyptus grandis* (6) | 90.6 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000222l_RagTag` | vir | 60,808 | 39.6 | 7 | 7 | 1 | 0 |  | 27.8 | *Eucalyptus grandis* (4) | 81.3 | 0.2 | 0.0 | 0.0 |
| `vir_h2tg000085l_RagTag` | vir | 60,254 | 40.8 | 7 | 7 | 0 | 0 |  | 26.7 | *Eucalyptus grandis* (7) | 95.7 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000231l_RagTag` | vir | 60,014 | 39.2 | 7 | 6 | 0 | 1 |  | 16.0 | *Eucalyptus grandis* (4) | 80.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000391l_RagTag` | vir | 59,526 | 39.3 | 6 | 6 | 0 | 0 |  | 22.7 | *Eucalyptus grandis* (6) | 93.9 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000222l_RagTag` | vir | 59,041 | 38.7 | 6 | 6 | 0 | 0 |  | 30.6 | *Eucalyptus grandis* (4) | 91.0 | 0.2 | 0.3 | 0.0 |
| `vir_h1tg000315l_RagTag` | vir | 58,950 | 39.5 | 6 | 6 | 0 | 0 |  | 33.5 | *Eucalyptus grandis* (5) | 92.4 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000239l_RagTag` | vir | 58,513 | 42.4 | 6 | 6 | 0 | 0 |  | 45.4 | *Eucalyptus grandis* (6) | 85.2 | 2.1 | 0.0 | 0.0 |
| `vir_h1tg000281l_RagTag` | vir | 58,112 | 42.6 | 6 | 6 | 0 | 0 |  | 27.9 | *Eucalyptus grandis* (5) | 91.7 | 0.5 | 0.1 | 0.0 |
| `vir_h2tg000276l_RagTag` | vir | 57,809 | 37.0 | 6 | 6 | 3 | 0 |  | 12.4 | *Syzygium oleosum* (3) | 81.8 | 0.3 | 0.0 | 0.0 |
| `vir_h1tg000247l_RagTag` | vir | 57,797 | 39.1 | 6 | 6 | 0 | 0 |  | 25.7 | *Eucalyptus grandis* (3) | 88.8 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000135l_RagTag` | vir | 57,292 | 41.3 | 6 | 6 | 0 | 0 |  | 29.8 | *Eucalyptus grandis* (5) | 90.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000191l_RagTag` | vir | 57,290 | 41.9 | 6 | 6 | 0 | 0 |  | 30.8 | *Eucalyptus grandis* (4) | 93.8 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000061l_RagTag` | vir | 56,644 | 39.3 | 6 | 6 | 1 | 0 |  | 33.6 | *Eucalyptus grandis* (5) | 81.1 | 0.0 | 0.6 | 0.0 |
| `vir_h1tg000070l_RagTag` | vir | 56,479 | 37.9 | 6 | 6 | 0 | 0 |  | 40.0 | *Eucalyptus grandis* (6) | 90.5 | 0.4 | 0.0 | 0.0 |
| `vir_h1tg000235l_RagTag` | vir | 56,037 | 40.9 | 6 | 6 | 0 | 0 |  | 14.4 | *Eucalyptus grandis* (5) | 90.2 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000332l_RagTag` | vir | 55,516 | 40.1 | 6 | 6 | 1 | 0 |  | 25.8 | *Eucalyptus grandis* (6) | 97.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000045l_RagTag` | vir | 51,925 | 35.4 | 6 | 6 | 0 | 0 |  | 16.5 | *Eucalyptus grandis* (3) | 89.6 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000162l_RagTag` | vir | 51,597 | 38.4 | 6 | 6 | 2 | 0 |  | 13.6 | *Eucalyptus grandis* (3) | 87.2 | 0.6 | 2.3 | 0.0 |
| `vir_h1tg000373l_RagTag` | vir | 51,358 | 39.6 | 6 | 6 | 0 | 0 |  | 19.4 | *Eucalyptus grandis* (4) | 95.9 | 0.0 | 0.0 | 0.0 |
| `vir_h2tg000279l_RagTag` | vir | 46,953 | 40.2 | 5 | 5 | 0 | 0 |  | 48.1 | *Eucalyptus grandis* (3) | 91.3 | 0.0 | 0.7 | 0.0 |
| `vir_h1tg000024l_RagTag` | vir | 46,767 | 39.5 | 5 | 5 | 0 | 0 |  | 29.1 | *Eucalyptus grandis* (3) | 84.5 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000203l_RagTag` | vir | 44,949 | 37.7 | 5 | 5 | 1 | 0 |  | 10.4 | *Eucalyptus grandis* (3) | 80.3 | 0.0 | 0.0 | 0.0 |
| `vir_h1tg000192l_RagTag` | vir | 44,039 | 39.1 | 5 | 5 | 0 | 0 |  | 34.4 | *Eucalyptus grandis* (4) | 90.1 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000182l` | copy | 273,399 | 40.6 | 28 | 28 | 2 | 0 |  | 30.5 | *Eucalyptus grandis* (23) | 86.7 | 0.0 | 0.1 | 0.0 |
| `una_h1tg000093l` | copy | 257,791 | 38.5 | 26 | 26 | 0 | 0 |  | 25.4 | *Eucalyptus grandis* (17) | 85.2 | 0.4 | 0.0 | 0.0 |
| `una_h1tg000043l` | copy | 252,734 | 39.4 | 26 | 26 | 2 | 0 |  | 35.1 | *Eucalyptus grandis* (20) | 90.2 | 0.1 | 0.0 | 0.0 |
| `una_h1tg000119l` | copy | 194,925 | 39.8 | 20 | 19 | 1 | 1 | 100.0 | 30.4 | *Eucalyptus grandis* (16) | 86.3 | 0.4 | 0.6 | 0.0 |
| `una_h2tg000095l` | copy | 186,095 | 38.5 | 19 | 19 | 0 | 0 |  | 34.9 | *Eucalyptus grandis* (17) | 91.7 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000022l` | copy | 170,643 | 38.1 | 18 | 18 | 2 | 0 |  | 32.2 | *Eucalyptus grandis* (15) | 86.8 | 0.2 | 0.0 | 0.0 |
| `una_h1tg000163l` | copy | 156,792 | 38.5 | 16 | 16 | 1 | 0 |  | 34.8 | *Eucalyptus grandis* (10) | 81.8 | 0.0 | 0.3 | 0.0 |
| `una_h1tg000106l` | copy | 154,828 | 39.0 | 16 | 16 | 0 | 0 |  | 23.1 | *Eucalyptus grandis* (12) | 83.7 | 0.4 | 0.0 | 0.0 |
| `una_h2tg000127l` | copy | 153,569 | 38.9 | 16 | 16 | 1 | 0 |  | 34.5 | *Eucalyptus grandis* (12) | 89.1 | 0.0 | 0.6 | 0.0 |
| `una_h2tg000247l` | copy | 147,587 | 40.0 | 15 | 15 | 0 | 0 |  | 13.4 | *Eucalyptus grandis* (14) | 88.3 | 0.5 | 0.9 | 0.0 |
| `una_h1tg000297l` | copy | 143,285 | 38.9 | 15 | 15 | 2 | 0 |  | 21.3 | *Eucalyptus grandis* (12) | 85.0 | 0.7 | 0.1 | 0.0 |
| `una_h1tg000329l` | copy | 135,646 | 39.9 | 14 | 14 | 0 | 0 |  | 21.7 | *Eucalyptus grandis* (11) | 90.0 | 0.1 | 0.2 | 1.1 |
| `una_h1tg000223l` | copy | 133,362 | 40.0 | 14 | 14 | 0 | 0 |  | 28.6 | *Eucalyptus grandis* (6) | 88.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000046l` | copy | 124,889 | 37.9 | 13 | 13 | 1 | 0 |  | 18.2 | *Eucalyptus grandis* (11) | 90.3 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000265l` | copy | 114,851 | 38.6 | 12 | 11 | 0 | 1 | 99.9 | 31.0 | *Eucalyptus grandis* (8) | 90.4 | 0.1 | 0.0 | 0.0 |
| `una_h1tg000254l` | copy | 110,551 | 41.3 | 12 | 12 | 0 | 0 |  | 34.6 | *Eucalyptus grandis* (10) | 89.2 | 0.1 | 1.2 | 0.0 |
| `una_h2tg000163l` | copy | 109,509 | 37.5 | 11 | 11 | 0 | 0 |  | 17.0 | *Eucalyptus grandis* (9) | 89.5 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000220l` | copy | 102,889 | 40.8 | 11 | 11 | 0 | 0 |  | 36.4 | *Eucalyptus grandis* (11) | 87.8 | 0.4 | 0.3 | 0.0 |
| `una_h2tg000336l` | copy | 100,469 | 39.9 | 11 | 10 | 2 | 1 | 100.0 | 13.0 | *Eucalyptus grandis* (7) | 86.6 | 0.0 | 0.3 | 0.0 |
| `una_h2tg000296l` | copy | 99,918 | 39.4 | 10 | 10 | 0 | 0 |  | 34.7 | *Eucalyptus grandis* (10) | 93.8 | 0.0 | 0.3 | 0.0 |
| `una_h2tg000207l` | copy | 98,194 | 39.6 | 10 | 10 | 0 | 0 |  | 27.7 | *Eucalyptus grandis* (9) | 84.8 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000337l` | copy | 95,037 | 40.0 | 10 | 10 | 1 | 0 |  | 25.0 | *Eucalyptus grandis* (5) | 82.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000190l` | copy | 93,932 | 42.1 | 10 | 10 | 0 | 0 |  | 24.9 | *Eucalyptus grandis* (4) | 90.8 | 0.1 | 0.0 | 0.0 |
| `una_h2tg000062l` | copy | 93,832 | 39.2 | 10 | 10 | 0 | 0 |  | 23.2 | *Eucalyptus grandis* (7) | 95.5 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000109l` | copy | 93,134 | 37.1 | 10 | 10 | 3 | 0 |  | 14.1 | *Eucalyptus grandis* (7) | 84.2 | 0.0 | 0.1 | 0.0 |
| `una_h1tg000245l` | copy | 89,582 | 39.4 | 9 | 9 | 0 | 0 |  | 24.9 | *Eucalyptus grandis* (8) | 91.6 | 0.0 | 0.5 | 0.0 |
| `una_h2tg000283l` | copy | 88,118 | 38.8 | 9 | 9 | 0 | 0 |  | 27.8 | *Eucalyptus grandis* (6) | 81.2 | 0.0 | 0.2 | 0.0 |
| `una_h1tg000370l` | copy | 84,247 | 38.3 | 9 | 9 | 1 | 0 |  | 25.6 | *Eucalyptus grandis* (6) | 83.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000117l` | copy | 84,200 | 39.9 | 9 | 9 | 0 | 0 |  | 30.6 | *Eucalyptus grandis* (8) | 88.7 | 0.0 | 0.2 | 0.0 |
| `una_h2tg000181l` | copy | 81,907 | 38.8 | 9 | 9 | 2 | 0 |  | 24.6 | *Eucalyptus grandis* (8) | 84.0 | 0.5 | 0.0 | 0.1 |
| `una_h2tg000169l` | copy | 81,253 | 37.7 | 9 | 8 | 0 | 1 | 100.0 | 34.6 | *Eucalyptus grandis* (7) | 84.2 | 1.5 | 0.3 | 0.0 |
| `una_h1tg000136l` | copy | 80,047 | 37.5 | 9 | 8 | 0 | 1 | 100.0 | 32.4 | *Eucalyptus grandis* (7) | 85.4 | 1.2 | 0.4 | 0.3 |
| `una_h1tg000226l` | copy | 79,777 | 39.0 | 8 | 8 | 0 | 0 |  | 44.3 | *Eucalyptus grandis* (7) | 89.3 | 6.3 | 0.3 | 0.0 |
| `una_h1tg000017l` | copy | 79,237 | 39.4 | 8 | 8 | 1 | 0 |  | 25.0 | *Eucalyptus grandis* (4) | 85.6 | 0.6 | 0.5 | 0.2 |
| `una_h1tg000170l` | copy | 79,175 | 38.9 | 8 | 8 | 1 | 0 |  | 22.5 | *Eucalyptus grandis* (5) | 80.1 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000087l` | copy | 77,838 | 42.1 | 8 | 8 | 0 | 0 |  | 17.7 | *Syzygium oleosum* (4) | 84.1 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000069l` | copy | 77,812 | 37.6 | 8 | 8 | 0 | 0 |  | 37.0 | *Eucalyptus grandis* (7) | 89.2 | 1.2 | 0.0 | 0.0 |
| `una_h2tg000101l` | copy | 77,681 | 40.5 | 8 | 8 | 0 | 0 |  | 46.7 | *Eucalyptus grandis* (6) | 86.6 | 0.2 | 0.0 | 0.0 |
| `una_h1tg000349l` | copy | 77,156 | 39.6 | 8 | 8 | 0 | 0 |  | 26.2 | *Eucalyptus grandis* (6) | 90.0 | 0.0 | 0.1 | 0.0 |
| `una_h1tg000232l` | copy | 76,432 | 41.1 | 8 | 8 | 0 | 0 |  | 37.2 | *Eucalyptus grandis* (7) | 84.4 | 0.0 | 7.8 | 0.0 |
| `una_h2tg000264l` | copy | 75,405 | 40.0 | 8 | 8 | 0 | 0 |  | 43.2 | *Eucalyptus grandis* (7) | 93.6 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000149l` | copy | 74,212 | 38.4 | 8 | 8 | 0 | 0 |  | 22.2 | *Eucalyptus grandis* (5) | 89.5 | 0.3 | 0.0 | 0.0 |
| `una_h1tg000358l` | copy | 73,921 | 40.8 | 8 | 8 | 0 | 0 |  | 28.7 | *Eucalyptus grandis* (8) | 81.2 | 0.6 | 0.4 | 0.0 |
| `una_h2tg000155l` | copy | 73,670 | 39.5 | 8 | 8 | 0 | 0 |  | 20.4 | *Eucalyptus grandis* (8) | 83.3 | 0.5 | 0.3 | 0.0 |
| `una_h2tg000103l` | copy | 73,074 | 37.2 | 8 | 8 | 0 | 0 |  | 32.1 | *Eucalyptus grandis* (6) | 86.2 | 12.2 | 0.0 | 0.0 |
| `una_h2tg000226l` | copy | 72,915 | 40.3 | 8 | 8 | 1 | 0 |  | 19.1 | *Eucalyptus grandis* (5) | 94.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000208l` | copy | 72,343 | 39.0 | 8 | 8 | 0 | 0 |  | 33.7 | *Eucalyptus grandis* (6) | 83.9 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000016l` | copy | 70,843 | 40.8 | 8 | 8 | 0 | 0 |  | 37.7 | *Eucalyptus grandis* (4) | 90.1 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000260l` | copy | 70,683 | 38.1 | 8 | 7 | 0 | 1 | 100.0 | 31.0 | *Eucalyptus grandis* (5) | 83.8 | 0.0 | 2.0 | 0.0 |
| `una_h1tg000316l` | copy | 69,760 | 39.3 | 7 | 7 | 1 | 0 |  | 39.7 | *Eucalyptus grandis* (6) | 83.2 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000147l` | copy | 69,354 | 39.8 | 7 | 7 | 0 | 0 |  | 37.9 | *Eucalyptus grandis* (7) | 89.6 | 0.9 | 0.0 | 0.0 |
| `una_h2tg000202l` | copy | 69,170 | 39.1 | 7 | 7 | 1 | 0 |  | 15.1 | *Eucalyptus grandis* (6) | 88.7 | 0.0 | 0.3 | 0.0 |
| `una_h1tg000310l` | copy | 69,103 | 39.5 | 7 | 7 | 0 | 0 |  | 24.9 | *Eucalyptus grandis* (3) | 86.5 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000174l` | copy | 68,000 | 37.9 | 7 | 7 | 1 | 0 |  | 32.6 | *Eucalyptus grandis* (3) | 80.1 | 2.4 | 0.0 | 0.0 |
| `una_h1tg000195l` | copy | 67,725 | 37.8 | 7 | 7 | 0 | 0 |  | 45.5 | *Eucalyptus grandis* (7) | 88.8 | 0.1 | 6.8 | 0.0 |
| `una_h1tg000395l` | copy | 67,276 | 38.9 | 7 | 7 | 0 | 0 |  | 47.1 | *Eucalyptus grandis* (6) | 82.9 | 1.9 | 0.0 | 0.0 |
| `una_h2tg000192l` | copy | 66,744 | 38.0 | 7 | 7 | 1 | 0 |  | 34.4 | *Eucalyptus grandis* (5) | 87.9 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000103l` | copy | 66,274 | 41.1 | 7 | 7 | 0 | 0 |  | 21.1 | *Eucalyptus grandis* (7) | 79.6 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000309l` | copy | 65,049 | 38.9 | 7 | 7 | 0 | 0 |  | 29.9 | *Eucalyptus grandis* (5) | 87.8 | 1.1 | 0.0 | 0.0 |
| `una_h1tg000092l` | copy | 64,595 | 36.3 | 7 | 7 | 0 | 0 |  | 35.5 | *Syzygium oleosum* (5) | 82.9 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000088l` | copy | 64,153 | 39.6 | 7 | 7 | 0 | 0 |  | 25.9 | *Eucalyptus grandis* (7) | 95.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000214l` | copy | 63,721 | 39.6 | 7 | 7 | 1 | 0 |  | 29.6 | *Eucalyptus grandis* (5) | 82.7 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000242l` | copy | 63,177 | 39.8 | 7 | 7 | 0 | 0 |  | 18.3 | *Eucalyptus grandis* (3) | 78.3 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000201l` | copy | 63,097 | 37.3 | 7 | 7 | 0 | 0 |  | 17.6 | *Eucalyptus grandis* (6) | 92.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000139l` | copy | 62,942 | 40.0 | 7 | 7 | 0 | 0 |  | 34.9 | *Eucalyptus grandis* (3) | 85.1 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000193l` | copy | 62,360 | 39.4 | 7 | 7 | 0 | 0 |  | 49.1 | *Eucalyptus grandis* (7) | 89.2 | 0.0 | 1.1 | 0.0 |
| `una_h1tg000307l` | copy | 62,345 | 40.0 | 7 | 7 | 2 | 0 |  | 28.7 | *Eucalyptus grandis* (6) | 83.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000143l` | copy | 62,248 | 40.9 | 7 | 7 | 1 | 0 |  | 30.2 | *Eucalyptus grandis* (7) | 86.6 | 0.0 | 0.1 | 0.0 |
| `una_h2tg000107l` | copy | 61,942 | 40.2 | 7 | 7 | 0 | 0 |  | 39.7 | *Eucalyptus grandis* (6) | 88.3 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000087l` | copy | 61,585 | 40.0 | 7 | 7 | 0 | 0 |  | 34.9 | *Eucalyptus grandis* (7) | 88.8 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000281l` | copy | 60,273 | 37.1 | 7 | 6 | 0 | 1 | 100.0 | 41.0 | *Eucalyptus grandis* (4) | 86.4 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000082l` | copy | 59,854 | 37.2 | 6 | 6 | 0 | 0 |  | 14.9 | *Eucalyptus grandis* (6) | 89.8 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000104l` | copy | 59,622 | 40.8 | 6 | 6 | 0 | 0 |  | 29.4 | *Eucalyptus grandis* (4) | 84.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000078l` | copy | 59,515 | 39.8 | 6 | 6 | 1 | 0 |  | 26.8 | *Psidium guajava* (2) | 86.7 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000274l` | copy | 58,353 | 38.2 | 6 | 6 | 0 | 0 |  | 48.9 | *Eucalyptus grandis* (3) | 86.5 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000256l` | copy | 57,093 | 38.0 | 6 | 6 | 0 | 0 |  | 19.8 | *Eucalyptus grandis* (5) | 93.9 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000059l` | copy | 56,707 | 38.3 | 6 | 6 | 0 | 0 |  | 11.8 | *Eucalyptus grandis* (4) | 85.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000314l` | copy | 56,387 | 39.0 | 6 | 6 | 0 | 0 |  | 49.2 | *Eucalyptus grandis* (4) | 87.9 | 0.0 | 4.5 | 0.0 |
| `una_h1tg000132l` | copy | 56,225 | 39.9 | 6 | 6 | 1 | 0 |  | 24.6 | *Eucalyptus grandis* (2) | 83.5 | 0.0 | 0.8 | 0.0 |
| `una_h2tg000024l` | copy | 56,188 | 39.4 | 6 | 6 | 1 | 0 |  | 24.3 | *Eucalyptus grandis* (4) | 87.8 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000133l` | copy | 54,989 | 38.8 | 6 | 6 | 1 | 0 |  | 23.7 | *Eucalyptus grandis* (3) | 83.3 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000328l` | copy | 54,911 | 40.4 | 6 | 6 | 0 | 0 |  | 31.2 | *Eucalyptus grandis* (4) | 97.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000086l` | copy | 54,417 | 39.9 | 6 | 6 | 1 | 0 |  | 46.3 | *Eucalyptus grandis* (4) | 81.9 | 2.2 | 0.0 | 0.0 |
| `una_h2tg000268l` | copy | 53,866 | 39.4 | 6 | 6 | 0 | 0 |  | 34.7 | *Eucalyptus grandis* (5) | 83.2 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000306l` | copy | 53,844 | 38.3 | 6 | 6 | 1 | 0 |  | 19.0 | *Rhodamnia argentea* (3) | 87.2 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000068l` | copy | 53,717 | 41.1 | 6 | 6 | 0 | 0 |  | 19.3 | *Eucalyptus grandis* (4) | 94.6 | 0.0 | 0.7 | 0.0 |
| `una_h1tg000131l` | copy | 53,652 | 39.9 | 6 | 6 | 1 | 0 |  | 33.7 | *Eucalyptus grandis* (4) | 92.1 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000392l` | copy | 53,423 | 41.9 | 6 | 6 | 0 | 0 |  | 31.2 | *Eucalyptus grandis* (6) | 89.8 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000381l` | copy | 53,386 | 40.5 | 6 | 6 | 0 | 0 |  | 33.6 | *Eucalyptus grandis* (6) | 94.0 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000348l` | copy | 53,329 | 38.4 | 6 | 6 | 0 | 0 |  | 37.5 | *Eucalyptus grandis* (6) | 89.0 | 2.4 | 0.0 | 0.0 |
| `una_h1tg000210l` | copy | 53,228 | 39.1 | 6 | 6 | 0 | 0 |  | 23.0 | *Eucalyptus grandis* (4) | 91.5 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000139l` | copy | 53,218 | 40.0 | 6 | 6 | 0 | 0 |  | 31.5 | *Eucalyptus grandis* (6) | 92.1 | 0.0 | 2.6 | 0.0 |
| `una_h1tg000385l` | copy | 52,839 | 39.8 | 6 | 6 | 1 | 0 |  | 28.1 | *Eucalyptus grandis* (4) | 85.9 | 0.5 | 0.0 | 0.0 |
| `una_h1tg000356l` | copy | 51,892 | 39.9 | 6 | 5 | 0 | 1 | 100.0 | 24.8 | *Eucalyptus grandis* (2) | 81.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000188l` | copy | 51,613 | 39.4 | 6 | 5 | 0 | 1 | 100.0 | 19.7 | *Eucalyptus grandis* (4) | 91.4 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000148l` | copy | 51,224 | 39.9 | 6 | 6 | 1 | 0 |  | 38.9 | *Eucalyptus grandis* (4) | 82.4 | 0.0 | 1.2 | 0.0 |
| `una_h1tg000350l` | copy | 51,001 | 39.0 | 6 | 6 | 0 | 0 |  | 33.5 | *Eucalyptus grandis* (5) | 93.9 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000275l` | copy | 49,650 | 38.9 | 5 | 5 | 1 | 0 |  | 13.2 | *Syzygium oleosum* (2) | 79.8 | 0.0 | 0.4 | 0.3 |
| `una_h1tg000353l` | copy | 49,002 | 38.2 | 5 | 5 | 0 | 0 |  | 38.2 | *Eucalyptus grandis* (2) | 82.3 | 0.0 | 0.5 | 0.0 |
| `una_h2tg000119l` | copy | 48,777 | 37.8 | 5 | 5 | 0 | 0 |  | 54.3 | *Eucalyptus grandis* (5) | 90.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000393l` | copy | 47,224 | 40.3 | 5 | 5 | 0 | 0 |  | 41.2 | *Eucalyptus grandis* (5) | 86.2 | 2.7 | 0.0 | 0.0 |
| `una_h2tg000295l` | copy | 46,929 | 38.6 | 5 | 5 | 0 | 0 |  | 20.8 | *Eucalyptus grandis* (4) | 85.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000021l` | copy | 46,544 | 40.2 | 5 | 5 | 0 | 0 |  | 47.2 | *Eucalyptus grandis* (4) | 85.0 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000363l` | copy | 44,597 | 40.8 | 5 | 5 | 1 | 0 |  | 17.6 | *Eucalyptus grandis* (5) | 79.4 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000230l` | copy | 43,345 | 40.0 | 5 | 5 | 0 | 0 |  | 35.4 | *Eucalyptus grandis* (3) | 86.5 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000317l` | copy | 41,737 | 38.0 | 5 | 4 | 0 | 1 | 100.0 | 16.3 | *Eucalyptus grandis* (3) | 96.1 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000311l` | copy_lower_quality | 217,880 | 40.8 | 22 | 22 | 1 | 0 |  | 24.5 | *Eucalyptus grandis* (17) | 81.5 | 0.0 | 0.2 | 0.0 |
| `una_h1tg000095l` | rdna | 593,056 | 54.7 | 60 | 50 | 1 | 10 |  | 43.8 | *Lagerstroemia indica* (38) | 94.3 | 0.0 | 0.0 | 43.4 |
| `una_h1tg000388l` | telomere | 35,155 | 42.9 | 4 | 0 | 0 | 4 | 100.0 | 0.0 |  |  | 0.0 | 0.0 | 0.0 |
| `una_h1tg000251l` | other_organism | 116,421 | 55.1 | 12 | 2 | 2 | 0 |  | 25.6 | *Recurvomyces mirabilis* (3) | 74.6 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000343l` | other_organism | 86,414 | 55.4 | 9 | 2 | 1 | 0 |  | 21.0 | *Baudoinia panamericana UAMH 10762* (3) | 76.0 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000197l` | other_organism | 86,306 | 55.4 | 9 | 0 | 1 | 0 |  | 13.4 | *Zasmidium cellare ATCC 36951* (2) | 74.3 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000016l` | other_organism | 56,568 | 55.0 | 6 | 0 | 1 | 0 |  | 20.7 | *Trichophyton verrucosum HKI 0517* (1) | 74.8 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000257l` | other_organism | 54,413 | 55.1 | 6 | 0 | 0 | 0 |  | 26.6 | *Cladosporium halotolerans* (1) | 76.2 | 0.0 | 0.0 | 0.0 |
| `una_h1tg000344l` | other_organism | 53,318 | 55.5 | 6 | 0 | 0 | 0 |  | 12.1 | *Zasmidium cellare ATCC 36951* (1) | 77.6 | 0.0 | 0.0 | 0.0 |
| `una_h2tg000145l` | other_organism | 50,302 | 30.7 | 6 | 0 | 0 | 0 |  | 77.1 | *Neocatenulostroma microsporum* (3) | 85.4 | 0.0 | 77.1 | 0.0 |
| `una_h1tg000308l` | other_organism | 30,917 | 55.3 | 4 | 0 | 1 | 0 |  | 32.7 | *Recurvomyces mirabilis* (1) | 75.3 | 0.0 | 0.0 | 0.0 |

</details>

### What this check cannot show

- **The organism's species.** BLAST places it in an order of fungi, but no close relative is in the database, and the eight contigs hold none of the rRNA genes by which fungi are usually named (see *Naming the other organism*).
- **Whether an unplaced contig is a copy.** BLAST shows that the 171 unplaced contigs are eucalypt sequence. It does not show whether any of them repeats sequence that is already in a chromosome. The next section does: 167 of them do.
- **Foreign sequence that is in no database and in no contig.** The BLAST check covers what was assembled. DNA of other organisms that is only in the reads comes later, from the reads that do not map.
- **The other 40 libraries.** The read screen covered eight. Mapping will show the rest.
- **Each copy on its own.** The comparison of 21-mer depth between a copy and its flanks is sound for the 106 together but coarse for any one of them. Depth on the stretch of chromosome that a copy repeats is the better test: ordinary depth for a second assembly of one place, double depth for a real duplication. The probe has since given it for one branch (*Copy number*, *What is excluded*), and the mapping of all libraries will repeat it.
- **Which assembly is wrong.** The 106 copies and their chromosomes are two assemblies of the same 8.74 Mbp, and they differ at 586 places (67 per Mbp, two-thirds of them insertions or deletions). At each place one of the two is wrong, and these data do not say which. The pooled short reads will.

## Duplicate contigs

The check of the 117 unassigned contigs found that 107 of them are second copies of chromosome sequence. The 171 unplaced contigs inside the two haplotype files had not been tested for that. A reference should hold each stretch of the genome once per haplotype: where it holds one twice, the reads from it have two equally good places to map and the stretch is lost to the analysis. So one rule is applied to all 288 contigs outside the chromosomes, and every contig that it marks is left out of the reference.

**The rule.** A contig is a duplicate if at least 90% of it is matched by one other sequence of the reference, in alignments that each differ at 1% of their positions at most. Both numbers are set in `config.yaml`.

- **Other sequence, step 1:** a chromosome of either haplotype, or an organelle genome.
- **Other sequence, step 2:** a longer contig that is itself kept. The contigs that step 1 leaves are tested from the longest to the shortest, so of two contigs that repeat each other the longer one stays.
- **Alignments:** the ones minimap2 marks as primary. For each part of the contig that is the one place it matches best.
- **Differing positions:** mismatches and gaps over the columns of an alignment, each gap counted once whatever its length.
- **Matched:** the bases of the contig that these alignments cover, or the bases that they cover in the other sequence if that is fewer. So a long array of repeats that aligns piece by piece onto a shorter array is matched only as far as the shorter one goes. It is a percentage of the contig's bases that are not N.
- **Whole contigs.** A contig is left out whole or kept whole. Nothing is trimmed.

| Step | Rule | Command |
|---|---|---|
| The 288 contigs, named as in the reference, and the 22 chromosomes and organelle genomes | `dup_sequences` | `seqkit grep -r -p '^Chr'`, `seqkit replace` |
| Step 1: align every contig to the chromosomes and organelles, all in one target file | `dup_align_chromosomes` | `minimap2 -cx asm20 --eqx <chromosomes and organelles> <contigs>` |
| The contigs that step 1 leaves | `dup_left` | `scripts/find_duplicates.py --left` |
| Step 2: align those contigs to each other, one target contig at a time | `dup_align_contigs` | `minimap2 -cx asm20 --eqx <one contig> <the other contigs>` |
| Apply the rule; table and summary | `dup_table` | `scripts/find_duplicates.py` |
| Leave the duplicates out of the reference | `build_reference` | `seqkit grep -v -f <names of the duplicates>` |
| 21-mers of each left-out contig that are in the reference built without it | `duplicates_in_reference` | `mash sketch -i -k 21 -s 5000`, then `mash screen <sketches> <reference>` |

Step 2 uses one run per target contig because minimap2's mode for aligning a set of sequences to itself (`-X`) keeps every chain it finds. On the contigs that are long arrays of repeats it had not finished after 13 minutes.

**Result.** 274 of the 288 contigs are duplicates.

| Set | Contigs | Length (bp) | Duplicates | Their length (bp) | Kept | Their length (bp) |
|---|---|---|---|---|---|---|
| Unplaced, *decipiens*-like haplotype | 100 | 19,515,047 | 97 | 10,903,197 | 3 | 8,611,850 |
| Unplaced, *virginea*-like haplotype | 71 | 8,300,348 | 70 | 8,160,796 | 1 | 139,552 |
| Unassigned: copy | 106 | 8,742,580 | 106 | 8,742,580 | 0 | 0 |
| Unassigned: copy of lower quality | 1 | 217,880 | 1 | 217,880 | 0 | 0 |
| Unassigned: rDNA array | 1 | 593,056 | 0 | 0 | 1 | 593,056 |
| Unassigned: telomere array | 1 | 35,155 | 0 | 0 | 1 | 35,155 |
| Unassigned: other organism | 8 | 534,659 | 0 | 0 | 8 | 534,659 |
| All | 288 | 37,938,725 | 274 | 28,024,453 | 14 | 9,914,272 |

- **167 of the 171 unplaced contigs are duplicates** (19.06 of 27.82 Mbp). 155 repeat a chromosome of their own haplotype, 11 a chromosome of the other haplotype, and one repeats another unplaced contig.
- **The 117 unassigned contigs come out as before.** The rule marks the 107 that the earlier check had grouped as copies, and none of the other ten.
- **Nearly all are clean copies.** 270 of the 274 are covered from their first base to their last by one alignment. 267 are matched at 99.9% or more, and 270 are 99.9% identical or more to what they repeat (median 99.99%).
- **One copy of one place.** The stretch of the other sequence that matches a duplicate is 0.946 to 1.048 times as long as the contig, and within 1% of its length for 264 of them.
- **Two duplicates repeat a kept contig, not a chromosome.** `dec_h1tg000050l` (890,562 bp) lies whole inside `dec_h2tg000022l`, at bases 932,412–1,818,953. `una_h1tg000363l` (44,597 bp) lies inside `dec_h2tg000013l_RagTag`.
- **The reads had already shown the symptom.** In the test mapping of branch A to both haplotypes with all unplaced contigs in (12 December, `notes/mm_analysis_ideas.md`), the unplaced *virginea*-like contigs had a depth of 9.8× from all reads and 0.1× from reads that map to one place only. The unplaced *decipiens*-like contigs fell from 14.0× to 6.6×.
- **The reference keeps what was left out.** After the reference was built, each left-out contig's 21-mers were looked for in it. 272 of the 274 contigs have 99.6% of them or more in the reference. The two others are `una_h1tg000311l` (97.8%, whose missing 21-mers are errors in the contig, see *Copies*) and `vir_h1tg000013l_head` (98.6%).

**The seven duplicates that are matched at less than 99.9%:**

| Contig | Length (bp) | Matched (%) | By | Identity (%) | What is not matched |
|---|---|---|---|---|---|
| `dec_h2tg000153l_RagTag` | 62,457 | 94.56 | `dec_Chr07_RagTag` | 99.89 | Its last 3.4 kb do not align. 99.7% of its 21-mers are in the reference |
| `vir_h1tg000268l_RagTag` | 159,337 | 94.71 | `dec_Chr02_RagTag` | 99.27 | Its last 8.4 kb align, but differ at more than 1% of positions. 99.96% of its 21-mers are in the reference |
| `vir_h1tg000013l_head` | 359,963 | 94.81 | `dec_Chr04_RagTag` | 99.93 | Aligned end to end. The contig is 18.7 kb longer than its stretch of the chromosome |
| `dec_h2tg000258l_RagTag` | 157,988 | 96.09 | `dec_Chr07_RagTag` | 100.00 | Aligned end to end. The contig has one stretch of 6,172 bp that the chromosome lacks |
| `una_h1tg000311l` | 217,880 | 98.76 | `vir_Chr05_RagTag` | 99.81 | Two alignments with 2.7 kb between them |
| `dec_h1tg000050l` | 890,562 | 99.55 | `dec_h2tg000022l` | 100.00 | Aligned end to end. The contig is 4.0 kb longer than its stretch of the other contig |
| `una_h2tg000192l` | 66,744 | 99.75 | `dec_Chr02_RagTag` | 99.98 | Aligned end to end. The contig is 0.2 kb longer |

**The contigs that are kept:**

| Contig | Length (bp) | Matched (%) | By | What it is |
|---|---|---|---|---|
| `dec_h2tg000013l_RagTag` | 6,681,314 | 1.82 | `dec_Chr03_RagTag` | Not in the chromosomes at 99% identity, apart from 122 kb. 57% of it aligns to a chromosome, nearly all of that differing at more than 1% of positions |
| `dec_h2tg000022l` | 1,848,943 | 13.88 | `dec_Chr05_RagTag` | Its first 260 kb repeat chromosome 5 at 57.69–57.95 Mbp. Nothing matches the rest within 1%, and most of it is the sequence without a match in `core_nt` (above) |
| `una_h1tg000095l` | 593,056 | 60.21 | `dec_Chr02_RagTag` | The rDNA array. 93% of it aligns to the array on chromosome 2 at 99.5%, but onto a stretch of only 295 kb |
| `vir_h1tg000089l_RagTag` | 139,552 | 34.78 | `vir_Chr08_RagTag` | Its first 49 kb repeat chromosome 8 at 99.6%. 95.6% of the contig aligns to a chromosome, but most of that differs at more than 1% of positions |
| `dec_h1tg000357l_RagTag` | 81,593 | 0 | | No alignment that counts. Without a match in `core_nt` in every window (above) |
| `una_h1tg000388l` | 35,155 | 40.84 | `dec_Chr08_RagTag` | The telomere array. Its last 14 kb align to the start of chromosome 8 (bases 8,726–23,085) |
| Eight contigs of the other organism | 534,659 | 0 | | No alignment to a chromosome at all |

**How much the answer depends on the two numbers.**

- **Matched.** The least matched duplicate is at 94.56% and the most matched contig that is kept at 60.21% (the rDNA array). Any threshold between those gives the same list.
- **Differing positions.** The least identical duplicate is at 99.27%.
- **Step 1 was repeated with other settings.** It gives the same 272 contigs for every tested pair from 70% to 90% matched and from 0.75% to 2% of positions differing. Asking for 95% matched drops three contigs of the table above. Allowing 3% of positions to differ adds one contig, and allowing only 0.5% drops one.

**What the rule cannot show.**

- **Whether the tree has the stretch once or twice.** The rule finds sequence that the reference holds twice. It does not show whether one place was assembled twice, or whether the tree has two places and the reference now lacks one. Read depth does. For the 106 unassigned copies the 21-mers of the reads had shown one place assembled twice (*Copies*, under *Left-out contigs*). The depth of the probe now gives the answer for all 274 duplicates: the tree has the stretch once for 268 of them and twice for 2, and for 4 the answer is unclear (*Copy number*, *What is excluded*). The six stretches that are not clearly one copy are excluded from calling. The mapping of all libraries will repeat the test on every branch.
- **Which haplotype an unplaced contig belongs to.** 11 unplaced contigs (1.15 Mbp) are matched by a chromosome of the other haplotype. Either they sit in the wrong haplotype file, or the two haplotypes are alike there and the contig's own chromosome lacks the stretch. They are left out either way, and in the second case the reads of both haplotypes will map to the one copy.
- **Shared parts of kept contigs.** A kept contig can still repeat a chromosome over part of its length: 260 kb of `dec_h2tg000022l`, 122 kb of `dec_h2tg000013l_RagTag` and 49 kb of `vir_h1tg000089l_RagTag`. Reads from those parts have two places to map. The `copies` target deals with them. The 260 kb, the 49 kb and 69 kb of the 122 kb are now masked in the contig, and the other 52 kb are excluded. It also found 95 kb in the middle of `dec_h2tg000013l_RagTag` that a piece of chromosome 3 repeats, which the alignment of whole contigs had missed, and it showed what the two large contigs are: the real sequence of two places where the chromosome holds a copy of the other haplotype.
- **Sequence that the chromosomes themselves hold twice.** The rule looks only at the contigs outside the chromosomes. The `copies` target searches the chromosomes as well.
- **Which assembly is right.** The 270 duplicates that one alignment covers end to end differ from what they repeat at 1,809 places in 27.06 Mbp (67 per Mbp): 785 mismatches, 504 insertions (47,364 bp) and 520 deletions (62,144 bp). Eight of them hold a single insertion or deletion of 1 kb or more, the largest 30,769 bp.

Every contig is listed in [`report_files/duplicate_contigs.tsv`](report_files/duplicate_contigs.tsv) with what matches it, where, and how well. All numbers above are in [`report_files/duplicate_contigs_summary.txt`](report_files/duplicate_contigs_summary.txt), and the 21-mer check is in [`report_files/duplicates_in_reference_round0.tsv`](report_files/duplicates_in_reference_round0.tsv).

## Copy number: where the reference and the tree disagree

A read is placed where it matches the reference best. That is safe only where the reference holds each stretch of the tree's genome once. It goes wrong in two ways:

- **Too many.** The reference holds twice what the tree has once, because one place was assembled twice. The reads have two equally good places. Each copy gets half of them, at mapping quality 0, and neither copy can be called.
- **Too few.** The reference holds once what the tree has twice. The reads of two places pile up on one, and the differences between the two places look like variants.

The duplicate rule deals with the first kind for whole contigs outside the chromosomes. The `copies` target looks for both kinds in all nuclear sequences of the reference, the chromosomes included. Written rules then decide what happens to each stretch:

- **Masked:** replaced by N in the mapping reference. Every coordinate stays as it is, and the reads go to the copy that stays.
- **Excluded:** left in the reference, so that its reads have a place to map, but listed as not to be used for calling.

**In short.**

- **16 stretches are masked: 7,132,368 bp, 0.67% of the nuclear bases that are not N.** The reference held each of them twice, and depth says that the tree has it once. Ten are small pieces between gaps (4,131,997 bp) and six are one stretch of a near-identical pair (3,000,371 bp).
- **Most of it is on two chromosomes.** 2,615,374 bp of `dec_Chr03_RagTag` and 3,659,479 bp of `dec_Chr05_RagTag` are masked. Nearly all of that is copies of the *virginea*-like chromosomes.
- **13,619,377 bp (1.28%) are excluded from calling,** in 106 stretches. They stay in the reference.
- **Masked and excluded together are 20,751,745 bp, 1.94% of the nuclear genome.**
- **The masked stretches do not hang on the thresholds.** They are the same 16 for pairs of at least 20, 30 or 40 kb, and for every threshold of copies in the tree that was tried (*How much the answer depends on the numbers*).
- **Two lists come out,** with positions as in a BED file: [`report_files/masked_regions.bed`](report_files/masked_regions.bed) and [`report_files/excluded_regions.bed`](report_files/excluded_regions.bed). The tables of the same names give the reason for every row.

![Read depth along the chromosomes](report_files/copies_depth.png)

*Read depth of the probe on the unmasked reference, relative to single-copy depth. Blue: masked. Orange: excluded. Grey: gap. A triangle marks every masked or excluded stretch, also those too short to see.*

### Method

| Step | Rule | Command |
|---|---|---|
| Map the probe to the unmasked reference: the three leaves of branch A | `map_unit`, `merge_markdup` | The mapping rules of this stage: `bwa-mem2 mem -K 100000000 -Y`, `samtools fixmate -m`, `samtools sort`, `samtools merge`, `samtools markdup -d 100` |
| Depth of each probe library in 1 kb windows, from all reads and from reads at mapping quality 30 or more | `depth` | `mosdepth -n -Q 0 --by 1000`, `mosdepth -n -Q 30 --by 1000` |
| The nuclear sequences: those whose names carry the prefix of a haplotype | `copies_sequences` | `seqkit grep -r -p '^dec_'`, `seqkit grep -r -p '^vir_'` |
| Align each haplotype to the other and to itself | `copies_align` | `minimap2 -cx asm20 --eqx <target> <query>`, with `-D` for a haplotype against itself, which drops the alignment of every sequence to its own position |
| Gaps: every run of N | `copies_gaps` | `gfastats -b g`, `bedtools sort` |
| Pieces: every stretch between two gaps, or between a gap and a sequence end, of 5 Mbp or less | `copies_pieces` | `bedtools complement -L`, `bedtools getfasta` |
| Align every piece to all nuclear sequences | `copies_align_pieces` | `minimap2 -cx asm20 --eqx -N 20 <nuclear sequences> <pieces>` |
| Pair candidates, duplicate pieces, and the divergence between the haplotypes | `copies_candidates` | `scripts/copies_candidates.py` |
| Apply the rules; tables and summary | `copies_decide` | `scripts/decide_masks.py` |
| Figures | `copies_figures` | `scripts/copies_figures.py` |
| The mapping reference: the masked stretches replaced by N | `mask_reference` | `bedtools maskfasta`, then the two checks with `cmp`, `seqkit fx2tab -C N` and `bedtools nuc` |
| 21-mers of each masked stretch that are still in the masked reference | `masked_in_reference` | `bedtools getfasta`, `mash sketch -i -k 21 -s 5000`, `mash screen <sketches> <masked reference>` |

**The evidence.**

- **Pairs.** A pair is two stretches joined by one alignment of 20 kb or more that differs at 0.5% of its positions at most. An alignment of a sequence to itself that is shifted by less than 20 kb is not a pair: it is the echo of an array of short repeats.
- **Pieces.** A piece is a stretch between two gaps, or between a gap and a sequence end, of 5 Mbp or less. A piece this small was put into its chromosome by scaffolding, so it is tested like a contig outside the chromosomes: it is a *duplicate* if at least 90% of it is matched by one other sequence, in alignments that each differ at 1% of their positions at most.
- **Duplicate contigs.** The contigs that the duplicate rule left out, each with the stretch of the reference that it repeats (`duplicate_contigs.tsv`).
- **Depth of the probe.** The three leaves of branch A, mapped to the unmasked reference. One branch is enough for this, and the mapping of all libraries will repeat the test.

**The words.**

- **Single-copy depth:** the median depth of the 10 kb windows of the chromosomes, from all reads, with the three probe libraries added up. Bases that are N do not count.
- **Relative depth:** depth divided by single-copy depth.
- **Copies in the tree:** for a stretch that the reference holds *k* times, *k* × the mean depth over the *k* copies together / single-copy depth. A pair has *k* = 2. The stretch that a left-out duplicate repeats has *k* = 1. Below 1.3 is *one copy*, 1.6 or more is *two copies*, and between them is *unclear*.
- **Touches a gap or a sequence end:** the stretch starts or ends within 1 kb of one.
- **Divergence** is the share of aligned positions that differ, with each insertion or deletion counted once. **Differing bases** are mismatches plus every inserted and deleted base.

**The rules.** They are applied in this order. All numbers are set in the `copies` part of `config.yaml`, and the rules are written out in full in the first lines of `scripts/decide_masks.py`, with the same names.

| Rule | What happens | When |
|---|---|---|
| M1 | A duplicate piece is masked | By alignment alone, as for the contigs outside the chromosomes. Pieces are taken from the shortest to the longest, and a piece is not masked if more than 10% of the stretch it repeats is already masked. So of two pieces that repeat each other the longer one stays |
| M2 | One stretch of a pair is masked | If all of these hold: (a) the two stretches are a pair as defined above; (b) depth gives one copy in the tree for the two stretches together; (c) the two stretches do not overlap each other; (d) the reference holds the sequence exactly twice, which means that no other pair has a stretch that covers half or more of either stretch; (e) at least one of the two stretches touches a gap or a sequence end; (f) no part of the copy that stays is already masked. Pairs are taken from the longest to the shortest. A pair of which one stretch is already masked is settled |
| E1 | Both stretches of a pair are excluded | Every pair that masking did not settle, whatever the reason |
| E2 | A stretch where the reference has fewer copies than the tree is excluded | The stretch that a left-out duplicate contig or a masked piece repeats, if depth does not give one copy there |
| E3 | A run of odd depth is excluded | 30 kb or more at a relative depth below 0.7 or above 1.5 (running median of five 10 kb windows). The depth used is the one expected after masking: the reads of every masked stretch are added to the stretch that stays |

**Which copy M2 masks:**

1. The one that touches a gap or a sequence end, if only one of them does.
2. If both do, the one on an unplaced contig, if only one of them is. Chromosomes stay whole.
3. Otherwise the one that comes later in the reference.

**Why the rules are as they are:**

- **M1 does not ask depth, M2 does.** A small piece that scaffolding put into a chromosome is treated like a contig outside the chromosomes: if the reference already has its sequence, it goes. The stretches of a pair lie inside long contigs, which are trusted until the reads say otherwise.
- **M2 asks for a join.** A copy that the assembly made by mistake starts or ends where two contigs were joined, or at the end of a contig. Where neither stretch does, nothing says which of the two is the mistake, and both are excluded.
- **M2 asks for exactly two places.** With three or more, two stretches cannot say how many the tree has.
- **M2 does not mask one of two overlapping stretches.** They are an array of repeats, and taking one copy away does not leave one clean place.
- **When in doubt, exclude.** The genome is large enough to leave out every stretch that is even mildly suspect.
- **Excluded sequence stays in the reference.** For mapping, every read should have a good place to go, also in sequence that will not be used for calling. So nothing is taken out of the reference because it is suspect. A mask removes only a second copy of sequence that the reference keeps.
- **Masking is better than excluding where it is safe.** Excluding a pair loses both copies. Masking the false copy gives the reads back to the real one, which can then be called.
- **E3 is the net for what the alignments miss:** copies shorter or less alike than a pair, sequence that the assembly lacks, and sequence that the tree lacks.

**The probe on this reference.** The three libraries have 45.8, 44.7 and 50.2 million reads, and 98.93% to 99.53% of them map. Single-copy depth is 17.30×, and 16.58× from reads at mapping quality 30 or more. Of the 105,894 full 10 kb windows of the chromosomes, 98.20% are at a relative depth of 0.7 to 1.5.

**The two haplotypes are far less alike than a pair.** The alignments of the *decipiens*-like sequences to the *virginea*-like ones differ at 4.5% of their positions on average (median 4.12%). Only 1.68% of the aligned bases are in alignments that differ at 0.1% or less, and nearly all of those are the copies masked here.

### What is masked

*Divergence and differing bases: between the masked stretch and the copy that stays. Copies in the tree: for the two together, from depth.*

| Mask | Stretch | Length (bp) | Rule | The copy that stays | Divergence | Differing bases | Copies in the tree | Why this one |
|---|---|---|---|---|---|---|---|---|
| M01 | `dec_Chr01_RagTag`:29,852,819–29,900,735 | 47,916 | M2 | `dec_Chr01_RagTag`:29,945,650–29,993,570 | 0.07% | 41 | 1.08 | Only this copy touches a gap |
| M02 | `dec_Chr02_RagTag`:20,390,689–20,465,396 | 74,707 | M1 | `dec_Chr02_RagTag`:16,070,100–16,144,805 | 0.00% | 3 | 1.10 | A duplicate piece |
| M03 | `dec_Chr02_RagTag`:20,465,496–20,570,593 | 105,097 | M1 | `dec_Chr02_RagTag`:16,180,779–16,285,875 | 0.00% | 2 | 1.65 | A duplicate piece |
| M04 | `dec_Chr02_RagTag`:20,570,693–20,640,104 | 69,411 | M1 | `dec_Chr02_RagTag`:19,169,683–19,239,094 | 0.00% | 1 | 1.21 | A duplicate piece |
| M05 | `dec_Chr02_RagTag`:51,347,787–51,401,891 | 54,104 | M2 | `dec_Chr02_RagTag`:51,293,582–51,347,687 | 0.01% | 8 | 0.92 | Both touch a gap; this is the later one |
| M06 | `dec_Chr03_RagTag`:28,720,521–31,240,739 | 2,520,218 | M2 | `vir_Chr03_RagTag`:27,918,511–30,439,098 | 0.04% | 4,408 | 1.10 | Only this copy touches a gap |
| M07 | `dec_Chr03_RagTag`:31,240,839–31,335,995 | 95,156 | M1 | `dec_h2tg000013l_RagTag`:5,357,207–5,452,365 | 0.00% | 3 | 1.10 | A duplicate piece |
| M08 | `dec_Chr05_RagTag`:0–70,166 | 70,166 | M1 | `vir_Chr05_RagTag`:163,410–233,577 | 0.00% | 3 | 1.26 | A duplicate piece |
| M09 | `dec_Chr05_RagTag`:57,945,228–60,943,432 | 2,998,204 | M1 | `vir_Chr05_RagTag`:54,309,837–57,297,340 | 0.00% | 14,784 | 1.05 | A duplicate piece |
| M10 | `dec_Chr05_RagTag`:62,033,945–62,452,533 | 418,588 | M1 | `vir_Chr05_RagTag`:58,391,127–58,804,079 | 0.03% | 22,839 | 1.33 | A duplicate piece |
| M11 | `dec_Chr05_RagTag`:62,826,556–62,999,077 | 172,521 | M1 | `vir_Chr05_RagTag`:59,176,105–59,346,625 | 0.01% | 2,016 | 1.11 | A duplicate piece |
| M12 | `dec_h2tg000013l_RagTag`:6,611,858–6,681,314 | 69,456 | M2 | `dec_Chr03_RagTag`:31,336,095–31,405,550 | 0.00% | 4 | 1.04 | Both touch a gap or an end; this one is on an unplaced contig |
| M13 | `dec_h2tg000022l`:0–260,135 | 260,135 | M2 | `dec_Chr05_RagTag`:57,688,468–57,945,128 | 0.03% | 17,456 | 1.13 | Both touch a gap or an end; this one is on an unplaced contig |
| M14 | `vir_Chr02_RagTag`:18,263,828–18,330,524 | 66,696 | M1 | `vir_Chr02_RagTag`:19,281,277–19,347,974 | 0.00% | 2 | 1.03 | A duplicate piece |
| M15 | `vir_Chr02_RagTag`:18,330,624–18,392,075 | 61,451 | M1 | `dec_Chr02_RagTag`:32,402,330–32,463,783 | 0.00% | 3 | 1.02 | A duplicate piece |
| M16 | `vir_h1tg000089l_RagTag`:0–48,542 | 48,542 | M2 | `vir_Chr08_RagTag`:50,004,843–50,053,426 | 0.44% | 264 | 1.05 | Only this copy touches a sequence end |

- **By haplotype:** 6,955,679 bp of the *decipiens*-like sequences (6,626,088 bp in chromosomes and 329,591 bp in unplaced contigs) and 176,689 bp of the *virginea*-like ones.
- **The pieces.** The nuclear sequences have 16 gaps and 12 pieces between them. Ten pieces are duplicates and all ten are masked. The two others match no other sequence: the last 3,499,031 bp of `dec_Chr02_RagTag`, and 369,319 bp of `vir_Chr02_RagTag` at twice the single-copy depth.
- **Two pieces are masked although depth does not give one copy** (M03 at 1.65 and M10 at 1.33). Rule M1 does not ask depth. Rule E2 then excludes the stretch that stays.
- **The pairs.** Of the 62 pairs, six had one stretch masked by M2. Seven more are a masked piece and the stretch it repeats, so M1 had settled them.
- **The full reason of each row,** in words, is in [`report_files/masked_regions.tsv`](report_files/masked_regions.tsv).

### Chromosome 3: a copy of the other haplotype (M06, M07, M12)

![Chromosome 3](report_files/copies_closeup_1.png)

*Main panel: the alignments between the two chromosomes. Right and below: read depth of the probe along each, on the unmasked reference. Both copies are at half the single-copy depth, because each gets half of the reads.*

- **The block (M06)** is 2,520,218 bp of `dec_Chr03_RagTag` that differ from the *virginea*-like chromosome at 4,408 bases. Both copies are at a relative depth of 0.55, and the reads at mapping quality 30 or more give 0.01 copies.
- **It ends at a gap,** and the small piece M07 lies between that gap and the next one.
- **The real *decipiens*-like sequence of this place is the unplaced contig `dec_h2tg000013l_RagTag`** (6,681,314 bp), which is in the reference. Its two ends match the chromosome on either side of the block (pairs P17 and P20), and the piece M07 is a copy of its middle (P19). The exploration that led to this step found that between those places the contig runs along the *virginea*-like chromosome at the divergence of a second haplotype.
- **Reading.** The chromosome follows the *decipiens*-like haplotype up to the block and the *virginea*-like one inside it. The *decipiens*-like sequence that belongs there was assembled as a contig of its own and left unplaced.
- **After masking,** the *virginea*-like copy has the block's reads to itself.
- **The chromosome and the contig held three stretches in common.** Two are now held once: the piece M07 is masked in the chromosome, and the last 69,456 bp of the contig are masked in the contig (M12), so that the chromosome stays whole. The third, the first 52 kb of the contig, is excluded (P17, below).
- **The rest of the contig can be called like a chromosome.** Its positions are its own, not those of chromosome 3.
- **The mask starts about 30 kb too early.** The alignment that defines the block starts at 28,720,521, but the first 30 kb of the *virginea*-like stretch are at full depth from reads that map to one place (a relative depth of 1.01 at mapping quality 30 or more). There the chromosome is *decipiens*-like sequence that is near-identical to the start of the contig (P17), and not a copy of the other haplotype. Nothing is called wrongly because of this: the reads of those 30 kb go to the contig, and P17 is excluded (E1). The forecast of depth takes those reads for the *virginea*-like stretch, so that stretch shows as a run of high depth and is excluded too (E3, `vir_Chr03_RagTag`:27,920,000–27,950,000).

### Chromosome 5: both ends (M08 to M11, M13)

![The end of chromosome 5](report_files/copies_closeup_2.png)

*As for chromosome 3. The grey bands are the gaps of the* decipiens*-like chromosome.*

- **The end.** From 57,945,228 to its end at 62,999,077, `dec_Chr05_RagTag` is three pieces that copy the *virginea*-like chromosome (M09 to M11, 3,589,313 bp), with two long gaps between them. Nothing there is *decipiens*-like.
- **The 257 kb before that** are held twice as well (P24): in the chromosome and as the first 260,135 bp of the unplaced contig `dec_h2tg000022l`. This is real *decipiens*-like sequence and only the doubling is false. Both copies touch a gap or a sequence end, so the one on the contig is masked (M13) and the chromosome stays whole. The two differ at 17,456 bases but at only 0.03% of positions, so nearly all of the differing bases are inside insertions and deletions.
- **The contig is the likely real end of the chromosome.** The exploration found that it ends in a telomere array.
- **The start (M08).** The first 70,166 bp of the chromosome are the same as `vir_Chr05_RagTag`:163,410–233,577, within 3 bases, and a gap follows. The exploration found a telomere array right after that gap. A telomere array inside a chromosome marks a false join: the chromosome most likely starts there.
- **M10 is the least clear of the three pieces.** Depth gives 1.33 copies in the tree for it and its *virginea*-like copy. The copy that stays (`vir_Chr05_RagTag`:58,391,127–58,804,079) is excluded (E2).
- **The tree has these 5 Mbp once.** Either the *decipiens*-like haplotype lacks them and the tree is hemizygous there, or its version is too different to have been recognised, or branch A has lost one copy. The other branches will tell the last from the first two.

### The other masked stretches

- **Five pieces on chromosome 2** (M02 to M04 on `dec_Chr02_RagTag`, M14 and M15 on `vir_Chr02_RagTag`), of 61 to 105 kb. Each is within 3 differing bases of another place. On both haplotypes they lie between the gaps of the region of high depth that holds the rDNA array (*What is excluded*).
- **Two pairs at a gap inside a chromosome.** M01 ends at a gap of `dec_Chr01_RagTag`. 40 kb without reads follow (excluded, E3), and then the copy that stays. M05 and its copy lie on either side of one gap of `dec_Chr02_RagTag`. Nothing tells those two apart, so the later one is masked.
- **The start of `vir_h1tg000089l_RagTag`** (M16) repeats `vir_Chr08_RagTag` at 0.44% divergence. The rest of the contig is at a relative depth of 0.54 with no reads at mapping quality 30 or more, and is excluded (E3). So of its 139,552 bp, 48,542 are masked and 89,552 excluded.
- **That contig looks like a second assembly of one place on chromosome 8, mixed from both haplotypes.** Its last 81 kb align to the stretch of `vir_Chr08_RagTag` that follows the masked copy, at 2.4% divergence, and 41 kb in its middle align to `dec_Chr08_RagTag` at 0.59%, just over the threshold for a pair (from the alignment files of the `copies` target in `results/`, not from a report table). Parts of both chromosome stretches are at half depth without reads at mapping quality 30 or more, and are excluded (E3: `vir_Chr08_RagTag`:50,100,000–50,160,000 and `dec_Chr08_RagTag`:52,570,000–52,600,000). The duplicate rule keeps the contig, because no single sequence matches 90% of it within 1%. It is a candidate to be left out of the next version of the assembly.

### What is excluded

| Rule | Rows | Bases | What |
|---|---|---|---|
| E1 | 98 | 9,320,895 | Both stretches of the 49 pairs that masking did not settle |
| E2 | 8 | 1,440,429 | Stretches where the reference has fewer copies than the tree |
| E3 | 46 | 4,221,814 | Runs of odd depth. 2,858,053 bp of them are in no stretch of E1 or E2 |
| All, merged | 106 stretches | 13,619,377 | 7,121,089 bp *decipiens*-like, 6,498,288 bp *virginea*-like |

31 of the 106 stretches are 100 kb or longer and hold 10,563,984 bp. The longest is `dec_Chr11_RagTag`:12,624,406–14,504,957 (1,880,551 bp). The two chromosomes with the largest share excluded are `vir_Chr02_RagTag` (5.26%) and `dec_Chr11_RagTag` (4.72%).

**E1: the pairs.**

![The two depth tests](report_files/copies_tests.png)

*Left: copies in the tree for the stretch that each left-out duplicate contig repeats (rule E2). Right: copies in the tree for each near-identical pair, by kind of pair and by decision. The dashed lines are the two thresholds, 1.3 and 1.6.*

| Decision | Pairs | Length (bp) | What happens |
|---|---|---|---|
| One stretch masked by M2 | 6 | 2,996,937 | Settled |
| One stretch is a masked piece (M1) | 7 | 3,885,499 | Settled |
| Depth gives two copies | 24 | 1,543,609 | Both excluded |
| The two stretches overlap | 20 | 4,525,396 | Both excluded |
| The reference holds the sequence in more than two places | 4 | 113,536 | Both excluded |
| Depth is unclear | 1 | 27,957 | Both excluded |
| All | 62 | 13,092,934 | |

- **Real second copies (24 pairs).** Depth gives two copies, so both stretches are real. They are excluded because reads cannot be told apart between two near-identical places.
- **Arrays of repeats (20 pairs).** The two stretches overlap: a unit of tens to hundreds of kb, repeated one after the other. The longest excluded stretch is one of them. For 16 of the 20, depth gives two copies. For three it gives one copy (P30, P54, P55), so there the reference seems to hold more units than the tree. One is unclear (P36).
- **More than two places (4 pairs).** Three of them are one stretch of 20 kb that the reference holds three times, on `dec_Chr01_RagTag` and twice on `dec_Chr08_RagTag` (P07, P08, P31). Each place is at about a third of the single-copy depth, so the tree has it once. The fourth is the first 52 kb of the contig of chromosome 3 and their copy on the chromosome (P17), which overlaps the block.
- **Unclear (1 pair).** P48: one stretch at a relative depth of 0.30 and the other at 1.26.

**E2: fewer copies in the reference than in the tree.** Eight stretches: the six of the depth test below, and the two that stay for the pieces M03 and M10.

The depth test of the duplicate contigs is the test that *Duplicate contigs* asked for. For each of the 274 contigs that the duplicate rule left out, the stretch of the reference that it repeats now gets the reads of both. Its depth says how often the tree has it:

| Verdict | Contigs | Their length (bp) |
|---|---|---|
| One copy | 268 | 27,077,390 |
| Unclear | 4 | 263,926 |
| Two copies | 2 | 683,137 |

- **The median is 1.05 copies,** and the range 0.89 to 2.03.
- **Two contigs were a real second copy:** `dec_h2tg000136l_RagTag` (523,800 bp, 2.03 copies on `dec_Chr05_RagTag`:45,251,343–45,798,760) and `vir_h1tg000268l_RagTag` (159,337 bp, 1.81 copies on `dec_Chr02_RagTag`:36,487,092–36,643,161).
- **The contigs stay out of the reference.** The six stretches that are not clearly one copy are excluded. All 274 are in [`report_files/duplicate_contigs_depth.tsv`](report_files/duplicate_contigs_depth.tsv).

**E3: runs of odd depth.** 46 runs: 3 nearly without reads (127,528 bp), 29 of low depth (1,538,589 bp) and 14 of high depth (2,558,611 bp).

- **The rDNA region of chromosome 2** is the largest part: two runs of high depth on `dec_Chr02_RagTag` (270,000 and 470,000 bp, the second holding the stretch that the rDNA contig matches) and four on `vir_Chr02_RagTag` (230,000, 140,000, 370,000 and 200,000 bp).
- **Chromosome ends.** 13 runs (523,583 bp) reach to within 100 kb of an end of a chromosome. 11 of them are of low depth, one is nearly without reads, and one is of high depth.
- **The small unplaced contigs.** `dec_h1tg000357l_RagTag` has no reads on its first 30 kb and more than twice the single-copy depth on its last 31,593 bp. That leaves 20 kb of it to call, and 1.5 kb of `vir_h1tg000089l_RagTag` (above).
- **The rest** are single runs of 30 to 60 kb. They are listed in [`report_files/depth_runs.tsv`](report_files/depth_runs.tsv).

### How much the answer depends on the numbers

The rules M1 and M2 were applied again with other thresholds:

| Changed | Value | Pairs | Masked stretches | Masked (bp) |
|---|---|---|---|---|
| As configured | 20 kb, 0.5%, one copy below 1.3 | 62 | 16 | 7,132,368 |
| Pairs of at least | 10 kb | 159 | 17 | 7,148,804 |
| | 30 kb | 43 | 16 | 7,132,368 |
| | 40 kb | 40 | 16 | 7,132,368 |
| | 50 kb | 37 | 14 | 7,035,910 |
| Pair divergence at most | 0.25% | 36 | 15 | 7,083,826 |
| | 1% | 132 | 16 | 7,132,368 |
| One copy below | 1.2, 1.4 or 1.5 | 62 | 16 | 7,132,368 |

- **Stable from 20 to 40 kb.** At 50 kb the two shortest pairs drop out (M01 and M16, both under 50 kb). At 10 kb one more stretch of 16 kb is masked.
- **Divergence.** At 0.25% only M16 drops out, the one masked pair that differs by more (0.44%). Allowing 1% adds 70 pairs and no masked stretch.
- **Depth.** The masked pairs are at 0.92 to 1.13 copies, far from every threshold tried.
- **The ten pieces** do not depend on these numbers. They are matched at 98.65% or more, against a threshold of 90%.

### Checks

- **The masked reference has what it should.** It has the same sequences and lengths as the unmasked one, and 7,132,368 more N, which is the number of bases in the masked stretches (*The mapping reference*). The workflow stops if either does not hold.
- **The masked sequence is still in the reference.** For each masked stretch, 5,000 of its 21-mers (4,138 for one) were looked for in the masked reference. 13 of the 16 stretches have 99.80% of them or more there. The three others are M10 (97.18%), M11 (97.68%) and M13 (98.92%), the stretches with the most differing bases for their length ([`report_files/masked_in_reference_round1.tsv`](report_files/masked_in_reference_round1.tsv)).
- **The rules find what a search by hand had found.** These regions were first seen on 13 December 2026 in an exploration outside the workflow (`exploration/genome_deep_dive/`, not in the repository). It had picked the ten pieces, the block of chromosome 3, M01 and M05 to be masked. The rules give the same thirteen. They add the three stretches on unplaced contigs (M12, M13, M16), which the exploration had listed as shared and left as they were.

### What this cannot show

- **One branch only.** The probe is branch A. A stretch that branch A has lost or gained would look like a mistake of the assembly. The mapping of all libraries repeats the depth test on 16 branches.
- **Depth after masking is a forecast.** Rule E3 adds the reads of each masked stretch to the stretch that stays, spread evenly. The start of the block of chromosome 3 shows where that goes wrong. The mapping to the masked reference measures it: the stretches that stay should be at single-copy depth, with ordinary mapping quality.
- **Which of two copies is the mistake** is decided by position, not by evidence about the join. The joins have not been checked against the long reads. For M05 the choice is arbitrary.
- **Short copies.** Pairs under 20 kb are not looked at. Repeats of that size are left to the mask of callable regions, which will use mapping quality.
- **Pairs that differ at 0.5% to 1%** are neither masked nor excluded. There are 70 of them.
- **The start of a masked stretch is the start of an alignment,** not of the shared reads. For the block of chromosome 3 the two are about 30 kb apart.

Every number of this section is in [`report_files/copies_summary.txt`](report_files/copies_summary.txt) or in the tables named above.

## The mapping reference

The workflow builds two references. They have the same sequences, names and coordinates:

- **The unmasked reference** (`round0`, target `unmasked`): the sequences as the assembly has them, without the duplicate contigs. Only the probe is mapped to it.
- **The mapping reference** (`round1`, target `reference`): the unmasked reference with the 16 masked stretches replaced by N. All libraries are mapped to it.

| Part | Prefix of sequence names | Sequences | Length (bp) | N, unmasked (bp) | N, mapping reference (bp) |
|---|---|---|---|---|---|
| The *decipiens*-like haplotype: 11 chromosomes and 3 unplaced contigs | `dec_` | 14 | 556,033,901 | 1,485,495 | 8,441,174 |
| The *virginea*-like haplotype: 11 chromosomes and 1 unplaced contig | `vir_` | 12 | 514,031,223 | 600,509 | 777,198 |
| Chloroplast | `pltd_` | 1 | 160,190 | 0 | 0 |
| Mitochondrion | `mito_` | 3 | 457,928 | 0 | 0 |
| Unassigned contigs that are not duplicates | `una_` | 10 | 1,162,870 | 103,076 | 103,076 |
| PhiX | `phix_` | 1 | 5,386 | 0 | 0 |
| Total | | 41 | 1,071,851,498 | 2,189,080 | 9,321,448 |

- **Names.** Each sequence keeps its name with the prefix of its part in front, for example `dec_Chr01_RagTag` and `vir_Chr01_RagTag` for the two versions of chromosome 1.
- **Duplicates.** The workflow leaves out the contigs marked `duplicate` in `report_files/duplicate_contigs.tsv`, so the reference follows from the rule of *Duplicate contigs*. It then checks that no duplicate is in the file and that every other sequence of the parts is.
- **Masking.** `bedtools maskfasta` replaces the stretches of `report_files/masked_regions.bed` by N, so the mapping reference follows from the rules of *Copy number*. The workflow then checks that the two references have the same sequences and lengths, and that the N gained (7,132,368) are as many as the bases of the masked stretches that were not N. It stops if either check fails.
- **Coordinates do not change.** A position means the same in both references and in every table of this stage.
- **Only the haplotypes and the organelles are analysed.** The `una` and `phix` sequences are decoys.
- **PhiX** is the control DNA that is added to Illumina sequencing runs.
- **Indexed** for bwa-mem2 by the `mapping` target.
- **Before 13 December** the reference held all 171 unplaced contigs: 208 sequences, 1,090,915,491 bp. The 22 chromosomes, the organelles and the 14 kept contigs are the same sequences under the same names.

The two tables are [`report_files/reference_round0.tsv`](report_files/reference_round0.tsv) and [`report_files/reference_round1.tsv`](report_files/reference_round1.tsv).

## Mapping all libraries

All 48 libraries were mapped to the mapping reference on 13 December 2026 (target `mapping`), and the result was checked (target `mapping_report`). The checks changed two things. One library is no longer used, because read depth shows that it is not a leaf of the branch it was taken for (*Every leaf against its branch*). And 1,084,264 bp were added to the stretches that are not used (*What is added to the list*).

Two words from *Copy number* are used throughout. *Single-copy depth* is the median read depth of the full 10 kb windows of the chromosomes. *Relative depth* is depth divided by single-copy depth, so sequence that the tree has once on one haplotype is at 1.

### Method

- **Mapping.** Each run of a library is mapped on its own with `bwa-mem2 mem -K 100000000 -Y`, with a read group that records the library, the run and the flowcell. `-K` fixes the batch size, so the result does not depend on the number of threads. `-Y` keeps the whole read in a supplementary alignment.
- **Duplicates are marked, not removed.** `samtools fixmate -m` and `samtools sort` follow the mapping. The two runs of a library are then merged, and `samtools markdup -d 100 -s` marks the duplicates. `-d 100` also labels the optical ones.
- **One CRAM file per library:** `results/stage_01_genome/map/round1/<library>.cram`, 91 GB for the 48.
- **Statistics per library:** `samtools flagstat`, `samtools stats` and `samtools idxstats`, and `mosdepth` for depth in windows of 1,000 bp, once for all reads and once for reads at mapping quality 30 or more. Duplicates are not counted in the depth. MultiQC puts all libraries on one page (`results/stage_01_genome/qc/multiqc_round1/multiqc_report.html`).
- **The checks** add, for every library, the reads on each sequence that is not a haplotype, the mismatches at every read cycle (`samtools stats --ref-seq`), and a sample of one read pair in 16 with its place on the flow cell. Five scripts then write the tables and figures of this section. Each states its checks in words in its first lines.
- **Libraries in use.** The pooled depth and every number per branch are from the 47 libraries in use. The numbers per library are from all 48.

### What each library gave

| Measure, per library | Median | Lowest | Highest |
|---|---|---|---|
| Reads | 42,855,463 | 30,606,102 (MMPB) | 54,642,886 (MMHA) |
| Mapped | 99.44% | 95.55% (MMQB) | 99.75% (MMEA) |
| Properly paired | 98.90% | 95.07% (MMQB) | 99.29% (MMEA) |
| Mapping quality 0, of mapped reads | 6.09% | 5.63% (MMRC) | 7.18% (MMBC) |
| Mapping quality below 30, of mapped reads | 9.29% | 8.78% (MMRC) | 10.41% (MMBC) |
| Duplicates | 2.90% | 2.06% (MMSB) | 3.62% (MMHB) |
| Optical duplicates | 0.013% | 0.011% (MMJB) | 0.026% (MMNC) |
| Mismatches per 100 mapped bases | 0.316 | 0.267 (MMTC) | 0.354 (MMPC) |
| Insert size, mean | 347 bp | 323 bp (MMTC) | 362 bp (MMEB) |
| Single-copy depth | 5.26× | 3.80× (MMPB) | 6.75× (MMHA) |
| Single-copy depth at mapping quality 30 or more | 5.02× | 3.61× (MMPB) | 6.45× (MMHA) |
| Depth of `dec` over `vir`, chromosomes | 1.003 | 1.001 (MMBC) | 1.007 (MMOB) |

- **No read was lost.** The CRAM files hold 2,059,361,538 reads, exactly the reads that stage 0 wrote, in all 48 libraries.
- **The unmapped reads are the DNA that is not in the genome.** Over the 48 libraries the share of unmapped reads follows stage 0's share of k-mers that are not in the assembly (r = 0.94). The libraries with most are again MMQB (4.45%), MMSC (3.86%) and MMJC (2.71%). These reads are what the decoy step will assemble.
- **The two haplotypes get the same depth** in every library, so reads are not drawn to one of them.
- **The two pools of libraries differ a little** in insert size, mismatches, duplicates and the share of PhiX (figure). A pool is the 24 libraries that were sequenced together on two runs: runs 426 and 427, or runs 429 and 435.
- **Depth per branch** is 15.36× on each haplotype (median), so about 31× over the two. The pool of 47 libraries is at 246.46×, and at 235.79× (95.7%) for reads at mapping quality 30 or more.

| Branch | A | B | D | E | G | H | J | K | L | N | O | P | Q | R | S | T |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Libraries in use | 3 | 2 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| Single-copy depth (×) | 17.3 | 11.8 | 17.6 | 17.0 | 13.7 | 16.1 | 15.3 | 15.3 | 14.4 | 17.7 | 15.0 | 13.3 | 15.4 | 16.0 | 15.5 | 14.4 |

![One panel per measure, one point per library](report_files/mapping_libraries.png)

*Each panel is one measure, each point one library, and the colour is the pool. The numbers are in [`report_files/mapping_libraries.tsv`](report_files/mapping_libraries.tsv), per branch in [`report_files/mapping_branches.tsv`](report_files/mapping_branches.tsv), and the summary in [`report_files/mapping_summary.txt`](report_files/mapping_summary.txt).*

**Organelles and decoys.** Shares are of all alignments, and relative depth leaves out duplicates.

| Part | Share of alignments | Relative depth | Reads at mapping quality 30 or more |
|---|---|---|---|
| Chloroplast | 3.4% (1.8% to 7.3%) | 234 (125 in MMGC to 526 in MMBC) | 63% |
| Mitochondrion | 1.2% (0.8% to 1.9%) | 30 (19 to 48) | 89% |
| Unassigned contigs kept as decoys | 0.15% (0.09% to 0.24%) | 1.6 (1.0 to 2.5) | 3% |
| PhiX | 0.35% (0.20% to 0.61%) | 709 (411 to 1,240) | 100% |

- **The chloroplast is at 125 to 526 times the depth of the nuclear genome,** so its depth limits have to be set on their own. A third of its reads map with low quality, as expected of a sequence that holds its inverted repeat twice.
- **The decoys take reads.** The contigs of the other organism are near zero in most branches and present in some (branch Q most), which is what a decoy is for.

**Read cycles.** Mismatches per 100 mapped reads rise along the read: 0.154 in the first ten cycles, 0.268 in the middle, 0.400 in the last ten before the last. The last cycle (151) has 3.47 (2.30 to 4.46 per library), nine times its neighbours. *Decision, 13 December 2026:* the last cycle is ignored when variants are called. The reads are not trimmed, so nothing is mapped again. The table is [`report_files/mapping_mismatches_by_cycle.tsv`](report_files/mapping_mismatches_by_cycle.tsv).

### The masking, checked

For each of the 16 masked stretches, one copy stays in the reference. Before masking, the reads of the two copies were split between them. After masking the copy that stays should carry all of them, at single-copy depth and with ordinary mapping quality.

| | Relative depth of the copy that stays (median, range) | At mapping quality 30 or more |
|---|---|---|
| Before masking (probe, unmasked reference) | 0.55 (0.46 to 0.85) | 0.01 (0.00 to 0.07) |
| After masking (47 libraries, mapping reference) | 1.03 (0.87 to 1.43) | 0.88 (0.05 to 1.04) |

- **Depth is as forecast.** 15 of the 16 copies that stay are at one copy (below 1.3). The other is M03 at 1.43, where the forecast was 1.65 and rule E2 had already excluded it.
- **Nothing maps onto a masked stretch:** the relative depth on all 16 is 0.0.
- **No branch stands out.** The lowest and the highest branch are at most 0.31 apart (M11), and within 0.17 in 14 of the 16 stretches.
- **Five copies still lack confident mapping.** Their depth is right, but most of their reads have a mapping quality below 30: M10 (0.05), M11 (0.08), M13 (0.12), M04 (0.39) and M01 (0.51). Another near-identical place must be left in the reference. Three of the five (M10, M11, M13) belong to the copies at the ends of the chromosomes 5 (*Chromosome 5: both ends*). Rule E5 excludes all five (below).

![Depth of the copy that stays for each masked stretch, before and after masking](report_files/mapping_stays.png)

*One point per branch. Open diamonds are the probe before masking. The table is [`report_files/mapping_stays.tsv`](report_files/mapping_stays.tsv), per branch [`report_files/mapping_stays_by_branch.tsv`](report_files/mapping_stays_by_branch.tsv).*

### Runs of odd depth, measured

Rule E3 excluded runs of odd depth from a forecast: the depth of the probe, with the reads of each masked stretch added to the copy that stays. The same rule (30 kb or more of 10 kb windows below 0.7 or above 1.5) was now applied to the measured depth of the 47 libraries.

| | Runs | Bases |
|---|---|---|
| Forecast from the probe | 46 | 4,224,728 |
| Measured on all libraries | 37 | 3,943,843 |
| Measured, not in the forecast | 4 | 170,000 |
| Measured, with bases that were not on the list | 10 | 159,753 not on the list |
| Forecast, not measured | 12 | 530,885 |

- **The forecast held.** The measured runs are nearly all on the list already. Two are wholly new: `dec_Chr10_RagTag`:38,470,000–38,500,000 (relative depth 0.12) and `vir_Chr11_RagTag`:0–30,000 (0.08).
- **Most forecast runs that were not measured are short and at the threshold,** for example a forecast of 0.68 and a measured 0.69 in a run that no longer reaches 30 kb. They stay excluded: nothing is taken off the list.
- **One is a real difference between branches.** `dec_Chr07_RagTag`:12,420,000–12,600,000 was at 0.55 in the probe and is at 1.03 in the pool. The probe is branch A, and branch A has fewer copies there than most of the tree (next part).

![Relative depth along the 22 chromosomes, measured on the mapping reference](report_files/mapping_depth.png)

*The tables are [`report_files/mapping_depth_runs.tsv`](report_files/mapping_depth_runs.tsv) (measured) and [`report_files/mapping_forecast_check.tsv`](report_files/mapping_forecast_check.tsv) (forecast). Depth of every sequence in every branch is in [`report_files/mapping_depth_by_sequence.tsv`](report_files/mapping_depth_by_sequence.tsv). No chromosome differs between branches as a whole: a branch's depth on a chromosome is 0.981 to 1.032 of the median of the branches.*

### Branches differ in the number of copies

**Method.** The haplotypes' sequences are cut into windows of 100 kb. A branch's *ratio* in a window is its relative depth divided by the median of the 16 branches. A *run* is two or more windows in a row in which the ratio is below 0.75 or above 1.25. Over all windows of the chromosomes the ratio has a standard deviation of 0.026, and 98% of the values are between 0.946 and 1.061.

**Result.** 30 runs in 15 branches, at seven stretches (1.8 Mbp). Every run is seen in all leaves of its branch.

| Stretch | What the reference has there | Branches with a run (ratio) | Single-copy depth fewer or more |
|---|---|---|---|
| `dec_Chr05_RagTag`:33.5–33.7 Mb | Single-copy sequence | L 0.54, R 0.51, S 0.51, T 0.52 | 99 to 105 kb fewer: no reads at all in 33,570,000–33,660,000 |
| `dec_Chr07_RagTag`:12.4–12.6 Mb | A tandem repeat: two near-identical stretches 118 kb apart (pair P30) | A 0.51, D 0.52 | 106 to 109 kb fewer |
| `dec_Chr04_RagTag`:36.5–36.8 Mb | A tandem repeat: two near-identical stretches 87 kb apart (pair P21) | N 1.31, O 1.31 | 91 to 98 kb more |
| `vir_Chr06_RagTag`:21.9–22.1 Mb | Relative depth 1.48 | N 1.27 | 82 kb more |
| `vir_Chr02_RagTag`:16.9–17.3 Mb | A collapsed array, relative depth 2.98 | A 0.69, B 0.69, D 0.68; J 1.39; S 1.60, T 1.59, R 1.70, L 1.77; K 1.96, Q 2.09 | 0.37 to 0.44 Mbp fewer; 0.44 to 1.32 Mbp more |
| `vir_Chr02_RagTag`:18.4–18.6 Mb | A collapsed array, relative depth 3.41 | B 0.70; R 1.59, L 1.65; K 1.83, Q 1.95 | 0.24 Mbp fewer; 0.39 to 0.62 Mbp more |
| `dec_Chr02_RagTag`:20.8–21.1 Mb | A collapsed array, relative depth 3.51 | B 0.61; H 1.27, P 1.32, G 1.35; O 1.76, N 1.77 | 0.40 Mbp fewer; 0.30 to 0.73 Mbp more |

- **A deletion of about 100 kb in four branches.** L, R, S and T have no reads in 90 kb of the *decipiens*-like chromosome 5, where the other twelve branches are at single-copy depth. The matching stretch of the *virginea*-like chromosome 5 is not on the list of runs, so it has not gained what the other lost. The stretch is gone in every cell of those leaves.
- **One unit of a tandem repeat more or less.** On chromosomes 7 and 4 the difference is close to one unit of the repeat that the reference holds: one fewer in A and D, one more in N and O. Depth alone cannot tell a loss in some branches from a gain in the others.
- **Arrays with different numbers of units.** The last three stretches are arrays that the assembly holds in fewer units than the tree, and the branches differ by hundreds of kb. The rDNA contig `una_h1tg000095l` follows the order of the third (relative depth 1.98 in B, 5.13 in N and 5.22 in O).
- **The same groups of branches come up again and again:** A with D; G, H and P; K with Q; L, R, S and T; N with O. B, E and J are on their own.
- **Not an effect of the sequencing run.** Three stems were sampled twice: K and Q, L and R, S and T. Each pair agrees at every stretch. K and Q were sequenced in different pools, and so were L and R.
- **What it means.** Each of these is a change in the number of copies that arose in one part of the tree and is carried by every branch that grew from it. Changes of this size are rare, so branches that share one are closely related. This is the first signal in the data of how the stems are related: the k-mer comparison of stage 0 saw none.
- **Only large changes are found** by windows of 100 kb. *Decision, 13 December 2026:* a finer scan (10 kb) will be its own analysis, later.

![Each branch against the others along the chromosomes](report_files/mapping_branches.png)

*One row per branch, one column per 100 kb window. Blue is less depth than the median of the branches, orange more. The runs are in [`report_files/mapping_branch_runs.tsv`](report_files/mapping_branch_runs.tsv), and the seven stretches in 10 kb windows in [`report_files/mapping_branch_stretches_windows.tsv`](report_files/mapping_branch_stretches_windows.tsv).*

### Every leaf against its branch

The seven stretches tell groups of branches apart, so they also test whether each library is a leaf of the branch on its label. For every library, the ratio at each stretch is compared with the median of the leaves of its branch. A library *differs* at a stretch if the two are more than 0.25 apart.

- **46 of the 48 libraries agree with their branch at every stretch.** Their largest difference is 0.036 (median), and at most 0.211 (MMNC).
- **`MMBC` is not a leaf of branch B.** It differs at five of the seven stretches. It has the deletion on chromosome 5 (ratio 0.49, where MMBA and MMBB have 1.02 and 1.05), and at the three arrays it has the copy numbers of L, R, S and T and not those of B (1.60 against 0.69, 1.51 against 0.70, 0.93 against 0.61). It agrees with branch L at all seven stretches.
- **Its label was a guess.** Its raw files are named `MMB`, with no letter for the leaf. It was taken for leaf C of branch B because leaves A and B of that branch are present under their names and leaf C is not. *Decision, 13 December 2026:* one library was labelled ambiguously and is not used. It is listed in `config/libraries_not_used.tsv`. Its files keep the name `MMBC`. It is mapped and reported as a library, and left out of the pool and of every branch. Branch B has two libraries and 11.8× of depth.
- **`MMEA` differs from the other two leaves of branch E at the three arrays** (1.29 against 0.88, 1.20 against 0.80, 1.16 against 0.78) and agrees with no other branch at all seven stretches. The number of units in an array may change more easily than single-copy sequence, and no deletion or tandem repeat separates it from E. *Decision, 13 December 2026:* it stays in branch E, and is watched when point mutations are called.

The table per library is [`report_files/mapping_leaf_check.tsv`](report_files/mapping_leaf_check.tsv), and every library at every stretch is in [`report_files/mapping_leaves_at_branch_runs.tsv`](report_files/mapping_leaves_at_branch_runs.tsv).

### What is added to the list of stretches that are not used

The list of *Copy number* (rules E1 to E3) was decided before the mapping, from the probe. Three rules add what the mapping of all libraries shows (`scripts/mapping_exclusions.py`). Nothing is taken off the list, and the mapping reference does not change.

| Rule | What | Stretches | Bases | Not on the list before |
|---|---|---|---|---|
| E4 | Every run of odd depth measured on the libraries in use | 37 | 3,943,843 | 159,753 bp in 10 stretches |
| E5 | The copy that stays of a masked stretch, if its depth at mapping quality 30 or more is below 0.7 | 5 | 957,463 | 544,511 bp in 4 stretches |
| E6 | Every stretch where a branch differs from the others | 7 | 1,800,000 | 400,000 bp in 4 stretches |

- **Before:** 13,619,377 bp in 106 stretches. **After:** 14,703,641 bp in 112 stretches, 1.37% of the mapping reference. Added: 1,084,264 bp.
- **Why E6.** Where branches have different numbers of copies, a difference between branches in the reads is no evidence of a point mutation.
- **The list after this mapping is [`report_files/excluded_regions_round1.bed`](report_files/excluded_regions_round1.bed).** The added stretches, each with its reason, are in [`report_files/excluded_after_mapping.tsv`](report_files/excluded_after_mapping.tsv), and the numbers in [`report_files/excluded_after_mapping_summary.txt`](report_files/excluded_after_mapping_summary.txt).
- **The later stages use [`report_files/excluded_regions_final.bed`](report_files/excluded_regions_final.bed),** which also holds what the mapping with decoys added (rule E7, *What the decoys changed*).

### Where the duplicates come from

The libraries were ordered as PCR-free, and yet 2.90% of the reads are marked as duplicates, of which almost none are optical. A sample of 55,250,726 read pairs (one in 16 of the pairs on the haplotypes at mapping quality 30 or more) shows where they come from.

- **Two kinds of pairs with the same ends.** *Same-strand copies* are two reads of one strand of one molecule, so something was copied: 2.60% of the pairs (1.84% to 3.34% per library). *Both-strand pairs* are the two strands of one fragment, where nothing was copied: 0.26%.
- **Most copies are made within a run.** Of the same-strand copies, 9.26% have their two clusters in different runs, 45.09% in the two lanes of one run, 44.45% on different tiles of one lane, and 1.21% on one tile. Within a run the copies are placed as if at random (49.7% in the other lane, where random placement gives 50.0%). So they arise after the library is loaded and before the clusters settle, not by a camera seeing one cluster twice.
- **A few were in the tube before the runs.** Two pairs that are both in the tube before a library's runs are loaded end up in different runs half of the time, and the both-strand pairs do (50.1%). Same-strand copies do so 8.7% of the time. So copies that were already in the tube are 0.44% of the pairs (0.26% to 0.89% per library), and copies made within a run 2.09% (1.56% to 2.75%).
- **What this does not settle.** A library made without any copying step has no same-strand copies in the tube. 0.44% is small, and fits either a PCR-free library with a little copying somewhere or one to two cycles of PCR. Whether the libraries are PCR-free stays a known uncertainty (`notes/mm_analysis_ideas.md`), and no later step relies on the absence of polymerase errors.

**Reads in the wrong library.** Copies made within a run that turn up in another library of the same run were assigned to the wrong library. Fragments shared by two libraries were counted against the rate expected by chance, which was measured two ways (first lines of `scripts/duplicate_origin.py`).

| Run | 426 | 427 | 429 | 435 |
|---|---|---|---|---|
| Read pairs in the wrong library | 0.06% to 0.16% | 0.07% to 0.16% | 0.03% to 0.06% | 0.02% or less |

At most about one read pair in 600 of a library comes from another library of its run. The tables are [`report_files/duplicate_origin_libraries.tsv`](report_files/duplicate_origin_libraries.tsv) and [`report_files/duplicate_origin_runs.tsv`](report_files/duplicate_origin_runs.tsv), and the numbers in [`report_files/duplicate_origin_summary.txt`](report_files/duplicate_origin_summary.txt).

### What this cannot show

- **Small changes in copy number.** The comparison of branches uses windows of 100 kb and runs of two windows.
- **A swap inside a group.** The leaf check tells groups of branches apart, not the branches of one group. A leaf of L labelled as R would pass.
- **Which state is the older one.** A stretch at half the depth in some branches is a loss there or a gain in the others.
- **Errors smaller than a window.** Depth in 10 kb windows does not see a short collapsed repeat or a short false copy.
- **Whether the libraries are PCR-free.**

Every number of the last five parts is in [`report_files/mapping_depth_summary.txt`](report_files/mapping_depth_summary.txt) or in the tables named above.

## Decoys from the reads that did not map

On 13 and 14 December 2026 the reads that did not map were collected and assembled, the contigs were added to the mapping reference as decoys, and all 48 libraries were mapped again. *Round 1* is the mapping of the section above, to the mapping reference (`round1`). *Round 2* is the mapping to the same reference with the decoys added (`round2`).

The reference of round 1 is inside the new one unchanged: the same sequences, names, coordinates and masked stretches. No read is removed at any step. A decoy only gives a read that is not the plant's a better place to map than the plant's genome.

### Method

- **Collect.** From every CRAM file of round 1, the read pairs with an end that did not map (`samtools view --rf 12`, then `samtools collate` and `samtools fastq`). They are kept in two classes: pairs of which neither end mapped (`neither`), and pairs of which one end mapped (`one`, both reads kept). The counts are checked against `samtools flagstat`.
- **Assemble, two ways.** MEGAHIT 1.2.9 with its own list of k-mer lengths, the reads of all 48 libraries together, contigs of 500 bases or more. Assembly `neither` uses the pairs of class `neither` only. Assembly `either` uses both classes. The library that is not used is included: its reads are as good as any for finding DNA that is not the plant's.
- **Describe every contig** (`scripts/unmapped_contigs.py`): length, GC, low-complexity sequence (dustmasker), rRNA genes (barrnap), the reads of every library that map back to it (bwa-mem2), and where the mapped mates of its reads sit.
- **Test every contig for copies of the reference,** two ways. The contig is cut into pieces of 150 bases every 50 bases, and the pieces are mapped to the mapping reference like reads; a *copy piece* has at least 100 bases aligned with no more than 2% differences. And the duplicate rule of this stage is applied (minimap2 against the unmasked reference).
- **The rule for decoys.** A contig is a decoy unless it is shorter than 500 bases, is a duplicate, is more than 50% low-complexity sequence, or is shorter than 500 bases once its copy stretches are taken out. Copy stretches inside a decoy are replaced by N. The rule is written out in the first lines of the script.
- **The reference with decoys** is the file of round 1, byte for byte, followed by the decoys, named `umr_<number>` (checked with `cmp`).
- **Map** with the rules of round 1, unchanged.
- **Compare the two rounds** (`scripts/round_moved_library.py`, `scripts/round_compare.py`). Every read that is on a decoy in round 2 is looked up in the CRAM file of round 1. Depth is compared in every 1,000 bp window, for all reads and for reads at mapping quality 30 or more.
- **Repeat the checks of round 1** on round 2, and set every table against the one of round 1 (`scripts/round_tables_diff.py`).
- **Two libraries first.** Before the 46 others, MMEA (fewest unmapped reads) and MMQB (most) were mapped and compared as a trial. They gave what all 48 give below.

### The reads that did not map

| All 48 libraries | Reads | Share of reads |
|---|---|---|
| Reads | 2,059,361,538 | |
| Did not map | 16,916,736 | 0.821% |
| In pairs of which neither end mapped | 11,056,188 (5,528,094 pairs) | 0.537% |
| With a mate that mapped | 5,860,548 | 0.285% |

| Per library, % of its reads | Median | Lowest | Highest |
|---|---|---|---|
| Did not map | 0.560 | 0.254 (MMEA) | 4.448 (MMQB) |
| Neither end mapped | 0.287 | 0.008 (MMNA) | 4.170 (MMQB) |
| Mate mapped | 0.278 | 0.212 (MMRC) | 0.463 (MMNC) |

- **The counts agree** with `samtools flagstat`, and between the files written, in 48 of 48 libraries.
- **Five libraries hold 49.0% of the pairs of which neither end mapped:** MMQB (975,736 pairs), MMSC (611,579), MMJC (540,391), MMQC (346,202) and MMNC (234,498).
- **The pairs with one end mapped look like poor reads, not like the edges of missing sequence.** Their share is nearly the same in every library (0.21% to 0.46%). Their mapped ends are spread like all mapped reads: 2.87 per 1,000 mapped reads on the `dec` chromosomes, 2.88 on the `vir` chromosomes, 2.51 on the chloroplast, 3.09 on the mitochondrion and 2.41 on PhiX. Only the unassigned contigs have more (4.76). The end that did not map is nearly always the second read, at poor base quality (*What still does not map*).

The numbers are in [`report_files/unmapped_reads_summary.txt`](report_files/unmapped_reads_summary.txt), per library in [`report_files/unmapped_reads.tsv`](report_files/unmapped_reads.tsv), and the mapped ends per part of the reference in [`report_files/unmapped_mapped_ends.tsv`](report_files/unmapped_mapped_ends.tsv).

### Two assemblies

| | `neither` | `either` |
|---|---|---|
| Read pairs assembled | 5,528,094 | 11,388,642 |
| Contigs | 92,160 | 139,004 |
| Bases | 107,023,049 | 138,175,312 |
| Longest contig | 167,455 | 167,754 |
| N50 | 1,222 | 949 |
| GC | 52.1% | 48.9% |
| Contigs with a stretch that copies the reference | 0 | 52,993 (35,145,439 bp, 25.4% of the bases) |
| Duplicates by the rule of this stage | 0 | 14,542 (10,126,674 bp) |
| Decoys by the rule | 92,020 (106,901,606 bp) | 86,010 (101,264,620 bp) |
| Reads of class `neither` that map back to the decoys | 63.46% | 54.56% |
| The same, lowest library | 35.3% (MMGB) | 4.1% (MMNC) |
| Forecast: unmapped reads that will map to the decoys | 42.2% | 35.9% |

- **The assembly of the pairs of which neither end mapped holds no plant sequence.** None of its 92,160 contigs has a copy stretch. Of its 2,186,414 pieces, 274 map to the reference at all. minimap2 finds no alignment to the unmasked reference.
- **Adding the pairs with one end mapped adds plant sequence and little else.** A quarter of the bases of `either` copy the reference. The rule for decoys takes them out again, and what is left is a smaller set of decoys that catches fewer reads.
- **Decision, 14 December 2026: the decoys are those of `neither`** (`unmapped.decoy_set`).

The summaries are [`report_files/unmapped_contigs_neither_summary.txt`](report_files/unmapped_contigs_neither_summary.txt) and [`report_files/unmapped_contigs_either_summary.txt`](report_files/unmapped_contigs_either_summary.txt).

### The decoys

**The length cut.** The plan was to keep contigs of 1,000 bases or more. The cut was set to 500 (`unmapped.decoy_min_bp`), for two reasons. No contig of any length copies the reference, so the short ones cost the plant nothing that the tests can see. And they catch a third more of the reads:

| Contigs of at least | Decoys | Bases | Reads of class `neither` that map back |
|---|---|---|---|
| 500 bases (used) | 92,020 | 106,901,606 | 63.46% |
| 1,000 | 27,593 | 63,024,390 | 43.48% |
| 2,000 | 7,389 | 36,015,033 | 31.20% |
| 5,000 | 1,745 | 19,891,196 | 21.42% |

Whether the short decoys take anything from the plant is tested below, on the mapping itself.

- **Left out:** 140 contigs of low-complexity sequence (121,443 bp). No contig is left out for another reason, and no decoy has a masked stretch.
- **Most decoys are short and shallow.** The DNA that is not the plant's is at low depth, so it assembles in small pieces: the median depth of a decoy is 4.2×, with the reads of all libraries together (5% of the decoys are below 2.5×, 5% above 15.6×). The median GC of a decoy is 53.2%, against 39.6% for the plant's genome.
- **Most of the sequence comes from few libraries.** For every decoy, the library with most reads on it was found. MMQB is that library for 59.3 Mbp of decoys, MMSC for 17.7 Mbp, MMQC for 7.2 Mbp and MMJC for 6.5 Mbp (figure below). 5,695 decoys have reads from one library only, and 20 from all 48.
- **46 decoys carry rRNA genes** (barrnap). What they match is in *What the decoys are*.
- **71 decoys (430,219 bp) are tied to one place in the reference:** at least ten of their reads have a mate that mapped, and 80% or more of those mates sit in one window of 10 kb. For 54 of them the place is one of the unassigned contigs of the other organism, so these decoys are more of that organism's genome. For 16 it is a place on a chromosome, and for one the mitochondrion. Each such place is in the column `anchor` of the contig table. A place on a chromosome is where a read of another organism finds something similar in the plant, which is the case the decoys are for.

One row per contig, with every measure and the decision, is in [`report_files/unmapped_contigs_neither.tsv.gz`](report_files/unmapped_contigs_neither.tsv.gz). There a contig is named `neither_<number>`; the decoy `umr_<number>` is the same contig.

### Adapter among the decoys

35 decoys (32,508 bp) hold the sequence of an Illumina adapter (`unmapped.adapters`, exact matches, rule `unm_adapter`).

- **They come from read pairs with no insert,** which are adapter from the first base: the adapter, the index of the library, the end that binds the flow cell, then a run of A.
- **Stage 0 cannot see them.** It finds adapter by the overlap of the two reads of a pair, and such a pair has none. Reads with an insert are trimmed.
- **In round 2 these 35 decoys hold 1,264,017 reads,** 16.4% of all reads on decoys. Per library that is 199 reads per million (median), from 36 (MMJA) to 15,443 (MMNC, 1.5% of its reads). Two more libraries are above 1,000 per million (MMOA and MMTA).
- **Decision, 14 December 2026: these read pairs stay in.** They hold no sequence of the genome, and the decoys take them.
- **In a database search they look like something else.** Many database entries carry adapter, so a contig of adapter finds short, near-perfect matches to unrelated organisms. The naming table therefore gives every contig with an adapter the class `adapter`, whatever its matches.

The matches are in [`report_files/unmapped_contigs_neither_adapter.tsv`](report_files/unmapped_contigs_neither_adapter.tsv).

### The reference with decoys

| Part | Sequences | Bases | Of them N |
|---|---|---|---|
| `dec` | 14 | 556,033,901 | 8,441,174 |
| `vir` | 12 | 514,031,223 | 777,198 |
| Chloroplast | 1 | 160,190 | 0 |
| Mitochondrion | 3 | 457,928 | 0 |
| Unassigned contigs | 10 | 1,162,870 | 103,076 |
| PhiX | 1 | 5,386 | 0 |
| Decoys from unmapped reads (`umr`) | 92,020 | 106,901,606 | 0 |
| Total | 92,061 | 1,178,753,104 | 9,321,448 |

The first six rows are the mapping reference of round 1. The table is [`report_files/reference_round2.tsv`](report_files/reference_round2.tsv).

### What the decoys changed

| All 48 libraries | Round 1 | Round 2 |
|---|---|---|
| Reads in the CRAM files | 2,059,361,538 | 2,059,361,538 |
| Reads that did not map | 16,916,736 (0.821%) | 9,783,572 (0.475%) |
| Reads on a decoy from unmapped reads | | 7,719,702 (0.375%) |

| Per library | Median | Lowest | Highest |
|---|---|---|---|
| Did not map, round 1 | 0.560% | 0.254% (MMEA) | 4.448% (MMQB) |
| Did not map, round 2 | 0.349% | 0.248% (MMEA) | 2.572% (MMSC) |
| On a decoy | 0.208% | 0.006% (MMNA) | 2.291% (MMQB) |
| Mapped in round 1 and on a decoy in round 2, per million reads | 134 | 13 (MMNA) | 3,437 (MMNC) |
| Depth of the chromosomes, round 2 over round 1 | 0.99999 | 0.99986 (MMJC) | 1.00000 (MMNA) |
| The same at mapping quality 30 or more | 0.99998 | 0.99889 (MMNC) | 0.99999 (MMEA) |

![Three panels, one mark per library: reads that did not map in both rounds, reads on a decoy, and the decoys each library gave](report_files/decoys_libraries.png)

*Top: the share of a library's reads that did not map, without the decoys (open) and with them (filled), on a log scale. Middle: the reads on a decoy, by where they were in round 1. Bottom: the bases of decoys for which the library holds more reads than any other library. The numbers are in [`report_files/decoys_libraries.tsv`](report_files/decoys_libraries.tsv).*

- **No read was lost.** Every CRAM file of round 2 holds exactly the reads of round 1, in 48 of 48 libraries.
- **The forecast held.** Mapping the collected reads back to the contigs forecast 7,138,651 reads on decoys. Round 2 has 7,719,702 (per library 1.03 to 1.28 times the forecast).
- **Nearly all reads on a decoy had not mapped before:** 7,019,107 in pairs of which neither end had mapped, and 120,674 with a mate that had.
- **579,921 reads had mapped in round 1** (282 per million reads). They are sorted by how they had mapped:

| How the read had mapped in round 1 | Reads |
|---|---|
| *Perfect:* in a proper pair, the whole read aligned, no difference from the reference | 0 |
| *Good:* mapping quality 30 or more, at most 10 bases clipped, differences in at most 2% of the aligned bases | 2 |
| *Poor:* the rest | 579,919 |
| Of the poor: a part of the read had mapped well (50 bases or more, at mapping quality 30 or more, with at most 2% differences) | 7,176 |

- **The decoys took no read that had mapped as the plant's own reads do.** A decoy that held plant sequence would draw perfect reads. There are none.
- **7,176 reads are part plant and part something else** (3.5 per million reads). Of them 6,711 are now on a decoy that holds adapter: the something else is adapter, and 4,339 of them are in MMNC (median of the libraries: 35). The plant part of such a read is still in the CRAM file of round 2, as a supplementary alignment.
- **Nearly half of the reads that moved went to the adapter decoys:** 258,714 of the 579,921. Before, short stretches of them had been aligned to the plant.
- **Depth on the chromosomes is unchanged.** The largest loss in a library is 0.014% (MMJC), and at mapping quality 30 or more 0.111% (MMNC, the library with most adapter). The single-copy depth of the pool is 246.45× (round 1: 246.46×), and 235.77× at mapping quality 30 or more (235.79×).

**Where depth changed.** The pooled depth of the 47 libraries in use was compared in the 1,052,486 windows of 1,000 bp on the chromosomes. The change is given in units of single-copy depth.

| Windows that lost at least | All reads | Mapping quality 30 or more |
|---|---|---|
| 0.02 | 27 | 4 |
| 0.05 | 15 | 1 |
| 0.1 | 10 | 0 |
| 0.2 | 7 | 0 |

- **Nearly every window is unchanged.** 99.98% of the windows changed by between −0.008 and +0.005. No window gained 0.05 or more.
- **26 stretches lost 0.05 or more** (43,386 bp, neighbouring windows joined). 14 of them are on the haplotypes (15,000 bp), 11 on two unassigned contigs of the other organism, and one is PhiX.
- **On the haplotypes the loss is in reads of low mapping quality.** At mapping quality 30 or more, the largest loss of a stretch on a haplotype is 0.060. Eight of the 14 are on chromosome 2 of `dec`, three of them in its first 162 kb. Of the 15,000 bp, 4,000 were already on the list of stretches that are not used, and 11,000 are new.
- **Not every lost read went to a decoy.** The window with the largest loss (0.311, on chromosome 8 of `vir`) lost 120 reads to decoys, too few for that loss. Reads that fit several places equally well are placed by bwa-mem2 at one of them, and a change of the reference can change the place. Such reads have mapping quality 0.
- **Decision, 14 December 2026: these 14 stretches are not used** (rule E7, `scripts/decoy_exclusions.py`). Reads were placed there in round 1 that are on a decoy or at another place in round 2, so reads are not placed there with confidence. The rule takes every stretch on a haplotype that lost 0.05 of single-copy depth or more (`unmapped.stretch_threshold`). The 12 stretches on other sequences are left out, because nothing is called there.

| | Stretches | Bases |
|---|---|---|
| The list after round 1 (rules E1 to E6) | 112 | 14,703,641 |
| Rule E7 | 14 | 15,000, of which 11,000 were not on the list |
| The list for the later stages (rules E1 to E7) | 123 | 14,714,641 (1.37% of the mapping reference) |

The added stretches, each with its reason, are in [`report_files/excluded_after_decoys.tsv`](report_files/excluded_after_decoys.tsv), the numbers in [`report_files/excluded_after_decoys_summary.txt`](report_files/excluded_after_decoys_summary.txt), and the list for the later stages is [`report_files/excluded_regions_final.bed`](report_files/excluded_regions_final.bed).

The stretches are in [`report_files/decoys_changed_stretches.tsv`](report_files/decoys_changed_stretches.tsv), the windows in [`report_files/decoys_changed_windows.tsv.gz`](report_files/decoys_changed_windows.tsv.gz), and every number in [`report_files/decoys_mapping_summary.txt`](report_files/decoys_mapping_summary.txt).

**Split pairs.** In round 2, 96,373 reads on a decoy have their mate on a sequence that is not a decoy. In 5,763 of these pairs both ends are at mapping quality 30 or more and the mate is on a haplotype (at most 867 in one library). They have not been looked at further, and they will not be used for calling: only reads that map as a proper pair are (*What it means for the next steps*).

### The checks of round 1, repeated

The scripts of *Mapping all libraries* were run again on round 2, with the same settings.

| Measure, per library | Round 1 | Round 2 |
|---|---|---|
| Mapped, median | 99.44% | 99.65% |
| Mapped, lowest | 95.55% (MMQB) | 97.43% (MMSC) |
| Properly paired, median | 98.90% | 99.07% |
| Duplicates, median | 2.90% | 2.92% |
| Duplicates, highest | 3.62% (MMHB) | 4.44% (MMNC) |
| Mismatches per 100 mapped bases, median | 0.316 | 0.319 |
| Single-copy depth, median | 5.26× | 5.26× |
| Alignments on the decoys from unmapped reads | | 0.22% (0.01% in MMNA to 2.36% in MMQB) |

- **Every row of every check is in both rounds,** and no verdict changed: the 16 copies that stay, the 37 runs of odd depth, the 46 forecast runs, the 30 runs where a branch differs, the 7 stretches, and the check of the 48 leaves. The largest change of a relative depth is 0.01, and of a leaf's difference from its branch 0.003. At three runs of odd depth, the number of branches in the same class changed by one.
- **MMNC's numbers moved most,** and for one reason. Its read pairs with no insert now map, to a few short decoys. There they count as duplicates of each other (3.01% to 4.44% of its reads), have their mates on another sequence (0.25% to 1.83%) and often have mapping quality 0 (6.56% to 7.89% of its mapped reads).
- **The decoys are nearly empty in most branches.** Over all their bases the relative depth of the pool is 0.032. Per branch it runs from 0.000 (E) to 0.150 (Q).
- **The organelles did not change:** the chloroplast is at 234 times single-copy depth (125 to 526) and the mitochondrion at 30 (19 to 48), as in round 1.

The comparison, row by row, is [`report_files/mapping_round2_against_round1.txt`](report_files/mapping_round2_against_round1.txt). The tables of round 2 are [`report_files/mapping_round2_libraries.tsv`](report_files/mapping_round2_libraries.tsv) and [`report_files/mapping_round2_branches.tsv`](report_files/mapping_round2_branches.tsv), and the summaries [`report_files/mapping_round2_summary.txt`](report_files/mapping_round2_summary.txt) and [`report_files/mapping_round2_depth_summary.txt`](report_files/mapping_round2_depth_summary.txt).

### What the decoys are

Naming does not decide which contig is a decoy. It says what the decoys are, and so which organisms are in which leaves.

- **The search.** Every decoy is cut into windows of 10 kb and searched against NCBI's `core_nt` with megablast (93,155 windows, 107 Mbp), and against the three databases of fungal rRNA genes. This is the search of *Are the contigs outside the chromosomes plant?*, with the same settings.
- **megablast gave a match for 19,625 of the 93,155 windows.** 72.6 Mbp are left without one.
- **A second, more sensitive search** (discontiguous megablast) followed for the contigs outside the chromosomes. For the decoys it cannot cover everything that megablast leaves without a match: it took 4 hours 21 minutes for 3.7 Mbp there. **Decision, 14 December 2026:** it is run on the windows without a match of the contigs of 5,000 bases or more (`unmapped.second_search_min_len`): 1,009 windows of 859 contigs, 6.1 Mbp. The long contigs are the deepest organisms, and they hold most reads per base. The naming table says for every contig whether it had the second search (`second_search`).
- **The second search gave a match for 737 of its 1,009 windows.**
- **The class of a decoy** is the class of organism that matches most of its matched bases: plant, fungus, bacterium, archaeon, virus, other eukaryote or other (`scripts/blast_classes.py`). A decoy with no match in any window is of class `no match`. A decoy that holds adapter is of class `adapter`, whatever it matches.

| Class | Decoys | Bases | Share of the bases | Reads on them in round 2 | Share of the reads on decoys | Identity to the best match, median | GC, median |
|---|---|---|---|---|---|---|---|
| No match | 72,509 | 67,295,200 | 63.0% | 2,992,517 | 38.8% | | 52.5% |
| Fungus | 15,936 | 36,511,216 | 34.2% | 3,291,008 | 42.6% | 78.7% | 54.7% |
| Bacterium | 2,994 | 2,370,707 | 2.2% | 85,295 | 1.1% | 80.8% | 69.1% |
| Other eukaryote | 413 | 547,486 | 0.5% | 75,117 | 1.0% | 85.1% | 36.2% |
| Plant | 111 | 120,829 | 0.1% | 8,738 | 0.1% | 89.4% | 45.1% |
| Adapter | 35 | 32,508 | 0.0% | 1,264,017 | 16.4% | | 34.6% |
| Virus | 20 | 22,269 | 0.0% | 2,988 | 0.0% | 90.2% | 37.1% |
| Other (synthetic constructs) | 2 | 1,391 | 0.0% | 22 | 0.0% | 98.7% | 41.9% |
| All | 92,020 | 106,901,606 | | 7,719,702 | | | |

**Fungi, and the organism of the eight contigs.**

- **Fungi hold a third of the bases and more reads than any other class.** Nearly all of it is ascomycete (36.3 of 36.5 Mbp). The median identity to the best match is 78.7%: no close relative is in the database.
- **The best matches are those of the eight contigs of the other organism** (*Naming the other organism*): *Baudoinia panamericana* (4.7 Mbp), *Recurvomyces mirabilis* (4.1 Mbp), *Saxophila tyrrhenica* (3.4 Mbp), *Zasmidium cellare* (2.2 Mbp), *Cladosporium halotolerans* (2.0 Mbp) and *Neohortaea acidophila* (1.6 Mbp). All but *Cladosporium* are of the order Mycosphaerellales in the NCBI taxonomy.
- **54 decoys are more of that organism's genome.** They are tied to the eight contigs by read pairs (*The decoys*): 36 are fungus by their matches (0.34 Mbp) and 18 have no match (0.04 Mbp). Grouped by the contig they are tied to, their reads come from 28 to 43 libraries (medians), and MMQB is always the library with most, with 14% to 30% of the reads.
- **Most of the fungal sequence has that same spread over the libraries.** MMQB is the library with most reads for 29.5 of the 36.5 Mbp, at 55.2% GC, and it holds a median of 21% of such a decoy's reads. So one fungus, or a few that are alike, is in nearly every library.
- **44 decoys align to a database of fungal rRNA genes,** the genes by which fungi are named, which the eight contigs lack. The table has those with an alignment of 350 bases or more at 95% identity or more.

| Decoy | Bases | Gene | Best match | Identity | Aligned bases | Reads in round 2 | Libraries with reads | Library with most, its share |
|---|---|---|---|---|---|---|---|---|
| `neither_029893` | 959 | 28S | *Phaeothecoidea intermedia* | 98.4% | 850 | 4,047 | 43 | MMQB, 17.1% |
| `neither_013447` | 1,455 | 28S | *Neodevriesia imbrexigena* | 98.2% | 826 | 3,816 | 44 | MMQB, 20.4% |
| `neither_040190` | 816 | 28S | *Pseudotaeniolina globosa* | 97.1% | 816 | 5,674 | 45 | MMQB, 15.1% |
| `neither_083432` | 534 | ITS | *Phaeothecoidea minutispora* | 99.5% | 373 | 1,687 | 42 | MMQB, 17.0% |
| `neither_003092` | 3,337 | 28S | *Pseudotaeniolina globosa* | 95.8% | 359 | 13,359 | 46 | MMQB, 17.4% |
| `neither_048587` | 732 | 28S | *Neophaeomoniella eucalypti* | 96.0% | 700 | 503 | 18 | MMSC, 67.8% |
| `neither_047043` | 745 | ITS | *Neophaeomoniella eucalypti* | 99.7% | 583 | 589 | 18 | MMSC, 73.5% |
| `neither_086414` | 522 | ITS | *Cladosporium ossifragi* or *C. antarcticum* | 99.6% | 522 | 83 | 10 | MMSC, 73.5% |
| `neither_065058` | 620 | ITS | *Lembosiniella eucalyptorum* | 95.6% | 383 | 386 | 26 | MMSC, 62.7% |
| `neither_074877` | 573 | ITS | *[Exophiala] eucalyptorum* | 98.5% | 522 | 30 | 6 | MMQB, 43.3% |
| `neither_019125` | 1,214 | 28S | *Taphrina pruni-subcordatae* | 97.4% | 626 | 419 | 40 | MMRC, 6.4% |

- **The first five rows have the spread of the eight contigs** (42 to 46 libraries, MMQB 15% to 20%), so they are the rRNA genes of that fungus or of its like. The closest are *Phaeothecoidea* (99.5% over 373 bases of the ITS region, 98.4% over 850 bases of the 28S gene), *Neodevriesia* and *Pseudotaeniolina*. In the NCBI taxonomy the first two are Mycosphaerellales (families Teratosphaeriaceae and Neodevriesiaceae) and the third is Capnodiales. This agrees with the order that BLAST gave for the eight contigs, and narrows it: the closest genus is *Phaeothecoidea*. Three different best matches may mean more than one fungus.
- **The species stays open.** The alignments are short pieces of the genes, and the contigs were not sorted into genomes.
- **MMSC has other fungi** (rows six to nine): *Neophaeomoniella eucalypti* at 99.7% over 583 bases of the ITS region, a *Cladosporium*, and *Lembosiniella eucalyptorum*.
- **A relative of *Taphrina* is in 40 libraries at similar levels** (last row: the library with most has 6.4% of the reads).

**The decoys without a match.**

- **They are 63% of the bases, with 38.8% of the reads on decoys.** Their GC is 52.5% (median), like the fungi (54.7%) and unlike the plant (39.6%).
- **The second search names three quarters of the long ones as fungi.** megablast left 533 decoys of 5,000 bases or more without any match (4.28 Mbp). After the second search 406 of them are fungus (3.23 Mbp, median identity 71.1%), 11 other eukaryote, 2 bacterium, and 114 (0.92 Mbp) still have no match.
- **So most decoys without a match are probably fungi too,** more distant from anything in the database than megablast can find. That is not shown for the 72,395 shorter ones (66.4 Mbp), which did not have the second search.
- **Two libraries are exceptions:** the decoys without a match of MMJC (33.0% GC) and MMAC (40.7% GC) go with insect matches (below).

| Length of the decoy, bases | Decoys without a match | Bases | Share of the reads on decoys | GC, median | Second search |
|---|---|---|---|---|---|
| 500 to 999 | 53,590 | 36,323,642 | 17.8% | 51.9% | no |
| 1,000 to 1,999 | 15,340 | 20,334,710 | 11.4% | 53.3% | no |
| 2,000 to 4,999 | 3,465 | 9,714,726 | 8.4% | 54.3% | no |
| 5,000 to 9,999 | 97 | 645,661 | 0.7% | 54.5% | yes |
| 10,000 or more | 17 | 276,461 | 0.4% | 54.7% | yes |

**Which library gives what.** For every decoy the library with most reads on it was found (*The decoys*). The table has the larger classes of the five libraries that stand out.

| Library with most reads | Class | Decoys | Bases | GC, median | That library's share of the decoy's reads, median | Best matches |
|---|---|---|---|---|---|---|
| MMQB | Fungus | 8,765 | 29,481,542 | 55.2% | 21.1% | *Baudoinia panamericana*, *Recurvomyces mirabilis*, *Saxophila tyrrhenica* |
| | No match | 25,310 | 28,425,226 | 54.5% | 30.0% | |
| | Bacterium | 1,542 | 1,279,941 | 68.8% | 47.4% | Alphaproteobacteria, *Hymenobacter* |
| MMQC | No match | 5,983 | 5,170,211 | 54.5% | 33.3% | |
| | Fungus | 1,380 | 1,464,373 | 54.8% | 30.2% | *Saxophila tyrrhenica*, *Neohortaea acidophila*, *Baudoinia panamericana* |
| | Bacterium | 664 | 501,633 | 70.2% | 41.2% | Acetobacteraceae, Alphaproteobacteria, *Roseiarcus* |
| MMSC | No match | 17,129 | 14,201,495 | 49.4% | 74.1% | |
| | Fungus | 3,099 | 2,988,059 | 49.7% | 70.8% | *Exophiala viscosa*, *Aureobasidium pullulans*, *Neodothiora populina* |
| | Bacterium | 668 | 482,372 | 68.5% | 44.4% | Acetobacteraceae, Alphaproteobacteria, *Sphingomonas* |
| MMJC | No match | 7,218 | 6,067,971 | 33.0% | 98.0% | |
| | Other eukaryote | 277 | 384,926 | 32.7% | 96.8% | *Nasonia vitripennis*, *Leptopilina boulardi*, *Phymastichus coffea* |
| | Virus | 15 | 15,275 | 36.5% | 98.3% | *Bracoviriform congregatae*, *Cotesia sesamiae* Mombasa bracovirus |
| MMAC | No match | 1,276 | 1,016,724 | 40.7% | 84.6% | |
| | Other eukaryote | 33 | 36,778 | 41.8% | 89.1% | *Bemisia tabaci*, *Agulla herbsti*, *Tetraleurodes acaciae* |

- **MMQB and MMQC: the widespread fungus, and bacteria.** These libraries hold only a fifth to a third of the reads of their fungal and unmatched decoys, because the same organisms are in most other libraries. MMQA, MMKA and MMKC give the same matches at the same GC. The bacteria are at 69% to 70% GC, mostly Alphaproteobacteria.
- **MMSC has organisms of its own:** 17.2 Mbp at 49% to 50% GC, of which it holds 71% to 74% of the reads. The fungal matches are of other orders than the widespread fungus (*Exophiala*: Chaetothyriales; *Aureobasidium* and *Neodothiora*: Dothideales).
- **MMJC carried an insect.** 277 decoys at 32.7% GC match insects, with parasitoid wasps of three families as the best matches, and 15 match bracoviruses, which parasitoid wasps carry in their own genomes. MMJC holds 97% to 98% of their reads. The 6.1 Mbp of its decoys without a match have the same GC and the same library, so they are most likely the same insect, with no close relative in the database. A gall wasp in the leaf, or a parasitoid of one, would fit. The data do not say.
- **MMAC carried another insect:** 1.0 Mbp without a match at 40.7% GC, and 33 decoys whose best matches are whiteflies (*Bemisia tabaci*, *Tetraleurodes acaciae*).
- **33 decoys are human** (26,700 bp, 2,583 reads): the human DNA of *What still does not map*, where it was deep enough to assemble.
- **The 111 decoys of class `plant` are not the tree's.** The best matches are grasses and conifers, with ryegrass (*Lolium perenne*, 35 kb) first, as pollen on a leaf would give. Others are probably not plant at all: those of MMQB have the GC of the fungus (56.7%), and those of MMJC that of the insect (28.8%), so they are likely sequence of those organisms inside a plant entry of the database. All 111 together hold 8,738 reads.

**The load follows the branch.**

![Five panels, one per class of decoy, one mark per library in the order of the branches: reads on the decoys of that class per million reads of the library, on a log scale](report_files/decoys_classes.png)

*One panel per class of decoy that holds at least 0.5% of the reads on decoys (`unmapped.figure_min_share_pct`). In each panel one mark per library, in the order of the branches: its reads on the decoys of that class, per million of its reads. The log scale is the same in all panels, and the library with most is labelled. The numbers are in [`report_files/unmapped_contigs_neither_names_by_library.tsv`](report_files/unmapped_contigs_neither_names_by_library.tsv).*

| Class | Reads per million reads of a library, median | Lowest | Highest | The three branches with most |
|---|---|---|---|---|
| Fungus | 1,003 | 5.3 (MMEA) | 12,054 (MMQB) | Q, K, S |
| No match | 609 | 4.6 (MMNB) | 12,838 (MMJC) | Q, J, S |
| Adapter | 199 | 36 (MMJA) | 15,443 (MMNC) | N, O, T |
| Bacterium | 5.3 | 0.1 (MMNA) | 558 (MMQB) | Q, S, J |
| Other eukaryote | 6.7 | 0.8 (MMNA) | 1,040 (MMJC) | J, N, A |

- **The three leaves of a branch carry similar amounts of fungus.** The six libraries of branches E and N have 5 to 11 fungal reads per million. The three of Q have 5,469 to 12,054, and the three of K 2,463 to 5,232. That is a range of a thousandfold between branches.
- **The insects and the fungi of MMSC are in one leaf each,** not in the other two leaves of the branch.
- **Adapter follows the library,** not the branch (*Adapter among the decoys*).

**Decoys with reads from every library.** Sequence of the tree that the assembly lacks would be a decoy with reads from all 48 libraries, spread evenly (about 2% in each), at the depth of the plant (single-copy depth of the pool: 246×).

- **20 decoys have reads from all 48 libraries. None is of that kind.** 16 are adapter. One is the longest contig of the widespread fungus (167 kb, 17.4% of its reads from MMQB). One has no match, with 86.4% of its reads from MMJC. One is most likely adapter too: it has the best match of four adapter decoys on that list, and 48.2% of its reads are from MMNC, the library with most adapter.
- **The last is spread nearly evenly:** 1,884 bases at 24.4% GC, with 5.8% of its reads in the library with most. Its depth is 31.5× with all libraries together, an eighth of the plant's, and its best match is the fungus *Taphrina deformans*. It goes with the *Taphrina*-like rRNA gene above.
- **So no decoy is plant sequence missing from the assembly.**

**Where the reads on the decoys were in round 1, by class.** *What the decoys changed* shows that 579,921 reads moved from the plant to a decoy. Here they are by the class of the decoy.

| Class of the decoy | Reads on the decoys | Had mapped in round 1 | Share | As a proper pair at mapping quality 30 or more | Share |
|---|---|---|---|---|---|
| Fungus | 3,291,008 | 130,905 | 4.0% | 52,080 | 1.6% |
| No match | 2,992,517 | 174,934 | 5.8% | 59,515 | 2.0% |
| Adapter | 1,264,017 | 258,714 | 20.5% | 122,422 | 9.7% |
| Bacterium | 85,295 | 3,742 | 4.4% | 1,549 | 1.8% |
| Other eukaryote | 75,117 | 10,314 | 13.7% | 3,362 | 4.5% |
| Plant | 8,738 | 1,029 | 11.8% | 327 | 3.7% |
| Virus | 2,988 | 282 | 9.4% | 91 | 3.0% |
| All decoys | 7,719,702 | 579,921 | 7.5% | 239,346 | 3.1% |
| Of the other eukaryotes, human | 2,583 | 365 | 14.1% | 119 | 4.6% |

- **Without the decoys, 4% to 20% of these reads mapped to the plant,** depending on the class, and 2% to 10% did so as a proper pair at mapping quality 30 or more.
- **They map by a part of the read.** Only two of the 579,921 had mapped at that quality with at most 10 bases clipped and at most 2% differences (*What the decoys changed*).
- **This is what to expect of the DNA that has no decoy:** human DNA, and every organism that is too rare in the reads to assemble. A like share of its reads is on the plant in round 2. Mapping quality and the proper-pair flag do not remove them. A filter on clipping can (*What it means for the next steps*).

One row per contig is in [`report_files/unmapped_contigs_neither_names.tsv.gz`](report_files/unmapped_contigs_neither_names.tsv.gz), and every number of this part in [`report_files/unmapped_contigs_neither_names_summary.txt`](report_files/unmapped_contigs_neither_names_summary.txt). The orders and families are from the NCBI taxonomy of 1 December 2026, looked up with TaxonKit.

### What still does not map

9,783,572 reads (0.475%) do not map to the reference with decoys either. They are of two kinds, and each was checked in its own way.

| Kind | Reads in round 2 | Share of all reads |
|---|---|---|
| A read that did not map, with a mate that did | 6,044,946 | 0.294% |
| Reads in pairs of which neither end mapped | 3,738,626 | 0.182% |

**The reads with a mapped mate are second reads of poor quality.** For the 5,860,548 such pairs of round 1, the base quality of both reads was measured (`seqkit fx2tab -q`, rule `unm_one_quality`). A read is *of low quality* if its mean base quality is below 20 (`unmapped.low_quality`).

| | Reads | Mean base quality, median | Of low quality | GC |
|---|---|---|---|---|
| The ends that did not map | 5,860,548 | 16.7 | 99.1% | 36.0% |
| Their mates, which mapped | 5,860,548 | 30.2 | 10.3% | 39.9% |

- **In 98.1% of these pairs the end that did not map is read 2** (per library 90.7% to 99.2%).
- **This holds in every library:** between 90.8% and 99.9% of the ends that did not map are of low quality.
- **So these are reads of the plant in which the second read failed on the sequencer.** Stage 0 keeps them because its filter removes a pair only when more than 40% of the bases of a read are below Q15, and these reads stay just under that.
- **Nothing is missing from the reference on this evidence.** Sequence that the assembly lacks would give unmapped reads of good quality with mapped mates. Those are at most 0.9% of these reads.

The table per library is [`report_files/unmapped_one_quality.tsv`](report_files/unmapped_one_quality.tsv), and the numbers are in [`report_files/unmapped_one_quality_summary.txt`](report_files/unmapped_one_quality_summary.txt).

**The pairs of which neither end mapped: a sample, searched.** From every library, 300 reads of each kind were drawn at random from the CRAM file of round 2 (`unmapped.left_sample_reads`, 28,800 reads in all) and searched against `core_nt` with megablast, with the settings of the other searches. Each library's result was then multiplied by its number of such reads, to give an estimate for all reads (rule `unm_left_table`).

| Best match, reads in pairs of which neither end mapped | Reads in the sample (of 14,400) | Estimate for all such reads | Share of them | Per million of all reads |
|---|---|---|---|---|
| No match | 12,426 | 3,475,941 | 93.0% | 1,688 |
| Bacterium | 760 | 146,547 | 3.9% | 71 |
| Fungus | 289 | 61,286 | 1.6% | 30 |
| Other eukaryote | 684 | 42,734 | 1.1% | 21 |
| Plant | 136 | 6,851 | 0.2% | 3 |
| Other (synthetic constructs) | 93 | 4,843 | 0.1% | 2 |
| Virus, archaeon | 12 | 423 | 0.0% | 0.2 |

- **Most of what is left has no close relative in the database.** The reads without a match have a GC content of 49.7% (median), like the decoys (53.2%) and unlike the plant (39.6%). They are of the same kinds of organism as the decoys, at too low a depth to assemble.
- **Human DNA is in 42 of the 48 libraries.** 604 sampled reads match *Homo sapiens* at 100% identity. Scaled to all reads that is about 33,000 reads, 16 per million. MMRA has most: 72 of its 300 sampled reads. In the six libraries of branches E and N, which carry little else, 8% to 21% of the sampled reads are human.
- **Other traces of the laboratory:** the skin bacterium *Cutibacterium acnes* (93 sampled reads, at 100% identity), mouse (33 reads in 9 libraries), and *Escherichia coli* (22 reads in 12 libraries).
- **The sample of the reads with a mapped mate finds nothing:** 34 of 14,400 have a match. Their GC content is 35.8%, and 9.0% of them are half or more one base. This fits reads that failed (above).
- **Decision, 14 December 2026: no human genome is added to the reference as a decoy.** The human reads that do not map are about 5 Mbp in all libraries together. Not every human read stays unmapped: of the 2,583 reads on the 33 decoys that are human, 365 (14.1%) had mapped to the plant in round 1, 119 of them as a proper pair at mapping quality 30 or more (*What the decoys are*). A like share of the human reads without a decoy is to be expected on the plant now. Such reads are left to the filters at calling (*What it means for the next steps*).

The table per library is [`report_files/unmapped_left_sample.tsv`](report_files/unmapped_left_sample.tsv), and the numbers are in [`report_files/unmapped_left_sample_summary.txt`](report_files/unmapped_left_sample_summary.txt).

### What this cannot show

- **What the unmatched reads are.** 3.5 million reads in pairs of which neither end maps have no match in the database either. Their GC content says they are not the plant's, and no more than that.
- **Foreign DNA that resembles the plant.** A read of another organism that fits the plant's genome better than any decoy still maps to the plant. The decoys lower that risk only for the organisms that were assembled.
- **What the decoys without a match are.** 67.3 Mbp of decoys match nothing. Their GC, and the second search of the long ones, point to fungi. For the short ones that is not shown.
- **Whether a decoy is one organism, and which species.** Contigs were not sorted into genomes, so the widespread fungus may be several. The rRNA matches are pieces of at most 850 bases.

## Where the reads disagree with the genome

On 14 and 15 December 2026 the disagreements between the short reads and the reference were measured, before anything is corrected. The question is which thresholds to use: which reads count as evidence, and what share of them must disagree with the reference before the reference is changed. **Nothing in this section changes the genome or the alignments, and no threshold is decided here.** Every number comes from the alignments of round 2, and from the 47 libraries in use.

**Everything here is inferred from the reads.** Where this section says that the reference is wrong at a site, or that branches differ, it means that the reads say so under the rule that is stated. Nothing has been checked against anything but short reads.

Every cutoff that could be set is shown as a curve: the cutoff on one axis, what it keeps or changes on the other. Where one value had to be fixed to measure another, the *central setting* was used: mapping quality 30 or more, mapped as a proper pair, at most 10% of the read clipped, base quality 20 or more. **The central setting is a starting point for the measurement, not a decision.** The open decisions are listed in *What it means for the next steps*.

### Method

- **Tally every alignment** (`scripts/read_classes.awk`, one pass over each CRAM file). Each alignment is put in a class by everything a read filter could use: first or second read, duplicate, how the pair mapped, mapping quality, the share of the read that is clipped and at which end, read length, differences from the reference per 100 aligned bases, mapping quality of the mate, the class of sequence it is on, and whether it is in a masked or excluded stretch. The table has one row per class with its count, so any cutoff can be applied to it afterwards.
- **The reads** in the tables below are the primary alignments on the two haplotypes that are not duplicates: 1,832 million of the 2,010 million reads of the 47 libraries.
- **Clip positions.** The same pass writes down every position at which a read is clipped by 10 bases or more. A *break* is a position and side with 10 or more such clipped ends from reads at mapping quality 30 or more, over all libraries (`scripts/clip_breaks.py`). The *share* of a break is its clipped ends over the read depth of the 1 kb window around it.
- **Pileup.** `bcftools mpileup` 1.24 on the reads that pass a setting of the filters, with the reads of each branch as one sample. No read is realigned and no base quality is adjusted (`-B`), overlapping bases of a pair are counted once, and at most 5,000 reads are read at a position. Insertions and deletions use the current model of bcftools (`--indels-cns`). The genome is cut into 558 chunks of 2 Mbp (`scripts/pileup_setting.sh`).
- **The central setting was run on every chunk:** both haplotypes and the unassigned contigs, 1,072 Mbp. **Seventeen other settings** each change one option, and were run on one chunk in every four (140 chunks, 264 Mbp of the chromosomes): mapping quality 0, 1, 20, 40 and 60; pairs that are not proper allowed; clipping of 0%, 5%, 20%, 50% and any; base quality 1, 13 and 30; base qualities adjusted for alignment (BAQ); the older indel model of bcftools; and no read filter at all.
- **A site** is a position that the pileup lists: at least 5 reads, and at least 2% of the reads, do not show the reference. Its *alternative* is the allele, other than the reference, that most reads show.
- **Two shares** are kept apart for every site. *Not the reference*: the reads that do not show the reference, of all reads counted. *One alternative*: the reads that show the alternative. They are the same for a clean substitution. They differ where the reads agree that the reference is wrong but not on what is right, which is common in runs of one base.
- **Four kinds of site:** a substitution; a length change in a *run of one base* (three or more of the same base in the reference); a length change in a *short repeat* (a unit of 2 to 6 bases, two or more copies); any other insertion or deletion.
- **What a branch says.** A branch *judges* a site if it has 8 reads or more there. It *agrees* (A) if 90% or more of them show the alternative, *keeps the reference* (R) if 90% or more show the reference, and is *mixed* (M) otherwise. The pattern of a site is that letter for each of the 16 branches, in the order A B D E G H J K L N O P Q R S T.
- **Depth.** The single-copy depth is the median number of reads counted per position of the chromosomes under the central setting: 230. A site has *normal* depth between 0.5 and 1.5 times that. These two limits are cutoffs like the others, and have a figure of their own (`scripts/disagreement_depth.py`).
- **Along the chromosomes,** the sites are counted in windows of 1 Mbp (`scripts/disagreement_along.py`).
- **The base changes** of the substitution sites are counted by class of site, with the two strands taken together (`scripts/disagreement_spectrum.py`).
- **The tables on sites are for the chromosomes outside the masked and excluded stretches,** 1,052 Mbp, unless a table says otherwise (`scripts/disagreement_sites.py`, whose first lines define every word used here).
- **The organelles** have far more reads and were piled up on their own (*The organelles* below).
- **K-mers** give a check that does not go through the mapping (*The k-mers of the reads* below).

### Which reads: every cutoff against the reads it keeps

| All 47 libraries | Reads | Share |
|---|---|---|
| Reads | 2,009,864,212 | |
| Did not map | 9,579,151 | 0.477% |
| On a decoy | 7,488,000 | 0.373% |
| On the organelles, PhiX or the unassigned contigs | 107,342,678 | 5.341% |
| On the two haplotypes | 1,885,454,383 | 93.810% |
| Duplicates among them | 53,037,867 | 2.813% of them |
| **The reads** (on the haplotypes, not duplicates) | 1,832,416,516 | |

| Central filter | Reads that pass | Reads that only this filter removes |
|---|---|---|
| Mapping quality 30 or more | 91.842% | 7.788% |
| Proper pair | 99.484% | 0.289% |
| At most 10% of the read clipped | 98.554% | 1.183% |
| All three | 90.346% (90.943% of the aligned bases) | |

![Reads kept at every value of four cutoffs](report_files/reads_cutoffs.png)

*Reads kept at every value of a cutoff, for all libraries together (blue) and for each library (grey). Each panel varies one cutoff and holds the others at the central setting.*

- **Mapping quality decides most, and it has steps, not a slope.** Of the reads that pass the other two filters, a cutoff of 1 keeps 94.98%: the 5.02% below it are reads that fit two places equally well. From 1 to 27 hardly anything changes (93.74% at 27). Then come three steps: to 92.08% at 28, to 88.56% at 41, and to 81.99% at 49. A cutoff of 60 keeps 79.72%.
- **So there are four choices of mapping quality that differ,** and round numbers name them: 1 (94.98%), 20 (94.53%, the same plateau), 30 (92.06%; 40 keeps 91.73%), and 60 (79.72%). What each does to the sites is in *The read filters and the sites* below.
- **The pair filter removes 0.29% of the reads** that the others keep.
- **No clipping cutoff can remove more than 2.21% of the reads.** Of the reads that pass the mapping quality and pair filters, 97.79% are not clipped at all. A cutoff of 5% keeps 98.32%, 10% keeps 98.71%, 20% keeps 99.09%, and 50% keeps 99.67%.
- **Two more filters were measured, and neither is part of the central setting.** Of the reads that pass the three central filters, 82.00% have no difference from the reference, 97.04% have at most 2 differences per 100 aligned bases, and 98.95% at most 5. A read length of 100 bases or more keeps 99.82%, and a mate at mapping quality 30 or more keeps 99.94%.
- **The libraries behave alike.** The reads that pass all three central filters are 89.86% (MMSC) to 90.58% (MMDA) of a library's reads.

![The clipped reads](report_files/reads_clipped.png)

*Left: how much of a read is clipped, for the 2.40% of reads that are clipped at all. Middle: what else is known about reads by how much is clipped. Right: reads clipped by more than 10%, per library.*

| Clipped share of the read | Reads | Share of the reads | Clipped at the 3′ end | Pass mapping quality and pair | Aligned part without a difference | More than 5 differences per 100 | Another part aligned elsewhere |
|---|---|---|---|---|---|---|---|
| 0 | 1,788,462,863 | 97.601% | | 91.7% | 82.4% | 0.8% | 0.0% |
| 1 to 5% | 10,141,153 | 0.553% | 83.1% | 88.3% | 30.2% | 20.0% | 0.0% |
| 6 to 10% | 7,322,079 | 0.400% | 82.3% | 88.6% | 29.2% | 27.7% | 0.0% |
| 11 to 20% | 7,324,121 | 0.400% | 83.2% | 87.8% | 31.3% | 31.6% | 5.9% |
| 21 to 50% | 11,569,455 | 0.631% | 80.1% | 83.7% | 35.5% | 33.3% | 17.8% |
| 51 to 100% | 7,596,845 | 0.415% | 63.8% | 73.2% | 47.1% | 30.5% | 13.6% |

- **A clipped read is a different kind of read, however little is clipped.** Of the reads that are not clipped, 0.8% have more than 5 differences per 100 aligned bases. Of the reads clipped by 1 to 5%, 20.0% do, and the figure is 28% to 33% for every class above that.
- **Most clipping is at the end of the read** (the 3′ end: 80% to 83% of the clipped reads up to a clipped share of 50%), where base quality is lowest.
- **Mapping quality does not catch them:** 84% to 89% of the reads clipped by up to 50% pass the mapping quality and pair filters.
- **Few clipped reads are split reads.** A second part of the read is aligned elsewhere for 5.9% of the reads clipped by 11 to 20%, and for 17.8% of those clipped by 21 to 50%.
- **By class of sequence,** 90.07% of the reads on the `dec` chromosomes and 90.76% on the `vir` chromosomes pass all three filters. On the chloroplast 62.35% do, because 32.19% of its reads have mapping quality 0 (the two copies of its inverted repeat). On the mitochondrion 87.63% do.

The numbers are in [`report_files/reads_filters_summary.txt`](report_files/reads_filters_summary.txt). Every point of the curves is in [`report_files/reads_cutoffs.tsv.gz`](report_files/reads_cutoffs.tsv.gz), the classes of clipping in [`report_files/reads_clipped.tsv`](report_files/reads_clipped.tsv), each library in [`report_files/reads_filters_libraries.tsv`](report_files/reads_filters_libraries.tsv), and each class of sequence in [`report_files/reads_sequence_classes.tsv`](report_files/reads_sequence_classes.tsv).

### Where clipped reads pile up

![Clipped ends by position](report_files/clip_breaks.png)

*Left: positions by how many clipped ends they hold. Right: the breaks of the chromosomes by their share of the depth, coloured by what the reference is at the break.*

| Breaks of the chromosomes, by share of the depth | Breaks | At a run of 8 or more of one base | At a short repeat | Elsewhere | Elsewhere, with branches that have no clipped end |
|---|---|---|---|---|---|
| Under 0.1 | 140,573 | 118,920 (84.6%) | 10,166 (7.2%) | 11,487 | 0 |
| 0.1 to under 0.25 | 96,550 | 88,315 (91.5%) | 4,272 (4.4%) | 3,963 | 0 |
| 0.25 to under 0.5 | 15,395 | 14,482 (94.1%) | 218 (1.4%) | 695 | 30 |
| 0.5 or more | 741 | 604 (81.5%) | 21 (2.8%) | 116 | 10 |
| All | 253,259 | 222,321 (87.8%) | 14,677 (5.8%) | 16,261 | 40 |

- **Most clipped ends are alone.** Of 30.6 million clipped ends, 57.5% are the only one at their position. 253,259 positions of the chromosomes hold 10 or more.
- **Nearly all of those positions are at a run of one base.** At 87.8% of the breaks the reference has a run of 8 or more of one base within 15 bases, and at a further 5.8% a short repeat. The aligner clips a read there because the read and the reference differ in the length of the run, which is what the pileup shows as well (*Runs of one base* below).
- **16,261 breaks are elsewhere,** and 811 of them have a share of 0.25 or more. These are the candidates for a difference in structure between the reference and the tree. They are spread over all 22 chromosomes (18 to 58 on each).
- **40 breaks elsewhere are missing from some branches,** which is what a rearrangement in part of the tree would look like. They are listed for the analysis of structure and are not followed up here.

The numbers are in [`report_files/clip_breaks_summary.txt`](report_files/clip_breaks_summary.txt). The list of every break (7 MB) is not in the repository: the workflow writes it to `results/stage_01_genome/disagreements/round2/clip_breaks.tsv.gz`.

### The sites: how many, and of what kind

Under the central setting, 92.60% of the positions of the chromosomes have normal depth, 7.35% have less and 0.05% more. 517,328 sites are listed on the chromosomes: 200,374 substitutions, 231,799 length changes in runs of one base, 59,334 in short repeats, and 25,821 other insertions and deletions. Most of them are at a low share and are sequencing errors, differences among branches or copies; they are not candidates for a correction.

![Sites by share](report_files/disagreements_share.png)

*Sites by the share of reads that disagree with the reference, for each kind of site and both shares. The dashed lines mark 50%, 90%, 95% and 99%.*

![Sites at or above every cutoff](report_files/disagreements_cutoffs.png)

*How many sites a cutoff on the share would change, for every cutoff from 50% to 100%. Left and middle: by kind, for the two shares. Right: all kinds, when every branch is also asked to reach a share of its own.*

| Share at least | Substitutions | Runs of one base | Short repeats | Other indels | All | Per Mbp |
|---|---|---|---|---|---|---|
| **Reads that show one alternative** | | | | | | |
| 50% | 8,656 | 145,523 | 5,466 | 2,010 | 161,655 | 153.6 |
| 80% | 2,078 | 83,266 | 1,648 | 761 | 87,753 | 83.4 |
| 90% | 303 | 38,244 | 751 | 339 | 39,637 | 37.7 |
| 95% | 146 | 14,491 | 280 | 160 | 15,077 | 14.3 |
| 99% | 116 | 1,987 | 59 | 66 | 2,228 | 2.1 |
| 100% | 113 | 849 | 31 | 52 | 1,045 | 1.0 |
| **Reads that do not show the reference** | | | | | | |
| 50% | 8,732 | 155,409 | 9,825 | 2,420 | 176,386 | 167.6 |
| 80% | 2,095 | 122,264 | 3,122 | 926 | 128,407 | 122.0 |
| 90% | 311 | 78,525 | 1,403 | 444 | 80,683 | 76.7 |
| 95% | 153 | 39,562 | 681 | 233 | 40,629 | 38.6 |
| 99% | 124 | 6,779 | 105 | 80 | 7,088 | 6.7 |
| 100% | 122 | 2,533 | 49 | 60 | 2,764 | 2.6 |

- **The reference has very few wrong bases.** 303 substitutions reach a share of 90%, and 116 reach 99%: one in 3.5 million positions, and one in 9 million. Most of those are at low depth, where few reads decide. At normal depth 115 substitutions reach 90%, and 22 reach 99% (*The depth of a site* below).
- **Nearly everything above 90% is a length change in a run of one base:** 38,244 of 39,637 sites (96.5%) by one alternative, and 78,525 of 80,683 (97.3%) by reads that do not show the reference.
- **For substitutions the two shares are the same. For runs they are far apart:** 78,525 runs have 90% of the reads against the reference, and at 38,244 of them 90% of the reads agree on what the length should be.
- **For substitutions, any cutoff from 90% to 99% gives nearly the same list** (303, 146, 116 sites). The cutoff decides how many runs of one base are changed, and little else.

### Runs of one base

![Runs of one base](report_files/disagreements_runs.png)

*Top left: how many runs of each length the chromosomes have. Top right: the share of the runs of each length at which the reads show another length than the reference. Bottom left: at the sites where most reads show a run one base longer, the share of the reads that show it, by length of the run. Bottom right: the two shares against each other, for every listed run.*

| Length of the run in the reference | Runs in the chromosomes | Sites listed | 50% or more of the reads show one other length | of the runs | 90% or more | 95% or more | The reads show a longer run (of the sites at 50% or more) |
|---|---|---|---|---|---|---|---|
| 3 to 7 | 64,785,537 | 4,527 | 1,379 | 0.002% | 1,075 | 988 | 92.7% |
| 8 | 262,709 | 1,400 | 766 | 0.29% | 520 | 467 | 92.6% |
| 9 | 154,477 | 7,564 | 6,354 | 4.11% | 5,185 | 4,319 | 98.7% |
| 10 | 140,246 | 32,118 | 26,126 | 18.63% | 16,840 | 6,645 | 99.3% |
| 11 | 69,165 | 41,271 | 25,002 | 36.15% | 9,201 | 1,650 | 98.6% |
| 12 | 46,901 | 38,929 | 22,936 | 48.90% | 4,007 | 326 | 97.8% |
| 13 | 32,628 | 30,044 | 19,001 | 58.24% | 1,082 | 59 | 97.1% |
| 14 | 25,040 | 23,450 | 15,608 | 62.33% | 247 | 18 | 96.7% |
| 15 | 19,208 | 17,636 | 11,414 | 59.42% | 52 | 4 | 95.6% |
| 16 to 19 | 34,882 | 29,238 | 15,577 | 44.66% | 27 | 9 | 84.4% |
| 20 or more | 13,450 | 5,622 | 1,360 | 10.11% | 8 | 6 | 31.8% |
| All | | 231,799 | 145,523 | | 38,244 | 14,491 | 95.7% |

- **The reference is short by a base in a large share of its long runs.** From a length of 9 the share of runs at which most reads show another length rises steeply: 4% of the runs of 9, 19% of the runs of 10, 36% of the runs of 11, and about half to 60% of the runs of 12 to 16.
- **The disagreement goes one way.** At 95.7% of these sites the reads show a longer run than the reference, and at 67.3% the difference is exactly one base. Errors of the short reads would go both ways. This is the known weakness of Nanopore reads in runs of one base: the assembly has them too short.
- **The longer the run, the less the reads agree with each other.** At runs of 10, a quarter of the sites at 50% or more also reach 95%. At runs of 13 it is 0.3%. So a cutoff on the share is, for runs, a cutoff on their length: 95% changes hardly any run of 12 bases or more, 90% hardly any of 14 or more, and 50% few of 20 or more.
- **That is the reads' own error, and it can be measured.** The table below takes the sites of normal depth at which most reads show a run one base longer than the reference. The share of the reads that still show the reference length rises by 2 to 3 points with every base of the run: 3.0% at a run of 9, 8.1% at 11, 15.7% at 14, 27.1% at 18. Short reads lose a base in a long run that often. So the share of the reads that agree on the longer run has a ceiling, and the ceiling falls with the length of the run. The organelles show the same at 5,000 to 60,000 reads per site (*The organelles* below).
- **No single cutoff on the share fits every run.** The median site of a run of 9 is at 97.0%, of a run of 11 at 90.1%, and of a run of 14 at 79.1%. A cutoff of 95% misses most runs of 10 or more that are wrong, and a cutoff of 90% misses half of the runs of 11 and nearly all of 14 or more.

| Length of the run in the reference | Sites of normal depth where most reads show one base more | Reads that show the longer run, median site | 10% of the sites are below | 90% of the sites are below | Reads that show the reference length, median site |
|---|---|---|---|---|---|
| 8 | 450 | 98.7% | 76.1% | 99.6% | 1.3% |
| 9 | 4,809 | 97.0% | 93.4% | 98.7% | 3.0% |
| 10 | 17,411 | 93.7% | 86.7% | 96.8% | 5.7% |
| 11 | 14,756 | 90.1% | 82.4% | 94.7% | 8.1% |
| 12 | 12,722 | 86.7% | 78.4% | 92.4% | 10.4% |
| 13 | 9,904 | 82.6% | 73.8% | 89.6% | 13.2% |
| 14 | 7,408 | 79.1% | 70.2% | 86.7% | 15.7% |
| 15 | 4,220 | 75.2% | 65.8% | 83.3% | 18.5% |
| 16 | 1,714 | 71.9% | 61.9% | 80.7% | 21.2% |
| 17 | 490 | 67.9% | 58.6% | 78.8% | 24.0% |
| 18 | 109 | 63.5% | 53.7% | 75.2% | 27.1% |
- **Above about 20 bases the short reads cannot tell.** There the reads more often show a shorter run than the reference (68% of the sites). Short reads lose bases in a run, more of them the longer the run, so a shorter run in the reads is what their own error looks like, and no cutoff should be trusted.
- **These runs are also where the clipped reads pile up** (*Where clipped reads pile up* above): a read that ends inside a run that is too short in the reference is clipped or aligned with mismatches. So the wrong runs do harm beyond their own position.

| Runs of one base: reads that do not show the reference | under 50% of the reads show one alternative | 50 to under 90% | 90% or more | All |
|---|---|---|---|---|
| 50 to under 90% | 9,482 | 67,402 | | 76,884 |
| 90 to under 95% | 255 | 18,531 | 20,177 | 38,963 |
| 95 to under 99% | 128 | 18,123 | 14,532 | 32,783 |
| 99% or more | 21 | 3,223 | 3,535 | 6,779 |

- **At 39,877 runs, 90% or more of the reads reject the reference and 50 to 90% agree on one other length.** A rule on one share alone either leaves these (one alternative at 90%) or has no say on what to change them to (not the reference at 90%). A rule with two numbers handles them: change the site if at least 90% of the reads do not show the reference and at least 50% show the same alternative. That is 78,121 runs.

### What the branches say

![What the sites in each band are](report_files/disagreements_bands.png)

*For each band of share: what the branches say (left) and the kind of site (right).*

![The branches, one by one](report_files/disagreements_branches.png)

*Left: of the sites at 90% or more, how many pass when every branch must have a number of reads and a share of its own. Middle: the sites where the branches differ, by how many branches show the alternative. Right: the same sites by their share in all reads.*

| Band of share (one alternative) | Sites | Every branch agrees | Branches differ | Some branch mixed | No branch judges | Depth normal |
|---|---|---|---|---|---|---|
| 10 to under 50% | 175,381 | 188 | 16,468 | 121,252 | 32,801 | 53.5% |
| 50 to under 90% | 122,018 | 1,164 | 5,407 | 104,373 | 10,942 | 63.8% |
| 90 to under 95% | 24,560 | 321 | 62 | 23,955 | 222 | 95.0% |
| 95 to under 99% | 12,849 | 2,662 | 0 | 10,113 | 74 | 96.5% |
| 99 to under 100% | 1,183 | 996 | 0 | 187 | 0 | 98.0% |
| 100% | 1,045 | 888 | 0 | 0 | 157 | 79.5% |

- **Asking every branch to agree at 90% does not work.** A branch has about 14 reads at a site. Of the 39,637 sites at 90% or more, 1,363 have 8 reads or more and a share of 90% or more in every one of the 16 branches. With one read or more and a share of 50% or more in every branch it is 38,277. The rule that the plan had in mind throws out 97% of the sites for want of reads, not for want of agreement.
- **The useful question is the other way round: does any branch keep the reference?** Of the sites at 90% or more, 103 have a branch with 8 reads or more that shows the reference at 90% or more. At 95% or more, none has.
- **14,275 sites differ cleanly among branches:** every branch judges, and each branch either agrees or keeps the reference. 12,573 of them are substitutions. These are differences among the stems of the tree, which is what the project is after, and they are found here without any caller.
- **They fall into few groups.** 49 patterns hold all 14,275 sites, and 28 patterns hold all but 27 of them. The groups nest like a tree, and they are the groups that the changes in copy number gave (*Branches differ in the number of copies*): A with D, then E, then B; G with P, then H; N with O; K with Q, then J; L with R, and S with T.

| Branches that show the alternative | Sites | Substitutions | Median share in all reads |
|---|---|---|---|
| J, K, Q | 1,496 | 1,266 | 18.5% |
| All but L, R, S, T | 1,357 | 1,190 | 75.1% |
| A, B, D, E, G, H, P | 1,287 | 1,151 | 43.3% |
| N | 1,116 | 984 | 7.2% |
| N, O | 1,008 | 885 | 13.5% |
| G, H, P | 865 | 731 | 17.3% |
| O | 688 | 648 | 6.2% |
| S, T | 632 | 570 | 12.1% |
| L, R | 607 | 502 | 12.4% |
| L, R, S, T | 602 | 530 | 24.6% |
| All but J, K, Q | 548 | 510 | 81.2% |
| E | 523 | 466 | 7.0% |
| B | 509 | 495 | 4.9% |
| J | 448 | 413 | 6.1% |
| K, Q | 448 | 377 | 12.5% |
| A, D | 444 | 374 | 14.1% |
| A, B, D, E | 332 | 293 | 25.9% |
| H | 225 | 186 | 6.7% |
| A, B, D, E, G, H, N, O, P | 214 | 185 | 57.0% |
| A, D, E | 186 | 160 | 20.8% |
| All but K, Q | 170 | 157 | 87.4% |
| All but L, R | 97 | 84 | 87.6% |
| All but S, T | 58 | 50 | 87.0% |

- **At 2,444 sites the reference holds an allele that only a minority of the branches have,** and the share in all reads is between 57% and 88%: the reference agrees with L, R, S and T against all others at 1,357 sites, with J, K and Q at 548, with K and Q at 170, with L and R at 97, with S and T at 58, and with those seven branches together at 214. By the reads these are not errors of the assembly. They are places where the tree is not one genome, and the reference shows one of its versions.
- **The reference is not the image of one stem.** It shares alleles with groups that exclude each other: with L and R against S and T, and with S and T against L and R; with L, R, S and T against J, K and Q, and the reverse. One stem cannot do that. The simplest reading, and it is a reading, is that the DNA for the assembly came from more than one stem, or from tissue that mixes their lineages, among the group J, K, L, Q, R, S, T. The reference never agrees with a group among the other nine branches against the rest (4 sites against 1,287 for A, B, D, E, G, H, P).
- **Substitutions between 50% and 90% are mostly of this kind.** Of 8,353, the branches differ cleanly at 4,520, no branch judges at 2,723 (low depth), and every branch agrees at 76.

| Clean differences among branches (substitutions) | Sites | C to T | T to C | Other changes |
|---|---|---|---|---|
| The reference has the allele of most branches | 10,369 | 59.3% | 12.0% | 28.7% |
| The reference has the allele of the fewer branches | 2,204 | 15.2% | 55.6% | 29.1% |
| of those: all branches but L, R, S, T show the alternative | 1,190 | 11.6% | 59.7% | 28.7% |
| all but J, K, Q | 510 | 10.6% | 61.2% | 28.2% |
| all but K, Q | 157 | 10.2% | 54.8% | 35.0% |
| all but L, R | 84 | 9.5% | 61.9% | 28.6% |
| all but S, T | 50 | 4.0% | 82.0% | 14.0% |

*The change is from the reference base to the alternative, with both strands together: C to T includes G to A, and T to C includes A to G (`scripts/disagreement_spectrum.py`).*

- **The base changes say which allele is the new one.** A mutation is most often C to T. Where the reference has the allele of most branches, 59.3% of the sites are C to T and 12.0% are T to C: the branches that show the alternative have the mutation. Where the reference has the allele of the fewer branches it is the mirror image, 15.2% and 55.6%: there the reference has the mutation, and most branches the base from before it.
- **This holds for every group of branches with 50 sites or more.** Each of the 23 groups that show the alternative against the rest is mostly C to T (41.6% to 76.3%). Each of the five groups that the reference sides with against the rest is mostly T to C (54.8% to 82.0%).
- **So the reference holds mutations of five groups: L, R, S and T; J, K and Q; K and Q; L and R; S and T.** These are new alleles in each case, so the finding does not depend on where the tree is rooted. It is the same reading as above: the assembly is not the image of one stem.

### The depth of a site

![Depth and the sites](report_files/disagreements_depth.png)

*Top left: the positions of the chromosomes by depth. Top right: how often each class of site occurs among the positions at each depth. Bottom: what a lower and an upper limit on depth keep. Depth is relative to the single-copy depth of 230 reads; the grey band and the dashed lines mark the limits used in the other tables, 0.5 and 1.5.*

| Depth, relative to single-copy | Positions | Substitutions at 90% or more, per Mbp | Indels at 90% or more, per Mbp | Clean differences among branches, per Mbp | Other substitutions at 10 to 90%, per Mbp |
|---|---|---|---|---|---|
| 0 to 0.25 | 49,303,014 | 3.27 | 6.43 | 0.00 | 346.92 |
| 0.25 to 0.5 | 28,031,522 | 1.43 | 51.98 | 0.00 | 705.46 |
| 0.5 to 0.75 | 69,916,537 | 0.29 | 106.53 | 0.16 | 164.10 |
| 0.75 to 1.25 | 868,603,490 | 0.11 | 34.59 | 13.53 | 11.61 |
| 1.25 to 1.5 | 36,050,719 | 0.17 | 5.30 | 22.97 | 5.99 |
| 1.5 to 2 | 224,429 | 8.91 | 17.82 | 13.37 | 360.92 |
| 2 or more | 343,772 | 26.18 | 14.54 | 0.00 | 351.98 |

For this table and figure the excluded stretches are counted with the chromosomes, so that sites and positions cover the same sequence: that gives 331 substitutions at 90% or more, where the tables above have 303.

- **Sites at a middle share crowd where depth is off.** Substitutions at 10 to 90% that are not clean differences among branches are 12 per Mbp between 0.75 and 1.25 of single-copy depth, 164 per Mbp between 0.5 and 0.75, and 350 to 700 per Mbp below 0.5 and above 1.5. These are reads of two copies mapped to one place, or of one place split over two.
- **Most wrong bases of the reference are at low depth too.** Of the 331 substitutions at 90% or more, 60.7% are below 0.5 of single-copy depth, in 7.35% of the positions. In sequence of normal depth there are 119.
- **The upper limit of 1.5 costs nothing.** Only 0.05% of the positions are above it, with thirty times the rate of sites at a middle share. A limit of 1.25 would remove 3.4% of the positions and 6.6% of the clean differences among branches, and the sequence between 1.25 and 1.5 is the cleanest there is.
- **The lower limit is the one that matters.** At 0.5 it keeps 92.60% of the positions and 37.0% of the substitutions at a middle share. At 0.75 it keeps 85.96% and 17.5%. So the last 6.6% of the positions, between 0.5 and 0.75, hold as many of those sites as all the sequence above.
- **A lower limit must not be applied to the depth of an indel as the pileup gives it.** Fewer reads are counted at an insertion or deletion than at the positions beside it, so indels sit at lower depth in this figure: a lower limit of 0.75 keeps 86.0% of the positions and 76.6% of the indels at 90% or more. For a rule on runs of one base, depth is better taken from the positions beside the run.
- **The clean differences among branches say nothing about the lower limit.** A branch judges with 8 reads, so such a site needs 128 reads, which is 0.56 of single-copy depth. There are none below that by definition.

The numbers are in [`report_files/disagreements_depth_summary.txt`](report_files/disagreements_depth_summary.txt), and every class of depth in [`report_files/disagreements_depth.tsv`](report_files/disagreements_depth.tsv).

### Where along the chromosomes

![Sites along the chromosomes](report_files/disagreements_along.png)

*Sites per Mbp in windows of 1 Mbp along the 22 chromosomes, one panel per class of site. Grey: less than half of the window can be used (N, or a masked or excluded stretch).*

| Class of site | Sites | Per Mbp, `dec` | Per Mbp, `vir` | Lowest and highest chromosome, per Mbp | Share of the sites in the 5% of windows with most |
|---|---|---|---|---|---|
| Runs of one base, 50% or more of the reads show one other length | 145,523 | 134.37 | 146.32 | 126.16 to 157.10 | 6.6% |
| Substitutions, 90% or more | 303 | 0.31 | 0.27 | 0.13 to 0.54 | 40.1% |
| Other insertions and deletions, 90% or more | 1,090 | 1.07 | 1.03 | 0.80 to 1.33 | 18.6% |
| Clean differences among branches | 12,573 | 12.03 | 12.20 | 10.26 to 13.78 | 9.5% |
| Other substitutions, 10 to 90% | 58,204 | 54.31 | 57.93 | 50.35 to 59.94 | 7.3% |

- **No chromosome and no region stands out.** Every class with enough sites to tell is spread evenly. The chromosomes differ by a factor of 1.2 to 1.3, and the 5% of windows with most sites hold 6.6% to 9.5% of them, where an even spread gives 5%.
- **The two haplotypes are alike.** The `vir` chromosomes have 9% more runs that are too short (146 against 134 per Mbp) and 7% more substitutions at a middle share. The rest is the same.
- **So the errors of the reference come from how it was made, not from where they are.** There is no region to set aside, and one rule can correct the whole genome.
- **The wrong bases are too few to show a pattern.** 812 of the 1,045 windows have no substitution at 90% or more. The window with most has 11 (`dec` chromosome 1, 29 to 30 Mbp). All 11 are at low depth, and ten of them lie in the 5.6 kb between two stretches that are not used.
- **The differences among branches are everywhere,** at 5 to 20 per Mbp in 90% of the windows. No part of the genome is without them, and none is crowded with them.

The numbers are in [`report_files/disagreements_along_summary.txt`](report_files/disagreements_along_summary.txt), every window in [`report_files/disagreements_windows.tsv`](report_files/disagreements_windows.tsv), and every chromosome in [`report_files/disagreements_by_sequence.tsv`](report_files/disagreements_by_sequence.tsv).

### What each cutoff for changing the genome would do

| Cutoff on the share of reads that show one alternative | Sites changed | Substitutions | Runs of one base | Of the substitutions: branches differ | Sites where a branch keeps the reference | Sites at normal depth where no branch keeps the reference | Substitutions among those |
|---|---|---|---|---|---|---|---|
| 50% | 161,655 | 8,656 | 145,523 | 4,570 | 10,510 | 106,026 | 300 |
| 90% | 39,637 | 303 | 38,244 | 50 | 103 | 37,628 | 49 |
| 95% | 15,077 | 146 | 14,491 | 0 | 0 | 14,392 | 28 |
| 99% | 2,228 | 116 | 1,987 | 0 | 0 | 1,990 | 22 |

**More than 50%.**
- *For:* it is the only cutoff that reaches most of the runs that are too short in the reference (145,523), up to a length of about 19. It makes the reference the consensus of the tree, not of the stems that were sequenced for the assembly.
- *Against:* it changes 4,570 substitutions at which the branches differ, and 10,510 sites at which some branch keeps the reference at 90% or more. At those sites the reads show two alleles in the tree, and a correction step would be choosing between them. Asking the branches removes those, and leaves 300 substitutions at normal depth. 251 of them are between 50% and 90%, and they are not plain errors either: 72.9% are C to T, the depth of the median site is 0.67, and some branch is mixed at 245. What they are is not known. Between 50% and 90% only 63.8% of the sites have normal depth, so many are in copies and other trouble. And at runs of 14 or more the reads agree so little that the most common length is often not the right one (*The k-mers of the reads* below).

**More than 90%.**
- *For:* it changes 39,637 sites, of which 37,628 have normal depth and no branch that keeps the reference. It leaves the sites where the tree has two alleles, except those where a single branch differs: 15 of 16 branches is 93.75%, so one branch can be outvoted.
- *Against:* 103 sites have a branch that keeps the reference, 50 of them substitutions. These need the question to the branches (no branch keeps the reference), which removes them. It leaves three quarters of the runs that are too short (107,279 runs between 50% and 90%).

**More than 95%.**
- *For:* no site at this cutoff has a branch that keeps the reference, so the rule needs no second condition. 95% of its sites have normal depth.
- *Against:* it changes 15,077 sites, and leaves 24,560 between 90% and 95% that are nearly all (23,753) runs of one base where the reads reject the reference. For substitutions it differs from 90% by 157 sites and from 99% by 30. Its work is done on runs of 9 to 11 bases only.

**More than 99%.**
- *For:* only sites where nearly every read agrees are changed: 2,228 sites, among them 116 substitutions.
- *Against:* at a depth of 230, two or three stray reads decide. A site with one read from a copy elsewhere, or one sequencing error, fails. It leaves 94% of what 90% would change, nearly all of it runs of 9 to 12 bases that the reads reject at 90% or more.

- **Which share the rule means matters more than the number.** At 90%, "one alternative" changes 39,637 sites and "not the reference" 80,683. The two-number rule above (90% not the reference, and 50% one alternative) changes 80,217 sites.
- **The depth of the site belongs in the rule.** Of the sites at 90% or more (one alternative), 37,731 have normal depth and 1,906 do not. At 100% it is 831 of 1,045: a site where every read disagrees is often a site with few reads.
- **For substitutions the choice hardly matters.** In sequence of normal depth, with no branch that keeps the reference, 49 substitutions are changed at 90%, 28 at 95% and 22 at 99%. The choice of cutoff is a choice about runs of one base.
- **A stricter cutoff does not make the changed runs more certain.** The k-mers confirm the runs of 9 to 12 bases equally often under every one of these cutoffs (*The rules compared*, in *The k-mers of the reads* below). What a stricter cutoff does to runs is change fewer of them.

### The read filters and the sites

Every filter on reads was varied in turn, with the others at the central setting, on one chunk in every four: 264.2 Mbp of the chromosomes, 25.1% of them. Two things are counted for each setting. *What it keeps:* the 3,112 clean differences among branches in those chunks (substitutions at which every branch judges, and each agrees or keeps the reference) are the sites whose reads a filter should keep, and the reads that show the alternative at them are counted. *What it lets in:* the other substitutions at a share under 10%, which are mostly errors.

![What each cutoff on reads does to the sites](report_files/disagreements_read_filters.png)

*Each column varies one cutoff; the central value is ringed. Rows: positions with normal depth; reads kept at the clean differences among branches; other substitutions at a low share; substitutions and indels at a middle share; all sites at 90% or more.*

| Setting | Positions with normal depth | Clean differences still listed | Reads with the alternative at them, of central | Other substitutions under 10% | Sites at 90% or more (substitutions, indels) |
|---|---|---|---|---|---|
| **Central** | 91.70% | 3,112 | 100.0% | 32,282 | 73, 9,660 |
| Mapping quality 0 | 97.92% | 3,112 | 100.8% | 37,137 | 66, 9,693 |
| Mapping quality 1 | 94.19% | 3,112 | 100.7% | 34,535 | 72, 9,737 |
| Mapping quality 20 | 93.84% | 3,112 | 100.6% | 33,012 | 72, 9,706 |
| Mapping quality 40 | 91.45% | 3,112 | 99.7% | 31,810 | 71, 9,627 |
| Mapping quality 60 | 80.20% | 3,018 | 87.4% | 26,592 | 80, 9,027 |
| Pairs that are not proper allowed | 91.72% | 3,112 | 100.3% | 32,533 | 77, 9,663 |
| No clipping (0%) | 91.42% | 3,112 | 99.5% | 25,363 | 88, 9,676 |
| Clipping up to 5% | 91.57% | 3,112 | 99.8% | 28,686 | 79, 9,717 |
| Clipping up to 20% | 91.84% | 3,112 | 100.1% | 37,095 | 79, 9,565 |
| Clipping up to 50% | 92.06% | 3,112 | 100.2% | 44,726 | 78, 9,416 |
| Any clipping | 92.12% | 3,112 | 100.3% | 47,161 | 74, 9,335 |
| Base quality 1 | 92.11% | 3,112 | 103.5% | 1,531,222 | 49, 9,651 |
| Base quality 13 | 92.07% | 3,112 | 103.4% | 1,214,655 | 52, 9,652 |
| Base quality 30 | 91.32% | 3,112 | 97.3% | 21,478 | 93, 10,188 |
| Base qualities adjusted (BAQ) | 91.56% | 3,112 | 98.9% | 12,490 | 51, 9,670 |
| No filter on reads | 98.38% | 3,112 | 101.4% | 56,814 | 56, 9,231 |

- **Which sites reach 90% hardly depends on the read filters.** Across all these settings there are 49 to 93 substitutions and 9,027 to 10,188 indels at 90% or more in the sample. So the read filters matter little for the correction of the genome. They matter for calling, where the sites at a low share are the false calls.
- **Clipped reads bring errors out of proportion to their number.** With no clipped read at all, 99.5% of the reads that show the alternative at the clean differences are kept, and there are 25,363 other low-share substitutions. A cutoff of 10% adds 0.5% of reads and 27% more such sites (32,282). Any clipping adds 0.8% of reads and 86% more (47,161). A cutoff of 5% is between (28,686).
- **Mapping quality from 1 to 40 changes little on the sites,** and much on how much of the genome is covered. Positions with normal depth are 94.19% at a cutoff of 1, 93.84% at 20, 91.70% at 30 and 91.45% at 40. A cutoff of 60 leaves 80.20%, loses 12.6% of the reads with the alternative at the clean differences, and loses 94 of the 3,112 clean differences altogether.
- **The correction does not depend on the cutoff on mapping quality.** In the sample, 20,417 sites have 90% or more of the reads against the reference under the central setting. With reads of every mapping quality counted, 20,176 of them are still on the list, 241 are not, and 374 are new. With no clipped read at all it is 19,668, 749 and 1,158.
- **The pair filter costs 0.3% of the reads with the alternative at the clean differences, and removes 0.8% of the low-share sites.** It does little either way on these alignments.
- **Base quality is the strongest filter by far.** Counting bases of quality 13 to 19 adds 3.4% of the reads with the alternative and multiplies the low-share substitutions by 38 (1,214,655 against 32,282). A cutoff of 30 costs 2.7% of the reads with the alternative and removes a third of the low-share sites (21,478).
- **Adjusting base qualities for alignment (BAQ) removes 61% of the low-share substitutions** (12,490 against 32,282) and costs 1.1% of the reads with the alternative. It lowers the quality of bases that may be misaligned next to an insertion or deletion. That so many low-share sites go suggests that many of them sit beside runs of one base that are too short in the reference, and would go with the correction. This is to be tested on the third mapping before BAQ is taken up or left.

**The indel model decides what the runs look like.** With the older model of bcftools (`-X illumina-1.18`), the same reads give 443 indels at 90% or more in the sample, against 9,660 with the current one (`--indels-cns`), and 37,408 under 10% against 11,798. Substitutions are untouched. The older model counts a read that does not span a run cleanly as a read for the reference. Which model is right is not a matter of opinion: the k-mers of the reads do not go through either (*The k-mers of the reads* below).

The numbers are in [`report_files/disagreements_summary.txt`](report_files/disagreements_summary.txt) (parts 1 to 9). The tables behind the figures: [`disagreements_by_share.tsv.gz`](report_files/disagreements_by_share.tsv.gz) (sites at every whole percent of share, per setting), [`disagreements_cutoffs.tsv.gz`](report_files/disagreements_cutoffs.tsv.gz) (sites at or above every cutoff, with and without conditions on the branches and on depth), [`disagreements_bands.tsv`](report_files/disagreements_bands.tsv), [`disagreements_two_shares.tsv`](report_files/disagreements_two_shares.tsv), [`disagreements_runs.tsv`](report_files/disagreements_runs.tsv), [`disagreements_branch_patterns.tsv`](report_files/disagreements_branch_patterns.tsv) and [`disagreements_settings.tsv`](report_files/disagreements_settings.tsv). The base changes are in [`disagreements_spectrum_summary.txt`](report_files/disagreements_spectrum_summary.txt), [`disagreements_spectrum.tsv`](report_files/disagreements_spectrum.tsv) and [`disagreements_spectrum_patterns.tsv`](report_files/disagreements_spectrum_patterns.tsv). Two lists are not in the repository, and the workflow writes them to `results/stage_01_genome/disagreements/round2/sites/`: every listed site (`sites.tsv.gz`, 36 MB), and every site with a share of 50% or more with what each branch shows (`candidates.tsv.gz`, 14 MB).

### The k-mers of the reads

This check does not go through the mapping. The 21-mers of the trimmed reads of all 47 libraries were counted with meryl and added up (the *pool*). Every 21-mer of the two haplotypes was then looked up in the pool.

- **Merqury** counts the k-mers of the reference that no read has, and turns that into a quality value (QV).
- **Low runs.** A k-mer of the reference is *low* if the reads have it fewer than 50 times. Consecutive low k-mers make a *low run* (`scripts/kmer_low_runs.awk`). One wrong base makes a low run of 21 k-mers.
- **Merfin** was asked about every site of the haplotypes at which 10% or more of the reads do not show the reference, 342,288 sites: do the k-mers of the reads fit the sequence better with the change or without it? It would make 116,942 of the changes.
- **GenomeScope** gave the count of a k-mer that is on one haplotype only, which Merfin needs: 225. Its fit is in [`report_files/kmers_genomescope.png`](report_files/kmers_genomescope.png).

![The k-mers of the reads against the reference](report_files/kmers.png)

*Top: the k-mers of the reads by count; the k-mers of the chromosomes by how often the reads have them; and the quality value of each haplotype when a k-mer must be in more than one read to count as found. Bottom: the sites of the pileup that lie in a low run; the sites that Merfin would change, by share and kind; and the same for runs of one base, by length of the run.*

| | `dec` | `vir` | Both haplotypes |
|---|---|---|---|
| K-mers of the reference | 547,592,367 | 513,253,745 | 1,060,846,112 |
| In no read | 30,678 | 21,453 | 52,131 |
| Quality value (Merqury) | 55.74 | 57.01 | 56.31 |
| Quality value if a k-mer must be in 5 reads | 50.40 | 50.88 | 50.62 |
| In 20 reads | 45.50 | 45.78 | 45.64 |
| In 50 reads | 42.06 | 42.33 | 42.19 |

- **The pool** holds 262 billion 21-mers. 10.0 billion are different, and 8.2 billion of those were seen once: errors of the reads. K-mers that are on one haplotype only peak at a count of 225, and k-mers on both at 444.
- **By Merqury's measure the reference is very good:** a quality value of 56.3, which is one wrong base in about 430,000.
- **That measure does not see the runs that are too short.** A read that loses a base in a run has exactly the k-mers of a reference that is one base short, so Merqury finds them. If a k-mer must be in 20 reads to count as found, the quality value is 45.6 (608,295 k-mers not found), and with 50 reads it is 42.2 (1,343,690).
- **The low runs and the pileup point at the same places.** The chromosomes have 97,855 low runs whose lowest count is under 20. 66,288 of them (68%) hold a site of the pileup, and 62,554 hold a site at which 50% or more of the reads show one alternative.
- **The k-mers support the same substitutions.** Of the 115 substitutions at 90% or more and normal depth, Merfin would change 103.

| Length of the run in the reference | Share 50 to under 90%: sites, and Merfin would change | Share 90 to under 95% | Share 95 to under 99% | In a low run (all sites at 50% or more) |
|---|---|---|---|---|
| 9 | 322, 60.2% | 514, 73.0% | 3,659, 72.9% | 69.0% |
| 10 | 3,450, 72.9% | 8,328, 79.6% | 5,598, 81.3% | 75.0% |
| 11 | 7,185, 82.2% | 6,368, 85.3% | 1,201, 85.0% | 78.6% |
| 12 | 9,422, 78.5% | 3,114, 78.3% | 186, 74.2% | 66.9% |
| 13 | 9,060, 56.7% | 831, 49.7% | 13, 53.8% | 34.6% |
| 14 | 7,242, 19.7% | 166, 15.1% | | 7.0% |
| 15 | 4,206, 2.9% | 14, 7.1% | | 1.5% |
| 16 | 1,714, 1.2% | | | 1.1% |

*Runs of one base at which the reads show one base more than the reference, at normal depth: what Merfin says, by length of the run and by the share of the reads that show the longer run.*

- **Runs of 9 to 12 bases are confirmed, and the share of the reads makes no difference.** Merfin would change 73% to 82% of the runs of 10 to 12 at a share of 50 to 90%, and 74% to 85% of those at 90% or more. A run of 11 at which 60% of the reads show the longer run is as likely to be wrong in the reference as one at 97%. This is what the ceiling on the share predicts (*Runs of one base*).
- **Where most reads keep the reference, Merfin keeps it too:** it would change 5.0% of the runs at a share of 10 to 50% (normal depth).
- **From 14 bases on, the k-mers cannot tell.** Merfin's answer falls to 57% at runs of 13, 20% at 14 and 3% at 15, at every share alike, and the low runs stop at the same length. A 21-mer that holds a run of 14 has 7 bases left for the sequence beside it, and is found at many runs of the genome. So for runs of 14 to 19 there is the pileup alone. What speaks for the pileup there is the direction: the reads show a longer run at 97% of the sites at runs of 14, 96% at 15 and 84% at 16 to 19, where the errors of short reads make runs shorter.
- **About a fifth of the runs of 9 to 12 are not confirmed, at any share.** Whether the k-mers cannot see those, or the pileup is wrong there, is not known.
- **Length changes in short repeats are not confirmed.** Merfin would change 9.9% of those at a share of 90 to 95% and 40.6% of those at 95 to 99% (normal depth), and few of them lie in a low run (8.5% and 37.6%). The k-mers of a repeat are found at many repeats, so this may be the same blindness as for long runs. The 751 short repeats at 90% or more stay open.
- **K-mers alone cannot tell an error from an allele.** Of the 2,177 clean differences among branches at a share of 50 to 90%, Merfin would change 1,951 (89.6%). Those are sites where the tree has two alleles and the reference has the rarer one. A correction from pooled reads, by k-mers or by pileup, overwrites them unless the branches are asked.
- **The indel model is settled for runs.** The current model of bcftools lists these runs, and the older model does not (*The read filters and the sites*). The k-mers side with the current model.

**The rules compared.** The table takes the sites of normal depth at which no branch keeps the reference. For each rule it gives the sites that the rule would change, and the share of them that Merfin would change too. The rules are the four cutoffs on the reads that show one alternative, and two rules with two numbers. No rule is chosen here.

| Rule | Substitutions | Runs under 9 bases | Runs of 9 to 12 | Runs of 13 | Runs of 14 to 19 | Short repeats | Other indels | All |
|---|---|---|---|---|---|---|---|---|
| 50% show one alternative | 300, 85.3% | 1,573, 79.0% | 67,116, 80.6% | 14,281, 57.3% | 19,033, 11.3% | 2,998, 5.6% | 682, 44.3% | 106,026, 62.6% |
| 90% | 49, 85.7% | 1,454, 81.6% | 33,922, 80.5% | 995, 49.4% | 231, 13.0% | 707, 22.6% | 270, 64.4% | 37,628, 78.1% |
| 95% | 28, 89.3% | 1,365, 82.3% | 12,547, 78.8% | 47, 44.7% | 11, 0.0% | 264, 43.9% | 130, 74.6% | 14,392, 78.3% |
| 99% | 22, 95.5% | 960, 82.5% | 904, 77.4% | 2 | 1 | 52, 57.7% | 49, 93.9% | 1,990, 79.8% |
| 90% do not show the reference, and 50% show one alternative | 49, 85.7% | 1,501, 82.0% | 54,911, 81.8% | 6,574, 58.8% | 4,636, 13.8% | 1,186, 13.6% | 345, 64.6% | 69,211, 73.8% |
| 95% do not show the reference, and 50% show one alternative | 28, 89.3% | 1,450, 83.0% | 29,296, 82.6% | 2,902, 59.8% | 1,640, 13.7% | 604, 19.4% | 194, 75.8% | 36,119, 76.5% |

- **For runs of up to 12 bases a stricter cutoff buys nothing.** Merfin would change 77% to 83% of the runs of 9 to 12 under every rule. The rule at 50% changes 67,116 of them and the rule at 99% changes 904. The runs that a stricter rule leaves alone are confirmed as often as the runs it changes.
- **What the rule at 50% adds beyond that, the k-mers cannot check:** 14,281 runs of 13 bases and 19,033 runs of 14 to 19.
- **The rules with two numbers sit between.** With 90% of the reads against the reference and 50% for one alternative, 54,911 runs of 9 to 12 are changed (81.8% confirmed), and 4,636 runs of 14 to 19.
- **For substitutions and other indels a stricter cutoff does buy something, on few sites.** Merfin would change 85.3% of the 300 substitutions at 50%, and 95.5% of the 22 at 99%. For other indels it is 44.3% of 682 and 93.9% of 49.
- **Short repeats are confirmed least under every rule:** 5.6% at 50%, and 57.7% at 99%.

The numbers are in [`report_files/kmers_summary.txt`](report_files/kmers_summary.txt). The tables: [`kmers_qv.tsv`](report_files/kmers_qv.tsv) (quality value per haplotype and chromosome, at every threshold), [`kmers_low_runs.tsv`](report_files/kmers_low_runs.tsv), [`kmers_sites.tsv`](report_files/kmers_sites.tsv) (sites by kind and share: in a low run, and what Merfin says) [`kmers_run_lengths.tsv`](report_files/kmers_run_lengths.tsv) (the same by length of the run) and [`kmers_rules.tsv`](report_files/kmers_rules.tsv) (the rules compared).

### The organelles

The chloroplast (160,190 bp) and the three sequences of the mitochondrion (355,146, 79,427 and 23,355 bp) have far more reads than the chromosomes, so they were piled up on their own (`scripts/organelle_sites.py`). Three things differ from the pileup of the chromosomes. The limit on the reads that are read at a position is 100,000 and is set in the config; the highest depth of any position is 80,129. The pileup was run under the central setting and again without the cutoff on mapping quality. And it was run on all read pairs, on a random 10% and on a random 1% of them.

| Sequence | Median depth, central setting | Median depth, no cutoff on mapping quality | Positions without a read, central setting | Sites at 50% or more (one alternative) | Sites at 90% or more |
|---|---|---|---|---|---|
| Chloroplast `pltd_ctg000001c` | 52,236 | 60,405 | 49,696 | 12 | 7 |
| Mitochondrion `mito_ctg000001l` | 7,117 | 7,328 | 17,430 | 11 | 5 |
| Mitochondrion `mito_ctg000002l` | 8,244 | 8,262 | 290 | 1 | 0 |
| Mitochondrion `mito_ctg000003c` | 6,097 | 6,163 | 0 | 4 | 1 |

- **The cutoff on mapping quality removes the inverted repeat of the chloroplast.** 49,696 of its positions have no read at mapping quality 30 or more, because the two copies of the repeat are identical. For the organelles the pileup without that cutoff is the one to use. Elsewhere the two agree: of the 14 sites at 90% or more without the cutoff, 13 are at 90% or more with it.
- **The organelle sequences have no wrong base.** No substitution has 90% or more of the reads against the reference.
- **Their errors are those of the chromosomes: runs of A or T that are a base short.** All 13 sites at 90% or more are runs of 10 or 11 bases at which the reads show one base more.
- **Depth does not lift the ceiling on the share.** At those 13 sites, 90.5% to 96.1% of 5,261 to 61,651 reads show the longer run, and every branch alone says the same within a few points. On the chromosomes, at 230 reads, the median site is at 93.7% for a run of 10 and at 90.1% for a run of 11 (*Runs of one base*). So the reads that still show the reference length are errors of the reads, and more reads do not remove them.
- **Longer runs fall below 90% here too.** At 14 more runs, of 11 to 14 bases, 69.4% to 89.8% of 2,371 to 39,959 reads show one longer run: one base more at 9 of them, two more at 4, and three more at 1.
- **A wrong run makes false substitutions beside it.** At 7 of those 14 runs, 10.8% to 29.5% of the reads also show a substitution at the base before the run: the base of the run in its place. This is how the aligner fits a longer run into a reference that is too short, and it is seen here at thousands of reads.
- **With fewer reads, chance decides at a cutoff of 90%.** On 10% of the read pairs (median depth 609 to 5,215), all 13 sites are at 90% or more again. On 1% of them (61 to 514), all 13 are listed with the same alternative, 8 are at 90% or more, and 2 other sites reach 90%. The chromosomes have 230 reads.

**The mitochondrion differs among branches.** At 16 sites of the mitochondrion every branch has reads, some branches show the alternative in most of their reads and others in under 10%. The chloroplast has no such site.

| Sequence | Position | Reference > alternative | Branches that show the alternative | Lowest share among them | Highest share among the other branches |
|---|---|---|---|---|---|
| `mito_ctg000001l` | 2,275 | T > A | N | 99.6% | 1.6% |
| | 24,233 and 24,234 | T > G and C > A | S, T | 99.8% | 0.5% |
| | 49,498 | C > G | A, B, D, E, N, O | 99.5% | 2.1% |
| | 65,334 | a run of 11 T, one more | all but O | 82.1% | 2.7% |
| | 78,865 | G > A | O | 99.7% | 6.2% |
| | 101,153 | C > A | A, D, E | 99.7% | 0.8% |
| | 129,853 | T > G | H | 99.5% | 0.0% |
| | 130,115 | T > G | A, B, D, E, H, J, K, N, O, Q | 99.6% | 7.6% |
| | 130,291 | G > C | N | 99.2% | 0.3% |
| | 167,200 | A > T | G, H, P | 95.8% | 27.3% |
| | 268,047 | G > T | O | 100.0% | 6.9% |
| `mito_ctg000002l` | 22,652 | A > G | H | 81.5% | 36.8% |
| `mito_ctg000003c` | 21,503 | C > A | N | 100.0% | 0.7% |
| | 21,742 | A > T | A, B, D, E | 100.0% | 0.4% |
| | 47,359 | C > A | E | 100.0% | 0.3% |

- **The reads say that the stems differ here.** At 13 of the 15 substitutions the branches that show the alternative have it in 99% or more of their reads. A copy of mitochondrial sequence in the chromosomes cannot do that: at 230 reads among 6,000 to 8,000 it would be under 4% of the reads.
- **The groups are mostly those of the chromosomes** (*What the branches say*): S with T; A with D and E; A with B, D and E; G with H and P; and the single branches N, O, H and E. Two sites do not fit them: one is shared by A, B, D, E, N and O, and one by A, B, D, E, H, J, K, N, O and Q. A cell has many copies of the mitochondrial genome, and a difference among them can be lost or fixed in each stem on its own.
- **13 of the 15 substitutions are transversions,** where the clean differences on the chromosomes are 71.2% transitions. This is not followed up here.
- **So the question to the branches matters for the mitochondrion.** At position 65,334 of `mito_ctg000001l`, 85.6% of all reads show a run one base longer than the reference, and branch O shows the reference.

The numbers are in [`report_files/organelles_summary.txt`](report_files/organelles_summary.txt), and every listed site of every run, with the share in each branch, in [`report_files/organelles_sites.tsv`](report_files/organelles_sites.tsv).

### What this cannot show (disagreements)

- **What is right at a run of 14 bases or more.** The pileup says that the reference is short at most of them, and the k-mers cannot check it. From about 20 bases most disagreements go the other way, towards a shorter run, which is the direction of the reads' own error. The reads do cross these runs (a read has 150 bases), but the number of bases that they show in one cannot be trusted.
- **Why a fifth of the runs of 9 to 12 are not confirmed by the k-mers,** and whether the reference or the reads are right about the length changes in short repeats.
- **Structure.** The positions where clipped reads pile up away from runs and repeats were counted and not looked at. A difference longer than the aligner opens as a gap is not in the pileup at all.
- **How the read filters act together.** Each was varied alone, on a quarter of the chromosomes.
- **The 7.35% of the positions at low depth.** Most reads there have low mapping quality, so the share of the reads that pass says little about the sequence. Whatever the rule, these positions are corrected on thin evidence or not at all.
- **What changes once the reference is corrected.** The reads of round 2 are aligned to a reference with runs that are too short, and are clipped or misaligned around them. Some of the sites at a low share are made by that. How many is measured in stage 2, on the third mapping.
- **Which stems the assembly came from.** The alleles that the reference shares with some branches and not with others say that it is not the image of one stem. That is a reading of the reads, not a record of what was sampled.
- **What the differences in the mitochondrion are.** They are listed, and they follow the stems. Whether each is a change of one base or the edge of a rearrangement was not looked at.
- **Sites that the pileup does not list.** A position is listed with 5 reads and 2% of the reads against the reference. That is far below any cutoff for the correction, and it is not a rule for calling.

## The reference, corrected

The reference of round 2 was changed at the sites where the short reads of the tree consistently show another sequence. The result is the reference of round 3 (`results/stage_01_genome/ref/round3/ref.fa`). The rule was decided on 15 December 2026, from the measurements of the section above. All libraries are mapped to the new reference next.

**Everything here is inferred from the reads.** A *change* is a site at which the reads pass the rule below. The corrected reference is the sequence that most reads of the sampled branches show. Where the stems differ, it now carries the allele that most of the sampled stems have. That is not the sequence of the stem that was assembled, and it is not known to be the sequence that the tree started from.

### The rule

A site is changed to its alternative if all of this holds:

1. At least **90%** of the reads counted at the site do not show the reference.
2. At least **50%** of them show the alternative, and no other allele has as many reads.
3. The site is a substitution, a length change in a run of one base, or another insertion or deletion. Length changes in short repeats are left as they are.
4. The depth of the site is between **a quarter and double** the usual depth.
5. It does not touch the same bases of the reference as another site that passes.

The words are those of the measurement (*Where the reads disagree with the genome*):

- **A site** is one position of the pileup, with the alternative that most reads show there. A substitution and an insertion or deletion at the same position are two sites.
- **The reads counted** are the reads that map as a proper pair with at most 10% of the read clipped, at any mapping quality. A base counts from base quality 20.
- **The depth of a site** is the number of reads counted as a base at its position. For an insertion or deletion that is the base before it, because fewer reads are counted for or against a length change than cover the place.
- **The usual depth** is the median depth of the positions that are not N: of the 22 chromosomes for every sequence of a haplotype, and of the sequence itself for the chloroplast and each sequence of the mitochondrion.
- **Two changes touch the same bases** if the records of the two changes overlap in the reference. The record of an insertion or deletion holds the base before it. Of such a group none is made.

**What is corrected:** the chromosomes and the unplaced sequences of the two haplotypes, with the stretches that are excluded from calling, and the organelles. The masked stretches are N and have no reads. The unassigned contigs, PhiX and the decoys are copied as they are.

**The decisions** (15 December 2026), each with the measurement that it rests on:

| Question | Decision | Why |
|---|---|---|
| The share of reads at which the genome is changed | 90% against the reference, and 50% that agree on one alternative | At a run that is too short in the reference, the reads that do not show the reference spread over two or three lengths. Asking 90% for one of them leaves the longer runs uncorrected |
| A rule of their own for runs of one base | No. One rule for every kind of change | A stricter cutoff does not make the changed runs more certain: the k-mers support the same share of them under every cutoff |
| What the branches are asked | Nothing. A condition that no branch keeps the reference was looked at and left out | It adds a condition for little. *What the branches show*, below, says what that leaves in |
| Depth | 0.25 to 2 times the usual depth | Limits that are multiplicative. The lower limit was 0.5 in a first run and was lowered the same day, because it cut into ordinary runs (*The lower limit on depth*, below) |
| Length changes in short repeats | Left as they are | The k-mers do not support them. There is no point in changing something that we are unsure of into something else that we are unsure of |
| The organelles | The same rule, with their own usual depth | The inverted repeat of the chloroplast has no read above mapping quality 0, so the reads are counted at any mapping quality |
| Which reads are counted | Proper pairs with at most 10% of the read clipped, at any mapping quality | An arbitrary cutoff, and a round one. The list of sites hardly depends on it (*The read filters and the sites*). A cutoff on mapping quality was left out: where the reference is wrong the reads map less well, the organelles need it off, and it moves under 2% of the changes (*The correction and mapping quality*) |
| The read filters for calling | Left for stage 2 | The reads of round 2 are clipped and misaligned around the runs that are corrected here, so the filters are set on the third mapping |
| Which stems the assembly came from | Not needed | The correction moves the reference towards the sequence that most sampled stems share, whichever stem was assembled |
| Changes beside a site that was left | Made like any other | The genome and the reads will still hold errors, and not all can be found here. Such sites are judged when the calls are made (*The k-mers, before and after*) |
| Changes that make a long run shorter | Made like any other | One rule, applied whether a run gets longer or shorter (confirmed 15 December 2026, when the stage was closed). Nothing here can check them, and long runs are left out of calling (*What this cannot show*) |

- **No cutoff on mapping quality is used for the correction.** The central setting of the measurement asked for mapping quality 30. Both were piled up on the whole genome, so the choice is one line of the config (`correction.reads`), and *The correction and mapping quality*, below, shows what it changes.

### Method (correction)

The rules are the last part of [`Snakefile`](Snakefile), and the numbers are in `config.yaml` under `correction`.

- **The pileup.** `bcftools mpileup` with the options of the measurement (*Method* of the section above), with the reads counted as the rule says: the haplotypes in the 548 chunks of 2 Mbp, the organelles in pieces of 10 kb with their limit of 100,000 reads per position ([`scripts/correction_pileup.sh`](scripts/correction_pileup.sh)). Beside every insertion or deletion it also writes the depth of the base before it.
- **The rule.** [`scripts/correction_sites.py`](scripts/correction_sites.py) applies the tests in the order above to every site at which at least half of the reads do not show the reference, and writes for each site which test it fails first. A site at which the reference is N is never changed.
- **The changes.** `bcftools norm` writes every site that passes in its shortest form, and stops if an allele does not match the reference. [`scripts/correction_overlaps.py`](scripts/correction_overlaps.py) takes out the changes that touch the same bases. The plugin `bcftools +remove-overlaps` was tried for that first. On a test it missed an overlap at the last base of a deletion, and two records at one position.
- **The new reference.** `bcftools consensus` makes the changes and writes the chain file. The rule stops unless it reports every change as made and none as left out.
- **The checks,** the k-mers and the tables: [`scripts/correction_check.py`](scripts/correction_check.py), [`scripts/correction_kmers.py`](scripts/correction_kmers.py), [`scripts/correction_report.py`](scripts/correction_report.py).

### What was changed

**79,527 changes on 28 sequences.** 99.3% of them are length changes in runs of one base, and nearly all of those make the run longer. Every change is one record of [`report_files/correction_changes.vcf.gz`](report_files/correction_changes.vcf.gz), with the reads counted, the two shares, the depth, and what each branch shows.

![Three panels. Left: changes in runs of one base by the length of the run, most at 10 and 11 bases. Middle: depth of the sites that pass the two shares, with the limits at 0.25 and 2. Right: changes per Mbp on each of the 22 chromosomes, between 69 and 84.](report_files/correction_changes.png)

| Kind | Changes | Insertions | Bases inserted | Deletions | Bases deleted |
|---|---|---|---|---|---|
| Substitution | 171 | | | | |
| Length change in a run of one base | 78,935 | 77,873 | 134,476 | 1,062 | 1,451 |
| Other insertion or deletion | 421 | 279 | 557 | 142 | 244 |
| All | 79,527 | 78,152 | 135,033 | 1,204 | 1,695 |

- **The reference is 133,338 bp longer.** It had 1,178,753,104 bp and has 1,178,886,442. The 9,321,448 N are as they were ([`report_files/reference_round3.tsv`](report_files/reference_round3.tsv)).
- **171 bases were replaced,** 170 of them on the chromosomes, which have 1,052 million bases that are not N.
- **The runs are runs of A or T** (98.9%), with a median length of 11 bases in the old reference. 5% are shorter than 9 bases, and 95% have at most 14.
- **Short runs were one base short, long runs two.** Up to 12 bases, most changed runs gain one base. From 13 bases, more gain two than one.

| Length of the run in the old reference | Changes | One base longer | Two bases longer | Three or more longer | Shorter |
|---|---|---|---|---|---|
| Under 9 bases | 1,682 | 1,380 | 143 | 140 | 19 |
| 9 to 12 | 61,048 | 38,042 | 13,211 | 9,601 | 194 |
| 13 | 8,145 | 2,423 | 4,236 | 1,359 | 127 |
| 14 to 19 | 7,978 | 1,144 | 4,873 | 1,318 | 643 |
| 20 or more | 82 | 0 | 1 | 2 | 79 |

The table by single lengths is [`report_files/correction_runs.tsv`](report_files/correction_runs.tsv).

**How the sites fell out,** test by test ([`report_files/correction_funnel.tsv`](report_files/correction_funnel.tsv)):

| Test, in the order of the rule | Sites left |
|---|---|
| At least half of the reads do not show the reference (the sites that were looked at) | 180,571 |
| The reference is not N | 180,567 |
| 90% of the reads do not show the reference | 82,150 |
| 50% show one alternative | 81,596 |
| Not a length change in a short repeat | 80,228 |
| Depth at least a quarter of the usual depth | 79,553 |
| Depth at most double the usual depth | 79,527 |
| Does not touch another change | 79,527 |

- **The usual depth is 237 reads** on the haplotypes, so the limits are 59 and 474 reads. It is 60,405 reads on the chloroplast, and 7,328, 8,262 and 6,163 on the three sequences of the mitochondrion ([`report_files/correction_usual_depth.tsv`](report_files/correction_usual_depth.tsv)).
- **The two shares decide.** Of the 180,567 sites looked at, 81,596 pass both.
- **1,368 length changes in short repeats** pass both shares and are left as they are.
- **675 sites that pass both shares have less than a quarter of the usual depth,** and 26 have more than double. 153 of the 675 are substitutions: of the 335 substitutions that pass both shares, nearly half are at that depth.
- **No change touches another,** so none was taken out for that ([`report_files/correction_overlaps.tsv`](report_files/correction_overlaps.tsv) has no rows).

### The lower limit on depth

The lower limit was half the usual depth in a first run, and was lowered to a quarter on the same day (15 December 2026). This is why.

- **The first run made 70,740 changes and left 9,462 sites for low depth** that pass both shares. 9,167 of those were runs of one base.
- **They were ordinary runs, not runs in stretches of odd depth.** The sites of the haplotypes that pass both shares have a median depth of 0.74 of the usual depth, not 1, and the class with most sites is 0.7 to 0.8 ([`report_files/correction_depth_of_sites.tsv`](report_files/correction_depth_of_sites.tsv)). 9,371 of the sites under 0.5 are in the haplotypes outside the stretches that are not used.
- **Fewer reads are counted beside a run, the fewer the longer the run.** The median depth of the runs that pass both shares is 0.86 at a run of 9 bases, 0.75 at 11, 0.66 at 13 and 0.53 at 16. It also falls with the number of bases that the change adds or takes away: 0.83 for one base, 0.67 for two, 0.51 for five or more. So at a run, half the usual depth is not a sign of a stretch that the reference holds twice.
- **What the limit is there for lies lower.** Sites at which the few reads present come from elsewhere show among the substitutions: 111 of the 335 that pass both shares are under 0.1 of the usual depth.

What the k-mers of the reads say about the sites of each class of depth (Merfin, as in *The k-mers of the reads*; [`report_files/correction_depth_and_kmers.tsv`](report_files/correction_depth_and_kmers.tsv)):

| Relative depth | Sites that pass both shares | Changed | Runs of 9 to 12 bases | Merfin keeps the alternative, of those it was asked about | Substitutions | Merfin keeps the alternative, of those it was asked about |
|---|---|---|---|---|---|---|
| Under 0.1 | 198 | no | 20 | 40.0% | 111 | 49.5% |
| 0.1 to 0.25 | 477 | no | 232 | 51.1% | 42 | 71.4% |
| 0.25 to 0.5 | 8,787 | yes, since the limit was lowered | 4,959 | 66.2% | 36 | 61.1% |
| 0.5 to 2 | 70,740 | yes | 56,089 | 82.3% | 135 | 90.9% |
| Over 2 | 26 | no | 6 | 3 of 3 | 11 | 27.3% |

- **A limit of 0.25 takes in 8,787 of the 9,462 sites.** The k-mers support two thirds of the runs of 9 to 12 bases among them, against 82% of the runs that the first run changed. Part of that difference may be the test: Merfin judges with fewer k-mers where depth is low.
- **The 675 sites under 0.25 stay as they are.** Among them, Merfin keeps the alternative at half of the runs of 9 to 12 bases that it was asked about (123 of 245).
- **The upper limit stays at 2.** 26 sites are above it.
- **The lower limit also let in long runs.** Of the 82 changes in runs of 20 bases or more, 71 have a depth between 0.25 and 0.5, and so have 2,312 of the 7,978 changes in runs of 14 to 19 bases. The k-mers cannot check runs of that length (*What this cannot show*, below).

### Where the changes are

![The 22 chromosomes, the decipiens-like ones on the left and the virginea-like ones on the right. Bars: length changes in runs of one base per Mbp, between about 50 and 100 everywhere, and none in the masked stretches. Marks below the bars: each substitution and each other insertion or deletion.](report_files/correction_chromosomes.png)

| Where | Changes |
|---|---|
| Chromosomes, outside the stretches that are not used | 78,617 |
| Chromosomes, in a stretch that is excluded from calling | 415 |
| Unplaced sequences of the haplotypes | 476 |
| Chloroplast | 10 |
| Mitochondrion | 9 |

- **The changes are spread evenly.** The chromosomes of the *decipiens*-like haplotype have 72.6 changes per Mbp that is not N, and those of the *virginea*-like haplotype 77.7. The lowest chromosome has 69.4 and the highest 83.9.
- **Along the chromosomes too.** A window of 1 Mbp has a median of 75 changes. 5% of the windows have fewer than 52, and 95% have at most 98. The most is 126. Of the 1,050 full windows, 8 have no change, and 7 of those are masked or excluded for nine tenths of their length or more.
- **Per sequence:** [`report_files/correction_by_sequence.tsv`](report_files/correction_by_sequence.tsv), with the length of every sequence before and after. Per window: [`report_files/correction_windows.tsv`](report_files/correction_windows.tsv). Positions in both are those of the old reference.

### What the branches show at the changes

The rule does not ask the branches. This is what that leaves in ([`report_files/correction_branches.tsv`](report_files/correction_branches.tsv)). A branch *agrees* if at least 90% of its reads show the alternative, *keeps the reference* if at least 90% show the reference, and is *mixed* in between. It is not judged with fewer than 8 reads.

| Kind | Changes | Every branch agrees | Every branch that is judged agrees | No branch keeps the reference, some are mixed | One branch keeps the reference | Two branches keep it |
|---|---|---|---|---|---|---|
| Substitution | 171 | 9 | 48 | 43 | 31 | 40 |
| Run of one base, haplotypes | 78,916 | 1,381 | 4,082 | 73,396 | 54 | 3 |
| Other insertion or deletion | 421 | 15 | 89 | 317 | 0 | 0 |
| Run of one base, organelles | 19 | 11 | 0 | 8 | 0 | 0 |

- **At 128 changes (0.16%) a branch keeps the reference.** No change has three or more such branches.
- **71 of them are substitutions, of 171.** The branches that keep the reference are K and Q (19 sites), L and R (14), K alone (10), Q, S, and S with T (7 each), T (4), L (2) and R (1) ([`report_files/correction_branches_keep_reference.tsv`](report_files/correction_branches_keep_reference.tsv)). These are the groups of stems that the reference sided with in the measurement (*What the branches say*).
- **At these sites the reads show two alleles in the tree.** The old reference had the allele of one or two branches. The new one has the allele that the other branches show. Nothing is lost for the calling: in the third mapping, the one or two branches differ from the reference there, where before all the others did.
- **Most changed runs have a mixed branch.** A branch has about 15 reads at a site, and short reads lose a base in a long run often enough that few branches reach 90% for one length.

### The correction and mapping quality

The correction counts reads at any mapping quality. The central setting of the measurement asked for mapping quality 30 or more. Both pileups cover the whole genome ([`report_files/correction_and_central_setting.tsv`](report_files/correction_and_central_setting.tsv)).

- **Of the 79,508 changes in the haplotypes, 78,154 pass both shares under the central setting too.** 853 are listed there with a share that does not pass, and 501 are not listed there.
- **The other way round, 79,627 sites pass both shares under the central setting.** 78,154 of them are changed. 627 are below the lower limit on depth, and 785 have less than 90% of the reads against the reference once reads of low mapping quality count. The other 61 fail another test.
- **So the cutoff on mapping quality moves under 2% of the changes.**
- **Why it is left out.** Where the reference is wrong, reads map less well, so a cutoff would take out reads at the very sites that the correction is for. The inverted repeat of the chloroplast has no read above mapping quality 0. And the share of 90% already keeps out the places where reads of two copies are mixed: the 785 sites above are left as they are.

### The organelles, corrected

- **19 changes: 10 in the chloroplast and 9 in the mitochondrion.** All make a run of A or T of 10 to 14 bases longer: 15 by one base, 3 by two and 1 by three. No base is replaced.
- **All 19 sites that pass both shares are changed.** None is below a quarter of the usual depth of its sequence.
- **The chloroplast has 160,203 bp** (13 more). The two changed sequences of the mitochondrion have 355,152 bp (6 more) and 79,432 bp (5 more).

### Checks of the new reference

All 11 checks pass ([`report_files/correction_checks.txt`](report_files/correction_checks.txt)).

- **The changes were made twice.** `bcftools consensus` wrote the new reference. [`scripts/correction_check.py`](scripts/correction_check.py) makes the changes again from the same list, in its own code. All 28 changed sequences come out the same, base for base.
- **Nothing else changed.** The other 92,033 sequences are the same in the old and the new reference, and the new one has the same 92,061 sequences in the same order.
- **The lengths fit.** Every changed sequence has its old length plus the bases inserted minus the bases deleted.
- **The chain file was tested with liftOver** (UCSC), a tool that had no part in making it. 1,231,318 positions of the old reference were moved: one in every 1,000 of each changed sequence, and every base in and beside a change. All 1,229,623 positions that are not deleted land where the list of changes says, and hold the old base there, or the alternative at the 171 substitutions. The 1,695 deleted bases are not moved.
- **The 12 runs of N** of the old reference, moved by liftOver, are the 12 runs of N of the new one.

### The k-mers, before and after

A check that does not go through the mapping: the 21-mers of the reads, looked up in the old and in the new haplotypes ([`report_files/correction_kmers.tsv`](report_files/correction_kmers.tsv)). A k-mer of the reference counts as found if the reads have it at least so many times. A *low run* is a row of consecutive k-mers that the reads have fewer than 50 times.

| A k-mer is found from | Quality value before | After | K-mers not found before | After | Low runs with a k-mer under that count, before | After |
|---|---|---|---|---|---|---|
| 1 read | 56.31 | 57.96 | 52,131 | 35,609 | 8,676 | 4,337 |
| 5 reads | 50.62 | 52.34 | 192,986 | 130,026 | 30,509 | 15,082 |
| 20 reads | 45.64 | 47.48 | 608,295 | 397,607 | 99,445 | 47,359 |
| 50 reads | 42.19 | 43.25 | 1,343,690 | 1,054,399 | 199,284 | 125,310 |

- **The new reference fits the k-mers of the reads better,** at every count. More than a third of all low runs are gone.
- **Most of what is left was not touched.** The quality value still does not see the long runs, and the correction left the short repeats and the sites of very low depth as they were.

Change by change, was there a low run over the change before, and is there one after ([`report_files/correction_kmers_changes.tsv`](report_files/correction_kmers_changes.tsv))?

| Kind | Changes in the haplotypes | Low run before, none after | None before, none after | Low run after too | Low run after only |
|---|---|---|---|---|---|
| Substitution | 171 | 135 | 28 | 8 | 0 |
| Run of one base, under 9 bases | 1,682 | 1,384 | 297 | 1 | 0 |
| Run of 9 to 12 bases | 61,031 | 46,951 | 14,068 | 12 | 0 |
| Run of 13 bases | 8,145 | 3,062 | 5,077 | 6 | 0 |
| Run of 14 to 19 bases | 7,976 | 307 | 7,664 | 4 | 1 |
| Run of 20 bases or more | 82 | 1 | 81 | 0 | 0 |
| Other insertion or deletion | 421 | 283 | 96 | 38 | 4 |
| All | 79,508 | 52,123 | 27,311 | 69 | 5 |

- **52,123 changes (66%) remove a low run.** The k-mers of the reads did not fit the old sequence there, and they fit the new one.
- **27,311 changes had no low run before or after.** The k-mers say nothing about them, for or against. Most are long runs, where a 21-mer has too few bases left for the sequence beside the run, as in the measurement.
- **74 changes have a low run over them after the correction.** They are listed in [`report_files/correction_kmers_low_after.tsv`](report_files/correction_kmers_low_after.tsv). At 19 of them the new sequence has a k-mer that no read has at all. 14 of those 19 are insertions or deletions outside runs, most of them an insertion of two bases, and at 11 the old sequence had no such k-mer.
- **Those 19 are changes that were half made.** Each lies within 15 bases of a second site at which at least half of the reads also do not show the reference, and which did not pass: at 11 of them a substitution at 62% to 88% on the very next base (column `site_not_changed_not_reference_pct` of the table named in the next point). The pileup wrote one difference as two sites. One passed and the other did not, so the new sequence is one that no read shows. They were made all the same, because the rule looks at one site at a time.
- **How many changes are of that sort.** 84 changes lie within 1 base of a site that was not changed although at least half of the reads do not show the reference there, and 200 within 20 bases ([`report_files/correction_beside_a_site_not_changed.tsv`](report_files/correction_beside_a_site_not_changed.tsv)). It is the insertions and deletions outside runs: 73 of the 421 within 1 base, against 5 of the 78,935 changes in runs. In 112 of the 200 the site beside is a substitution at less than 90%.
- **They are left as they are** (decided 15 December 2026). Even a change that is half made takes a difference between the reads and the reference away. The site beside it will show in the third mapping at a high share in every branch, and is judged when the calls are made.

### The chain file

[`report_files/correction_round2_to_round3.chain.gz`](report_files/correction_round2_to_round3.chain.gz) moves positions of the old reference to the new one. It is in the chain format of UCSC, written by `bcftools consensus`, and holds all 92,061 sequences, with those that did not change mapped onto themselves.

```bash
liftOver -minMatch=1 positions_round2.bed correction_round2_to_round3.chain positions_round3.bed not_moved.bed
```

- **liftOver is in its own environment** (`stage_01_genome/envs/liftover.yaml`, version 502), which Snakemake builds with `--sdm conda`.
- **A stretch that holds a deleted base is not moved whole** with `-minMatch=1`. Move its first and its last base and join them again.
- **The lists of stretches of the sections before this one are in positions of the old reference:** `masked_regions.bed`, `excluded_regions_final.bed` and every table before this section. The two lists are moved with the chain file in *The third mapping*, which also writes the mask.

### What this cannot show (correction)

- **Whether a change is right.** A change is a site at which the reads pass a rule. The k-mers support two thirds of the changes, speak against 19, and say nothing about the rest.
- **Half-made changes.** 200 changes lie within 20 bases of a site at which at least half of the reads also do not show the reference and which was left. A sixth of the insertions and deletions outside runs are of that sort (73 of 421 within 1 base). The rule has no test for it, by decision (*The k-mers, before and after*).
- **The long runs.** 8,060 changes are in runs of 14 bases or more, where the k-mers cannot check them. 643 of the 7,978 changes in runs of 14 to 19 bases make the run shorter, and 79 of the 82 in runs of 20 bases or more do. Short reads lose bases in a run, more of them the longer the run, and from about 20 bases most of their disagreements with the reference are towards a shorter run (*Runs of one base*). So a change that makes a long run shorter goes the way of the reads' own error. The reads do cross these runs, and at each of these sites 90% or more of them do not show the reference, which the reads do at few long runs (at 31 of the 3,132 runs of 20 bases in the measurement). What is less sure is the new length: at least half of the reads agree on it, not all.
- **What a second round would add.** The reads were aligned to the old reference, with its runs too short. Sites that only show once the reads are aligned to the new one are not corrected here. The rule was applied to the third mapping to count them: 469 sites (*The rule of the correction, applied again*).
- **The sites of very low depth.** 675 sites that pass both shares were left because their depth is under a quarter of the usual depth. Whether the reference is wrong there is not known.
- **The short repeats.** 1,368 length changes in short repeats pass both shares and were left.
- **The sequence that the tree started from.** Where stems differ, the new reference has the allele of most sampled stems. That depends on which stems were sampled.
- **Structure.** Nothing longer than the aligner opens as a gap is changed.

## The third mapping

All libraries were mapped to the corrected reference (round 3). This is the mapping that the later stages use. This section moves the lists of stretches to its positions, repeats on it the checks of the first two mappings, writes the mask, and applies the rule of the correction to it once more. It closes the stage. Positions in this section are those of the corrected reference.

### Method (third mapping)

- **The mapping** (`mapping_corrected`). The rules of `mapping`, on the corrected reference: bwa-mem2, duplicates marked, one CRAM file per library (`results/stage_01_genome/map/round3/`).
- **The lists, moved** (`lists_corrected`). [`scripts/lift_lists.py`](scripts/lift_lists.py) writes the first and the last base of every stretch, UCSC liftOver moves them with the chain file of the correction, and the script joins them again. If the correction deleted that base, the next base inward is taken, for at most 10 bases (`correction.list_end_tries`). Every new position is worked out a second time from the list of changes, and the workflow stops if the two disagree. `bedtools nuc` then counts the N of every stretch before and after the move ([`scripts/lists_check.py`](scripts/lists_check.py)).
- **The checks** (`mapping_corrected_report`). [`scripts/mapping_library_stats.py`](scripts/mapping_library_stats.py) and [`scripts/mapping_depth_checks.py`](scripts/mapping_depth_checks.py), as on the first two mappings, with the moved lists. Tables without positions are set against those of the second mapping row by row ([`scripts/round_tables_diff.py`](scripts/round_tables_diff.py)). Tables of stretches are compared by the bases that they share, after the stretches of the second mapping have been moved ([`scripts/round_runs_overlap.py`](scripts/round_runs_overlap.py)): the windows of the two references do not start at the same bases, so rows cannot be matched by position.
- **The mask** (`mask`). [`scripts/mask_final.py`](scripts/mask_final.py) joins the moved lists and applies rules E4 to E6 to the third mapping.
- **The recount** (`correction_recount`). The pileup of the correction on the third mapping, with the same reads counted and the same options, and the rule of the correction applied to it by the same script. [`scripts/correction_recount.py`](scripts/correction_recount.py) sets the result against the list of changes. It changes nothing.

### The lists, moved

The correction made 28 sequences longer, so every stretch behind a change has new positions. The largest move is 8,382 bp, at the end of `vir_Chr08_RagTag`.

| List | Stretches | Bases before the move | After | Stretches that changed in length | Starts moved by |
|---|---|---|---|---|---|
| Masked | 16 | 7,132,368 | 7,132,368 | 0 | 0 to 7,473 bp |
| Excluded (rules E1 to E7, merged) | 123 | 14,714,641 | 14,715,342 | 65, by at most 75 bp | 0 to 8,198 bp |

- **No masked stretch changed in length.** A masked stretch is N, and N is never changed. In the corrected reference every base of the 16 stretches is N.
- **The excluded stretches are 701 bp longer,** by the bases that the correction inserted in them. They hold 13,423 N before and after.
- **No end had to step inward:** no first or last base of a stretch was deleted.
- **All 1,076 new positions agree** between liftOver and the list of changes. They are the two ends of every stretch of the six files that were moved, and of the copies that stay.

The moved lists are [`report_files/masked_regions_round3.tsv`](report_files/masked_regions_round3.tsv) and [`report_files/excluded_regions_final_round3.tsv`](report_files/excluded_regions_final_round3.tsv), each with a BED file. Both tables keep the positions before the move in the columns `start_round2` and `end_round2`. One row per stretch with both positions is in [`report_files/lists_round3_moved.tsv`](report_files/lists_round3_moved.tsv), and the checks in [`report_files/lists_round3_summary.txt`](report_files/lists_round3_summary.txt) and [`report_files/lists_round3_checks.txt`](report_files/lists_round3_checks.txt).

### What each library gave (third mapping)

- **No read was lost.** In 48 of 48 libraries the CRAM file holds exactly the reads that stage 0 wrote, 2,059,361,538 in all.
- **Every library maps slightly better, and all 48 in the same direction** ([`report_files/mapping_round3_against_round2.txt`](report_files/mapping_round3_against_round2.txt)):

| Per library | Second mapping, median | Third mapping, median | Change, smallest to largest |
|---|---|---|---|
| Mismatches per 100 mapped bases | 0.319 | 0.312 | −0.0062 to −0.0070 |
| Reads below mapping quality 30, % of mapped reads | 9.28 | 9.25 | −0.024 to −0.029 |
| Reads at mapping quality 0, % of mapped reads | 6.08 | 6.08 | −0.005 to −0.007 |
| Supplementary alignments per 100 reads | 0.21 | 0.21 | −0.002 to −0.003 |
| Properly paired, % of reads | 99.07 | 99.07 | +0.001 to +0.003 |

- **The share of reads that map and the share of duplicates are as they were:** a median of 99.65% of a library's reads map, and 2.92% of the examined reads are duplicates. No library changed by more than 0.001 percentage points in either.
- **Depth is as it was.** The single-copy depth of the pool is 246.47× (246.45× in the second mapping), and 235.80× at mapping quality 30 or more. Per branch it has a median of 15.36×, from 11.78× (B) to 17.68× (N).

The tables are [`report_files/mapping_round3_libraries.tsv`](report_files/mapping_round3_libraries.tsv), [`report_files/mapping_round3_branches.tsv`](report_files/mapping_round3_branches.tsv) and [`report_files/mapping_round3_summary.txt`](report_files/mapping_round3_summary.txt).

### The depth checks, repeated

Every table of the checks has the same rows as in the second mapping ([`report_files/mapping_round3_depth_summary.txt`](report_files/mapping_round3_depth_summary.txt), [`report_files/mapping_round3_against_round2.txt`](report_files/mapping_round3_against_round2.txt)).

- **The copies that stay** (check 1). 15 of the 16 have a pooled relative depth below 1.3, as before. The median is 1.03, and 0.88 at mapping quality 30 or more. The exception is the copy for M03, at 1.40 (1.43 in the second mapping). The same five copies are below 0.7 at mapping quality 30 or more (those for M01, M04, M10, M11 and M13).
- **Runs of odd depth** (check 2). 36 runs, 3,871,110 bp. The second mapping had 37 runs, 3,944,009 bp after the move. 3,531,785 bp are in a run of the same class in both.
- **Seven runs of each mapping are not in the other.** All 14 have 30,000 to 50,000 bp, and the rule lists a run from 30,000 bp, which is three windows. The depth of the same bases is nearly the same in both mappings: at 12 of the 14 runs it differs by 0.06 of single-copy depth or less ([`report_files/mapping_round3_stretches_against_round2.txt`](report_files/mapping_round3_stretches_against_round2.txt)). What differs is where the windows start. The two largest differences (0.40 and 0.42) are at runs where depth changes several-fold from one window to the next, and a mean over whole windows is least exact there.
- **So whether a stretch of odd depth of about 30,000 bp is listed depends on where the windows fall.** Two stretches at about four and seven times the single-copy depth (`dec_Chr07_RagTag:30,420,000-30,450,000` and `dec_Chr09_RagTag:26,490,000-26,520,000`) are runs in the third mapping and were not in the first two. Their depth was the same in the second mapping (4.09 and 6.82).
- **Depth per sequence** (check 3). The pooled relative depth of the 22 chromosomes is 0.969 to 1.029.
- **Branches against each other** (check 4). 30 runs in 15 branches, 8,000,000 bp, on the same seven stretches. No run of either mapping has less than half of its bases in a run of the other.
- **Every leaf against its branch** (check 5). 46 of the 48 libraries agree with their branch at all seven stretches. Their largest difference has a median of 0.036, and the highest is 0.215 (MMNC). MMBC differs at 5 of the 7 stretches and MMEA at 3, as before (*Libraries that are watched*).

### The mask

The mask is the list of stretches in which no somatic mutation is called. It is one file, [`report_files/mask_round3.bed`](report_files/mask_round3.bed), in positions of the corrected reference, and no two of its rows overlap. [`report_files/mask_round3.tsv`](report_files/mask_round3.tsv) has one row per stretch and rule, with the reason in words.

**What it is made of:**

1. The 16 masked stretches, moved. They are N in the reference.
2. The excluded stretches of rules E1 to E7, moved. They are in the reference and are not used.
3. What rules E4 to E6 give on the third mapping. The three rules read a mapping: runs of odd depth measured on all libraries in use (E4), copies that stay without confident mapping (E5), and stretches where a branch differs from the others in depth (E6). They were applied to the first mapping (*What is added to the list of stretches that are not used*). The later stages use the third mapping, so the rules are applied to it once more, with the same numbers. Nothing is taken off the list (`correction.mask_rules_again` in `config.yaml`).

| | Stretches | Bases | Of the haplotypes' sequences |
|---|---|---|---|
| Masked | 16 | 7,132,368 | 0.67% |
| Excluded, as moved | 123 | 14,715,342 | 1.38% |
| Excluded, with what the third mapping adds | 124 | 14,854,629 | 1.39% |
| **The mask** (both lists, merged) | 135 | 21,971,814 | 2.05% |
| Outside the mask | | 1,048,226,624 | 97.95% |

The haplotypes' sequences have 1,070,198,438 bp in the corrected reference. 15,183 bp are on both lists.

**What the third mapping adds: 127,018 bp** ([`report_files/excluded_after_correction.tsv`](report_files/excluded_after_correction.tsv), [`report_files/mask_round3_summary.txt`](report_files/mask_round3_summary.txt)).

| Rule | Stretches that the rule gives on the third mapping | Bases | On neither list before |
|---|---|---|---|
| E4 | 36 | 3,871,110 | 119,888 bp in 11 stretches |
| E5 | 5 | 957,472 | 0 |
| E6 | 7 | 1,800,000 | 9,447 bp in 3 stretches |

- **Three runs are new as a whole,** 30,000 bp each: the two stretches of high depth named above (3.69 and 4.74 of single-copy depth as the rule measures them, and 0.93 and 0.94 at mapping quality 30 or more), and the first 30,000 bp of `dec_Chr11_RagTag`, where almost no reads map (0.08).
- **The rest are edges.** The other 37,018 bp are the first or last 898 to 6,597 bp of stretches that were already listed, because the windows start at other bases. 2,317 bp of them are added by E4 and by E6, so the two rows of the table sum to 129,335 bp.
- **A run that only the first or second mapping listed stays in the mask.**

### The rule of the correction, applied again

The reads of the third mapping were piled up as for the correction, and the same rule was applied to that pileup. Two questions: what do the reads show now at the places that were changed, and which sites would a second correction change? Nothing is changed here ([`report_files/correction_recount_summary.txt`](report_files/correction_recount_summary.txt)).

**At the changes.** The *place* of a change is the base before an inserted or deleted piece, or the substituted base. The pileup *lists* a place if at least 5 reads, and at least 2% of the reads, do not show the reference there ([`report_files/correction_recount.tsv`](report_files/correction_recount.tsv)).

| Kind | Changes | Not listed | Listed, under 10% of the reads do not show the reference | 10% to under 50% | 50% to under 90% | 90% or more |
|---|---|---|---|---|---|---|
| Substitution | 171 | 82 | 86 | 3 | 0 | 0 |
| Run of one base, under 9 bases | 1,682 | 1,559 | 44 | 78 | 1 | 0 |
| Run of 9 to 12 bases | 61,048 | 23,119 | 18,497 | 19,339 | 93 | 0 |
| Run of 13 bases | 8,145 | 547 | 1,359 | 6,210 | 29 | 0 |
| Run of 14 to 19 bases | 7,978 | 258 | 526 | 7,068 | 126 | 0 |
| Run of 20 bases or more | 82 | 3 | 1 | 70 | 8 | 0 |
| Other insertion or deletion | 421 | 371 | 4 | 44 | 2 | 0 |
| All | 79,527 | 25,939 | 20,517 | 32,812 | 259 | 0 |

The lengths of the runs are those in the old reference.

- **No change passes the rule again.** At no change do 90% or more of the reads disagree with the new sequence.
- **At 58% of the changes, under 10% of the reads disagree** (46,456: not listed, or listed under 10%).
- **At 41%, 10% to under 50% of the reads show another length,** and the share grows with the length of the run: a third of the changed runs of 9 to 12 bases are in that class, three quarters of those of 13, and nine tenths of those of 14 to 19. The measurement had found that short reads lose a base in a run at 3% of the reads for a run of 10 bases, 8% for 12 and 16% for 15 (*Runs of one base*).
- **At 259 changes (0.33%), half or more of the reads still show another length,** and fewer than 90%. 134 of them are in runs of 14 bases or more, among them 8 of the 82 changes in runs of 20 bases or more.
- **The organelles.** One substitution and nine length changes in runs are in the table of the third mapping, with at least half of the reads against the reference. None reaches 90%.

**What a second correction would change: 469 sites** ([`report_files/correction_recount_passing.tsv`](report_files/correction_recount_passing.tsv), [`report_files/correction_recount_funnel.tsv`](report_files/correction_recount_funnel.tsv)). The first correction changed 79,527.

| Kind | Sites that pass now | At most 20 bases from a change | Elsewhere |
|---|---|---|---|
| Substitution | 89 | 83 | 6 |
| Run of one base | 375 | 5 | 370 |
| Other insertion or deletion | 5 | 4 | 1 |

- **The 83 substitutions beside a change are the changes that were half made** (*The k-mers, before and after*): the pileup of the second mapping wrote one difference as two sites, and one of them passed. Now the other passes.
- **The 375 runs are close to the cutoff.** The median share of their reads that do not show the reference is 91.8%, and at 202 of them it is under 92%. 371 would make a run longer. 242 are in runs of 9 to 12 bases, 62 in runs of 13, and 65 in runs of 14 to 19. Their median depth is 0.60 of the usual depth.
- **All 469 are in the haplotypes.** No site of the organelles passes.
- **They are left as they are.** The stage ends with the third mapping, and a second correction would need a fourth. The 469 sites are in the table, for the calling to judge.

### What this cannot show (third mapping)

- **Stretches of odd depth shorter than about 30,000 bp.** Rule E4 lists a run from three windows of 10,000 bp, and whether a stretch of that length is listed depends on where the windows fall. The mask is a list of large stretches. Depth at each site is tested again when mutations are called (stage 2).
- **Whether a listed stretch is wrong in the reference or a copy in the tree.** The mask says where depth is odd, not why.
- **Whether a changed run now has its length in the tree.** At 41% of the changes, 10% to under 50% of the reads show another length. The recount cannot tell the reads' own loss of bases in a run from a reference that is still off by a base.

## Libraries that are watched

Two checks ask of every library whether its reads are those of the branch on its label. Three libraries are singled out by one of them. This table gives the evidence and the decision for each ([`report_files/libraries_watched.tsv`](report_files/libraries_watched.tsv)).

| Library | Label | Used | Depth where branches differ | Reads at sites private to a branch | Decision |
|---|---|---|---|---|---|
| MMBC | B | no | Differs from the two other leaves of B at 5 of the 7 stretches. Agrees with L at all 7 | 0 of 819 reads show the type of B. 861 of 862 show the type of L and R | One library was labelled ambiguously and was not included (13 December 2026) |
| MMEA | E | yes | Differs from the two other leaves of E at 3 of the 7 stretches, all on chromosome 2 | Not listed. 1,019 of 1,022 reads show the type of E (99.71%), and at most 0.21% the type of another group | It stays in branch E, and is watched when point mutations are called (13 December 2026) |
| MMGA | G | yes | Agrees with the two other leaves of G at all 7 stretches | 45 of 603 reads show the type of O (7.5%), and 62 of 628 the type of N and O (9.9%). 28 of 258 lack the type of G (10.9%), and 29 of 335 the type of G and P (8.7%). 0 of 612 show the type of N | It stays in branch G. It is a thing to look out for: where a result singles it out, or shows the type of branch O at a low share in branch G (15 December 2026) |

**The two checks.**

- **Depth where branches differ** is check 5 of the mapping, on the third mapping (*The depth checks, repeated*): the relative depth of a library at each of the seven stretches where branches differ in the number of copies, against the median of the leaves in use of its branch. A library differs at a stretch if the two are more than 0.25 apart.
- **Reads at sites private to a branch** (`library_check`, [`scripts/library_check.py`](scripts/library_check.py)). The site table of the disagreements (*What the branches say*) has the substitutions at which every branch shows only the reference or only the alternative. Those with the alternative in one branch or in two tell branches apart read by read. A *group* is that branch or pair of branches, and a read has the group's *type* if it shows the alternative. Groups with at least 50 such sites are used, with at most 150 sites each, evenly spaced through the table: 2,004 sites in 16 groups. Every library is piled up at them with `bcftools mpileup`, at mapping quality 30 and base quality 20 or more, in the second mapping, which the site table was made from. A library is *listed* for a group if at least 5 reads, and at least 5% of its reads at the group's sites, are not what its branch should show.

| Groups of one branch | A | B | D | E | G | H | J | N | O | P |
|---|---|---|---|---|---|---|---|---|---|---|
| Sites | 70 | 150 | 71 | 150 | 63 | 150 | 150 | 150 | 150 | 73 |

| Groups of two branches | A, D | G, P | K, Q | L, R | N, O | S, T |
|---|---|---|---|---|---|---|
| Sites | 150 | 77 | 150 | 150 | 150 | 150 |

**What the reads show** ([`report_files/library_check_summary.txt`](report_files/library_check_summary.txt), [`report_files/library_check_libraries.tsv`](report_files/library_check_libraries.tsv)):

- **46 of the 47 libraries in use show their own type and no other.** At the sites of the groups that are not their own, at most 0.66% of a library's reads show the alternative (median 0.22%). At the sites of their own groups, at most 1.57% do not show it (median 0.36%). Those reads are single reads, spread over the sites.
- **MMGA holds reads of branch O,** about a tenth of its reads. No other library in use is listed. The share for listing, 5%, lies between 1.57% and 7.5%.
- **MMBC has the reads of L or R,** as its depth has the copy numbers of L.
- **MMEA has the reads of E.** The private sites do not single it out. Its depth differs from the other two leaves of E at three stretches of chromosome 2 where branches differ in the number of copies.

**What this cannot show.**

- **K from Q, L from R, and S from T.** These branches have fewer than 50 private sites each, so they are in the check only as pairs. Reads of Q in a library of K would not show here.
- **Reads of the same branch.** A library that holds reads of another leaf of its own branch looks like any other.
- **A small share.** One read in a hundred from another branch is within what the other libraries show.

## BLAST databases

To name the other organism, and later the contigs that will be assembled from unmapped reads, the workflow keeps local copies of NCBI's ready-made BLAST databases. A search sent to NCBI's own servers (`blastn -remote`) was tried first: one 50 kb contig against `nt` gave no answer in 15 minutes.

| Database | What | Sequences | Bases | Date |
|---|---|---|---|---|
| `core_nt` | NCBI's core nucleotide database, a version of `nt` at about a quarter of its size | 131,880,465 | 1,089,667,566,791 | 17 October 2026 |
| `mito` | Mitochondrial reference genomes | 18,018 | 593,805,890 | 16 October 2026 |
| `ITS_RefSeq_Fungi` | ITS region of fungi, type and reference material | 20,216 | 12,018,054 | 21 October 2026 |
| `18S_fungal_sequences` | 18S rRNA genes of fungi, type and reference material | 3,905 | 5,182,299 | 22 October 2026 |
| `28S_fungal_sequences` | 28S rRNA genes of fungi, type and reference material | 12,796 | 12,263,768 | 22 October 2026 |
| `taxdb` | Names of organisms, which give each match its species | | | |

- **Fetched** by rule `blast_db` with `update_blastdb.pl --source aws --decompress --num_threads 8`, from the copy that NCBI keeps at Amazon (folder `2026-10-22-01-05-01`). NCBI's own server sent one file at a time at 2 to 10 MB per second. The Amazon copy came in 8 streams at about 90 MB per second.
- **Checked** by rule `blast_db_check` (`scripts/check_blast_db.py`), because `update_blastdb.pl` does not check what it fetches from a cloud copy, and `blastdbcmd -info` does not notice a file that was cut short (tested on a small database). Every one of the 882 files is present and has the size of the published file, and each database has the published numbers of sequences and bases. The result is in [`report_files/blast_databases.tsv`](report_files/blast_databases.tsv).
- **Size.** The folder takes 319 GB, nearly all of it `core_nt`. NCBI's description of `core_nt` gives 306 GB, which is not the sum of its files.
- **The three databases of fungal rRNA genes** were searched with the decoys (*What the decoys are*). The other-organism contigs here have no rRNA genes.

## What the stage hands on

Stage 1 is closed. This section lists what the later stages take from it, what was decided here, and what was left for stage 2.

**What the later stages read:**

| What | Where |
|---|---|
| The corrected reference: the two haplotypes with 16 stretches as N, the organelles, 14 contigs, PhiX and 92,020 decoys | `results/stage_01_genome/ref/round3/ref.fa` (not in the repository) |
| The third mapping, one CRAM file per library | `results/stage_01_genome/map/round3/` (not in the repository) |
| The mask: the stretches in which no somatic mutation is called | [`report_files/mask_round3.bed`](report_files/mask_round3.bed) |
| The libraries that are not used | `config/libraries_not_used.tsv` |
| The libraries that are watched, with the evidence | [`report_files/libraries_watched.tsv`](report_files/libraries_watched.tsv) |
| The chain file, for positions of the earlier references | [`report_files/correction_round2_to_round3.chain.gz`](report_files/correction_round2_to_round3.chain.gz) |

Every position in the sections before *The third mapping* is one of the earlier references. It is moved with the chain file before it is used with the third mapping (*The chain file*).

**Decided in this stage:**

1. **No somatic mutation is called in a stretch of the mask.** Stage 2 adds to the mask and takes nothing off it.
2. **47 libraries are used.** One library was labelled ambiguously and was not included (`config/libraries_not_used.tsv`). Branch B has two leaves and 11.8× of depth.
3. **MMEA and MMGA stay in their branches and are watched** (*Libraries that are watched*).
4. **Nothing is called on a decoy,** and the decoys stay in the reference. No human genome is added as a decoy (14 December 2026).
5. **Mutations are called from well-mapped reads only** (14 December 2026). A read counts if it and its mate map as a proper pair, and its mapping quality is not low. No read is taken out of the CRAM files. This leaves out the read pairs with one end on a decoy and the pairs of which the second read failed.
6. **The last read cycle is ignored when variants are called.** The reads are not trimmed.
7. **Whether the libraries are PCR-free stays open,** so no later step relies on the absence of polymerase errors.
8. **The rule of the correction** (15 December 2026): a site is changed if at least 90% of the reads do not show the reference, at least 50% agree on one alternative, and its depth is 0.25 to 2 times the usual depth. Length changes in short repeats are left. The branches are asked nothing. Which stems the assembly came from is not needed.
9. **It is one rule, for every kind of change and every sequence** (15 December 2026). Runs of one base have no rule of their own, the organelles are corrected by the same rule, and a change that makes a long run shorter is made like one that makes it longer. Nothing that passes is left out, and nothing that does not pass is changed. 79 of the 82 changes in runs of 20 bases or more, and 643 of the 7,978 in runs of 14 to 19 bases, make the run shorter.
10. **A change beside a site that was left is made like any other** (15 December 2026). 200 changes are of that sort.
11. **The reference is corrected once.** The stage ends with the third mapping. A second correction would change 469 sites, which are listed and left (*The rule of the correction, applied again*).
12. **The indel model of bcftools is the current one** (`--indels-cns`). The older model does not list the runs that the k-mers confirm.

**Left for stage 2,** with what this stage measured for each:

1. **The read filters for calling.** Mapping quality: cutoffs of 1, 20, 30 and 40 list nearly the same sites and keep 94.2%, 93.8%, 91.7% and 91.5% of the positions at normal depth, and a cutoff of 60 loses 12.6% of the reads with the alternative at the clean differences among branches. Clipping: reads without a clipped base keep 99.5% of those reads, and a cutoff of 10% lets in 27% more substitutions at a low share. Base quality: a cutoff of 30 in place of 20 costs 2.7% of those reads and removes a third of the substitutions at a low share (*The read filters and the sites*). All of this was measured on the second mapping. How hard to filter on clipping is decided from a plot of the severity of the filter against the data that it keeps, made on the third mapping (14 December 2026).
2. **From what length a run of one base is left out of calling.** Short reads lose a base in a run at a measured rate: 3% of the reads at a run of 10, 8% at 12, 16% at 15 (*Runs of one base*).
3. **The limits on depth at a site.** The mask holds runs of odd depth from 30,000 bp. Shorter stretches are not in it (*What this cannot show (third mapping)*).
4. **Repeats, and the positions where reads cannot be placed with confidence.** They were planned as the last parts of this stage and are now the first additions to the mask in stage 2.
5. **Whether branch B is kept,** decided when its calls are seen.
6. **Changes in the number of copies,** as their own analysis: a scan in 10 kb windows, and the groups of branches that they give against the groups that point mutations give.
7. **The 811 positions where clipped reads pile up** away from runs and repeats, 40 of them in some branches only (*Where clipped reads pile up*).
8. **The organelles,** as their own track of the calling, with their own limits on depth. The mitochondrion differs among branches at 16 sites (*The organelles*).
9. **The sites that the correction left:** 675 that pass both shares at under a quarter of the usual depth, 1,368 length changes in short repeats, and the sites beside a change. They are judged when the calls are made.
10. **The 1,809 differences between the duplicate contigs and what they repeat,** as a test set for the accuracy of the assembly.

**Open:** the depth test of the 62 near-identical pairs, and of the 274 stretches that a left-out duplicate repeats, was made on the probe only (three leaves of one branch). Whether it is repeated on all branches is not decided.

**Not followed up:** the species of the fungus, and what the decoys without a match are. Neither is needed for calling. The false copies on chromosomes 3 and 5, the two contigs that belong in their place, and the smaller cases have been passed on for the next version of the assembly. When the assembly changes, this stage is run again from the new files (next section).

## How to re-run with a new genome

The assembly will be improved, and this stage will then be run again from the new files. The workflow is built for that:

- **No rule or script names a sequence or a position.** Which contigs are left out, which stretches are masked and which are excluded all follow from rules applied to the files.
- **Every threshold is in `config.yaml`**, with a comment that says what it does.
- **Every decision is written to a table with its reason** (`duplicate_contigs.tsv`, `masked_regions.tsv`, `excluded_regions.tsv`, `excluded_after_mapping.tsv`, `excluded_after_decoys.tsv`, for the decoys `unmapped_contigs_neither.tsv.gz`, for the correction `correction_changes.vcf.gz`, with `correction_funnel.tsv` for the sites that were not changed, for the mask `mask_round3.tsv`, and for the libraries `libraries_watched.tsv`).
- **The rules are written out once, in words,** at the top of the script that applies them: `scripts/find_duplicates.py` for the duplicate contigs, `scripts/copies_candidates.py` and `scripts/decide_masks.py` for what is masked and what is excluded, `scripts/mapping_depth_checks.py` and `scripts/mapping_exclusions.py` for the checks of the mapping and what they add to the excluded stretches, `scripts/unmapped_contigs.py` for the decoys, `scripts/decoy_exclusions.py` for what the mapping with decoys adds to the excluded stretches, `scripts/correction_sites.py` for the correction, `scripts/mask_final.py` for the mask, `scripts/library_check.py` for the libraries that are listed.

**What the workflow expects of the genome files:**

- **Five FASTA files:** the two haplotypes, the chloroplast, the mitochondrion, and the contigs that were not assigned to a haplotype.
- **Chromosome names** match `unplaced.chromosome_pattern` (now `^Chr`), and a chromosome has the same name in both haplotype files. Every other sequence in a haplotype file is taken as an unplaced contig.
- **Gaps** are runs of N.
- **The part names `dec` and `vir` are fixed** in the rules and scripts of the `contigs`, `duplicates` and BLAST targets (`classify_unassigned.py`, `find_duplicates.py`, `unplaced_blast_summary.py`, `contig_blast_table.py`). The files behind the names can change. The names cannot, without editing those. The `copies` target reads the haplotype names from `reference.haplotypes`.

**Read first:** the first lines of the `Snakefile`, which list the parts in order, then `config.yaml`, then the first lines of `scripts/find_duplicates.py` and `scripts/decide_masks.py`.

**Steps:**

1. **Keep the old state.** Commit, and tag the commit (for example `genome-v1`), so that the old report and its tables can be found again. The new run overwrites the files of `report_files/`.
2. **Set the new files.** Put them in `raw_data/` under new names, and set them in `stage_01_genome/config.yaml` (`reference.parts` and `unassigned.fasta`) and in `stage_00_read_qc/config.yaml` (`genome`, and `genome_bp`, the summed length of the two haplotype files).
3. **Give the four references new names** (`reference.unmasked`, `reference.name`, `unmapped.decoy_reference` and `correction.reference`, now `round0`, `round1`, `round2` and `round3`), so that the old references and what was mapped to them are not overwritten. The results of the unmapped reads are kept in a folder named after `reference.name`, so they are not overwritten either.
4. **Move the results that depend on the genome out of the way:** the folders `contigs/`, `unplaced/`, `duplicates/` and `copies/` of `results/stage_01_genome/`. Keep `blastdb/` and `taxdump/`, which do not depend on the genome and take 319 GB.
5. **Run the targets in the order of *How to reproduce it*,** from `contigs` to `reference`, and look at each before starting the next. Then come `mapping` and `mapping_report`, and then the targets of the decoys, from `unmapped_reads` to `mapping_decoys_report`, with `unmapped_names` and `unmapped_left` last, and then the five targets that measure the new reference before it is corrected: `read_classes`, `pileups`, `disagreement_sites`, `organelles` and `kmers`. Read those measurements before going on: the rule of the correction was decided from the errors of this assembly, runs of one base that are too short, and a new assembly may have others. Then come `correction_pileups`, `correction` and `mapping_corrected`, and the five targets that close the stage, in this order: `lists_corrected`, `mapping_corrected_report`, `mask`, `correction_recount` and `library_check`. The decoys are assembled anew from the reads that do not map to the new reference: the old decoys are not carried over. Stage 0 comes first only for its `mash` target, which compares the reads with the assembly. Its trimmed reads do not depend on the genome.
6. **Check each step** (table below).
7. **Rewrite this report from the new report files.** Every number in it is in a file of `report_files/` that its section names. The sequence names and positions in the text describe the present assembly.

| After | Look at | What should hold |
|---|---|---|
| `contigs` | `unassigned_contigs_summary.txt` | No contig in the group `unclassified` |
| `duplicates` | `duplicate_contigs_summary.txt` | A clear distance between the least matched duplicate and the most matched contig that is kept, and the same list under the other settings tried |
| `unmasked` | `duplicates_in_reference_<name of the unmasked reference>.tsv` | Nearly all 21-mers of every left-out contig are in the reference built without it |
| `probe` | `results/stage_01_genome/qc/map/<name of the unmasked reference>/*.flagstat.txt` | Nearly all reads map |
| `copies` | `copies_summary.txt`, part 1 | Single-copy depth of 15× or more, and nearly all windows at a relative depth of 0.7 to 1.5 |
| | part 2 | The haplotypes differ far more than `pair_max_divergence_pct` |
| | parts 3 to 5, `masked_regions.tsv`, the close-ups | Read the reason of every masked stretch. There should be few |
| | parts 6 to 8, `copies_depth.png` | The excluded stretches are a small share of the genome, and no chromosome stands out |
| | part 9 | The masked stretches do not change with the thresholds |
| `reference` | The rule `mask_reference` | It stops with an error unless the masked reference has the same sequences and lengths, and has gained as many N as the masked stretches had other bases |
| | `masked_in_reference_<name of the mapping reference>.tsv` | Nearly all 21-mers of every masked stretch are still in the masked reference |
| `mapping` | `samtools quickcheck` on the CRAM files, and the MultiQC page | One CRAM file per library, none cut short |
| `mapping_report` | `mapping_summary.txt`, part 1 | Every CRAM file holds exactly the reads that stage 0 wrote |
| | `mapping_depth_summary.txt`, check 1, `mapping_stays.png` | The copies that stay are near 1, and nothing maps onto a masked stretch |
| | check 2 | The measured runs of odd depth are mostly those of the forecast |
| | check 5, `mapping_leaf_check.tsv` | Every library in use agrees with its branch. One that does not is looked at, and goes into `config/libraries_not_used.tsv` if it is not a leaf of that branch. `mapping_report` is then run again |
| | `excluded_after_mapping_summary.txt` | The mapping adds little to the excluded stretches |
| `unmapped_reads` | `unmapped_reads_summary.txt` | The counts agree with `samtools flagstat` in every library |
| `unmapped_describe` | `unmapped_contigs_<assembly>_summary.txt`, part 3 | Few or no contigs of the assembly `neither` copy the reference. If many do, look at why before going on |
| | part 4 | What the rule for decoys leaves out, and what other length cuts would give |
| `decoy_reference` | The rule `build_decoy_reference` | It stops with an error unless the reference with decoys begins with the mapping reference, byte for byte |
| `decoy_trial` | `results/stage_01_genome/qc/map/<reference with decoys>/compare_<mapping reference>/trial/` | Two libraries first: no read lost, and no read that had mapped perfectly is on a decoy |
| `mapping_decoys_report` | `decoys_mapping_summary.txt`, part 1 | Every library keeps its reads. Of the reads that moved from the reference to a decoy, none or nearly none had mapped perfectly or well |
| | parts 3 and 4 | Few windows lose depth, and those that do lose reads of low mapping quality |
| | `excluded_after_decoys_summary.txt` | Rule E7 adds little to the excluded stretches. If it adds much, the decoys draw reads from the plant: look at which decoys before going on |
| | `mapping_<reference with decoys>_against_<mapping reference>.txt` | Every check of the first mapping gives the same rows and the same verdicts |
| `unmapped_names` | `unmapped_contigs_<assembly>_names_summary.txt`, part 8 | No decoy has reads from every library, spread evenly, at the depth of the plant. One that does is sequence of the plant that the assembly lacks |
| | part 2 | Few decoys are of class `plant`, and their best matches are not eucalypts |
| | part 10 | The share of the reads on decoys that had mapped to the plant as a proper pair at mapping quality 30 or more. These are the reads that only a filter on clipping keeps out, for organisms without a decoy |
| `unmapped_left` | `unmapped_one_quality_summary.txt` | Nearly all reads that did not map while their mate did are of low quality. If many are of good quality, sequence of the plant may be missing from the assembly |
| | `unmapped_left_sample_summary.txt`, part 3 | No organism with a genome in the database holds a large share of the reads that are left. If one does, look at it before going on. No genome from a database is among the decoys: for human DNA that was decided on 14 December 2026 (*What still does not map*) |
| `read_classes` | `reads_filters_summary.txt` | The libraries behave alike, and mapping quality still falls in a few steps. The round numbers used for the cutoffs sit on the flat parts between the steps |
| `disagreement_sites` | `disagreements_summary.txt`, part 1 | The single-copy depth is what the data should give, and most positions have normal depth |
| | part 7, `disagreements_runs.png` | The share of the runs of 10 to 14 bases at which most reads show another length. This is the test of whether a new assembly still has its long runs too short |
| | part 6 | The sites where branches differ still fall into few patterns, and the patterns are the groups of branches of *Branches differ in the number of copies* |
| | `disagreements_along_summary.txt` | No chromosome and no window stands out |
| | `disagreements_spectrum_summary.txt`, parts 1 and 5 | Which groups of branches the reference sides with against the rest, and whether those sites are mostly T to C. A new assembly from other tissue changes this |
| `organelles` | `organelles_summary.txt`, part 1 | The deepest position is under `organelles.max_depth`. The positions without a read under the central setting are the inverted repeat of the chloroplast and the repeats of the mitochondrion |
| `kmers` | `kmers_summary.txt`, part 1, `kmers.png` | GenomeScope's count for a k-mer on one haplotype is at the first peak of the k-mers of the reads. Merfin's answers depend on it |
| | part 2 | The tally of positions and Merqury count the same k-mers as found (difference 0) |
| | part 6 | The length of run from which Merfin's answer no longer depends on the share of the reads: from there on the k-mers cannot tell |
| `correction` | The rule `cor_apply` | It stops with an error unless `bcftools consensus` reports every change of the list as made and none as left out |
| | `correction_checks.txt` | Every check passes. The workflow stops if one does not |
| | `correction_summary.txt`, part 2 | Which test of the rule leaves out how many sites. If the limits on depth leave out many, look at the usual depth in part 1 |
| | part 9, `correction_overlaps.tsv` | Few or no changes are left out because they touch another |
| | part 8, `correction_chromosomes.png` | No chromosome and no window stands out |
| | `correction_kmers.tsv` | The quality value is higher after the correction at every count, and the low runs are fewer |
| | `correction_kmers_low_after.tsv`, part 10 | Few changes after which the new sequence has a k-mer that no read has, and few beside a site that was left |
| `mapping_corrected` | `samtools quickcheck` on the CRAM files, and the MultiQC page | One CRAM file per library, none cut short |
| `lists_corrected` | The rules `lists_join` and `lists_check` | They stop with an error if an end of a stretch cannot be moved, if liftOver and the list of changes give different positions, or if a masked stretch is not N at every base of the corrected reference |
| | `lists_<corrected reference>_summary.txt` | No end, or nearly none, had to step inward because its base was deleted |
| `mapping_corrected_report` | `mapping_<corrected reference>_summary.txt`, part 1 | Every CRAM file holds exactly the reads that stage 0 wrote |
| | `mapping_<corrected reference>_against_<reference with decoys>.txt` | Every table has the same rows as before the correction, and each library changed a little, in the same direction: fewer mismatches, fewer reads of low mapping quality |
| | `mapping_<corrected reference>_stretches_against_<reference with decoys>.txt` | The runs that only one of the two mappings lists are short, and the depth of their bases is the same in both. A long run that is in one mapping only is a change in depth: look at it before going on |
| | `mapping_<corrected reference>_depth_summary.txt`, check 5 | Every library in use agrees with its branch, as after `mapping_report` |
| `mask` | `mask_<corrected reference>_summary.txt` | The rules add little to the moved lists, and most of it is the edges of stretches that were already listed |
| `correction_recount` | `correction_recount_summary.txt` | At nearly all changes the reads no longer disagree with the reference, and few sites pass the rule now. If many pass, a second correction is worth its fourth mapping |
| `library_check` | `library_check_summary.txt` | Every library in use shows the type of its own branch and of no other. A library that is listed is looked at, and the decision goes into `config/libraries_watched.tsv`, or into `config/libraries_not_used.tsv` if it is not a leaf of its branch |

**Settings that depend on the genome or on the data:**

| Setting | Now | Why | Change it if |
|---|---|---|---|
| `copies.pair_max_divergence_pct` | 0.5 | Far below the divergence between the haplotypes (part 2 of the summary), so a pair this alike is not two haplotypes | The haplotypes of the new assembly are much more alike |
| `copies.pair_min_bp` | 20,000 | Longer than a transposable element, whose copies can be near-identical and real | Part 9 of the summary shows that masked stretches depend on it |
| `copies.one_copy_below`, `copies.two_copies_from` | 1.3, 1.6 | One copy gives about 1 and two copies about 2. The values between are left unclear | The probe is shallow and depth is noisy |
| `probe.libraries` | The three leaves of branch A | Together about 17× on each haplotype | Any branch will do |
| `copies.piece_max_bp` | 5,000,000 | A stretch between gaps that is longer is trusted like a contig of its own | The new assembly has fewer and longer pieces |
| `unplaced.chromosome_pattern` | `^Chr` | The names of the chromosomes | They are named differently |
| `mapping_report.branch_low`, `mapping_report.branch_high` | 0.75, 1.25 | Far outside the noise between branches in 100 kb windows (standard deviation 0.026) | Depth per branch is much lower |
| `mapping_report.leaf_difference` | 0.25 | Between the largest difference of a leaf that agrees with its branch (0.21) and the smallest difference that counted against a leaf (0.27) | The leaves are shallower, or the stretches change |
| `mapping_report.stays_min_mapq30` | 0.7 | The same number as `copies.run_low`: a copy that stays with less confident depth than this is treated like a run of low depth | |
| `mapping_report.exclusion_rules` | E4, E5, E6 | The three rules that add to the excluded stretches after the mapping | A rule is to be switched off |
| `unmapped.decoy_set` | `neither` | The assembly of the pairs of which neither end mapped holds no plant sequence, and its decoys catch more reads | Part 3 of its summary shows copies of the reference |
| `unmapped.decoy_min_bp` | 500 | No contig copies the reference at any length, and short contigs catch a third more reads | The mapping with decoys shows well-mapped reads moving to decoys |
| `unmapped.stretch_threshold`, `unmapped.exclusion_rules` | 0.05, E7 | A stretch that lost this share of single-copy depth to the decoys is not used. It is six times the largest change among 99.98% of the windows (0.008) | Rule E7 is to be switched off, or depth is much lower and windows are noisier |
| `unmapped.trial_libraries` | MMEA, MMQB | The libraries with the fewest and the most unmapped reads | Take the two extremes of `unmapped_reads.tsv` |
| `unmapped.adapters` | Illumina TruSeq | The adapters of these libraries | The libraries were made with another kit |
| `disagreements.central` | Mapping quality 30, proper pair, at most 10% clipped, base quality 20 | A starting point for the measurement, not a decision | The read filters are decided: set it to them, so that the tables describe the reads that are used |
| `disagreements.max_depth` | 5,000 | Twenty times the single-copy depth of 230 reads | There are many more libraries |
| `disagreements.ladder_every` | 4 | Every setting but the central one is run on one chunk in four, which gave 3,112 clean differences among branches to count on | The genome is much smaller |
| `disagreements.branch_min_reads` | 8 | A branch has about 14 reads at a site | Depth per branch is much lower or higher |
| `disagreements.depth_low`, `disagreements.depth_high` | 0.5, 1.5 | What the tables call normal depth. Both are shown as cutoffs in `disagreements_depth.png` | The limits are decided |
| `organelles.max_depth` | 100,000 | Above the depth of the chloroplast: 60,405 reads at the median position and 80,129 at the deepest | The organelles are deeper: the first line of part 1 of `organelles_summary.txt` gives the deepest position |
| `kmers.low_count` | 50 | Under a quarter of the count of a k-mer on one haplotype (225), and below the lowest point of the k-mer counts between errors and the first peak (81) | Depth changes: set it against the new `kmers.png` |
| `kmers.merfin_min_share` | 10 | Merfin is asked about every site at which 10% or more of the reads do not show the reference | |
| `kmers.rules_compared`, `kmers.rules_run_lengths` | 50, 90, 95 and 99% of the reads for one alternative; 90% and 95% against the reference with 50% for one alternative; runs split at 9, 13, 14 and 20 bases | The cutoffs under discussion, and the lengths at which the answer of the k-mers changes. For the comparison only | Other rules are under discussion: add them |
| `correction.reads` | Proper pair, at most 10% clipped, any mapping quality, base quality 20 | Decided 15 December 2026. It must be a setting that `pileups` has measured | The decision changes. A cutoff on mapping quality moved under 2% of the changes here |
| `correction.min_not_reference_pct`, `correction.min_one_alternative_pct` | 90, 50 | Decided 15 December 2026, from the runs that are too short in this assembly: the reads that do not show the reference spread over two or three lengths | The new assembly has other errors: read `disagreements_runs.png` and `disagreements_two_shares.tsv` first |
| `correction.depth_low`, `correction.depth_high` | 0.25, 2 | Decided 15 December 2026. The depth of a run reads low (median 0.74 of the usual depth here), so a lower limit of 0.5 left out ordinary runs | The depth beside runs is different: part 11 of `correction_summary.txt`, and `correction_depth_and_kmers.tsv` for what the k-mers say below each limit in `correction.depth_lower_tried` |
| `correction.kinds` | Substitution, run of one base, other insertion or deletion | Length changes in short repeats are left out, because the k-mers do not support them | The k-mers support them in the new assembly (`kmers_sites.tsv`) |
| `correction.organelle_piece_bp` | 10,000 | The organelles are piled up in pieces, because one process at up to 100,000 reads per position takes hours | |
| `correction.chain_test_every_bp` | 1,000 | One test position in every 1,000 of each changed sequence, and every base in and beside a change: 1.2 million positions | |
| `correction.kmer_counts`, `correction.near_bp` | 1, 5, 20 and 50 reads; 1 and 20 bases | For the tables of the k-mers before and after, and of the changes beside a site that was left. They change no sequence | |
| `correction.list_end_tries` | 10 | An end of a stretch whose base the correction deleted steps inward by at most this many bases. No end had to step here | |
| `correction.mask_rules_again` | E4, E5, E6 | The rules that read a mapping are applied once more to the mapping that the later stages use. Nothing is taken off the list | A rule is to be switched off. An empty list leaves the mask as the lists that were moved |
| `correction.runs_shared_share` | 0.5 | A run of one mapping is listed if less than half of its bases are in a run of the other | |
| `correction.recount_run_classes`, `correction.recount_beside_bp` | 9, 13, 14 and 20 bases; 20 bases | The classes of run length of the k-mer check, and the distance within which a site that passes now counts as beside a change. For the tables of the recount only | |
| `library_check.max_branches`, `library_check.min_sites`, `library_check.max_sites` | 2, 50, 150 | Sites with the alternative in one or two branches; a group is used from 50 sites, with at most 150 of them. That gave 2,004 sites in 16 groups | There are more branches, or far fewer sites at which branches differ cleanly |
| `library_check.flag_min_reads`, `library_check.flag_min_share` | 5, 0.05 | A library is listed from 5% of reads that are not what its branch should show. Here the libraries have at most 1.6%, and the one that stands out 7.5% to 10.9% | The shares of the libraries are spread differently: `library_check_summary.txt` gives them |
| `unmapped.second_search_min_len` | 5,000 | The slower search is run on the windows without a match of contigs of this length or more only: 6.1 of 72.6 Mbp | There are far fewer decoys, and all of them can be searched |

**Cautions for the mapping.**

- **The decoys depend on the data, not only on the genome.** Which DNA is not the plant's depends on the leaves that were sequenced, so numbers of this report such as 92,020 decoys will change with a new genome only as far as the unmapped reads change.
- **A change to what the masks depend on maps everything again.** Snakemake repeats a job when its script or its command has changed. `scripts/copies_lib.py`, `scripts/decide_masks.py` and the rules that map the probe lead to the masked stretches, so a change to any of them rebuilds the mapping reference and maps all libraries again, twice (5.5 and 6 hours). The same holds for `scripts/unmapped_contigs.py` and the rules before it, which lead to the decoys: a change there maps all libraries again to the reference with decoys. That is why the rules E4 to E6, and everything that only describes the decoys, are in scripts of their own. Run `snakemake -n` before any real run and read what it plans.
- **A changed setting does not always run a rule again.** Snakemake runs a rule again when its command, its parameters or its inputs have changed. The numbers of the rule of the correction are parameters of `cor_sites`, so a change to one of them makes the corrected reference again. Most other numbers of `config.yaml` are written straight into the command of their rule, and a change to one of those is not noticed: run that rule again with `--forcerun`.
- **A change to what the correction depends on maps everything a third time.** `scripts/correction_pileup.sh`, `scripts/correction_sites.py`, `scripts/correction_overlaps.py`, the rules from `cor_pileup` to `cor_apply` and the settings of `correction` that the rule uses lead to the corrected reference. The tables, the checks and the figures are in scripts of their own (`correction_check.py`, `correction_kmers.py`, `correction_report.py`), which can be changed freely.
- **The libraries that are not used do not follow from the genome.** `config/libraries_not_used.tsv` stays as it is, and so does `config/libraries_watched.tsv`, which holds the decisions on the libraries that a check singles out. The library that is not used is mapped all the same, so that the checks that show why it is left out can be repeated.
- **The five targets that close the stage change neither a reference nor a mapping.** Their scripts and rules can be changed freely. `correction_recount` uses the rules and scripts of `correction_pileups` and `correction` as they are, on the third mapping.
- **Mismatches per read cycle** need `samtools stats --ref-seq`, which the `mapping` target does not use. The `mapping_report` target runs it as a pass of its own. At a full re-run the two can be joined.

**What to expect.** If the new assembly has put right the places that are masked here, the `copies` target will mask little or nothing in them. That is the test of the repair. A stretch that is still masked or excluded is still held more often or less often than the tree has it.

## Files in this folder

| File | What |
|---|---|
| `Snakefile`, `config.yaml` | The workflow and its settings. The first lines of the `Snakefile` list the parts in order. Every threshold is in `config.yaml` with a comment |
| `scripts/classify_unassigned.py` | Group of each unassigned contig, and the flanks used as controls. Its first lines describe the columns of the contig table |
| `scripts/unassigned_report.py` | Summary, tables and figure of the check |
| `scripts/find_duplicates.py` | The duplicate rule: which of the contigs outside the chromosomes repeat sequence the reference already has. Its first lines define the rule and describe the columns of its table |
| `scripts/copies_candidates.py` | The evidence from alignments alone: near-identical pairs, the pieces between gaps and whether each is a duplicate, and the divergence between the haplotypes. Its first lines define a pair and a piece |
| `scripts/decide_masks.py` | The rules M1, M2, E1, E2 and E3: what is masked and what is excluded. Its first lines state the problem, the words and the rules, and describe the columns of every table it writes |
| `scripts/copies_figures.py` | The figures of *Copy number* |
| `scripts/copies_lib.py` | Used by the three scripts above: reading alignments and depth, and sums over intervals |
| `scripts/mapping_library_stats.py` | What each library and each branch gave: the tables and the summary of *What each library gave*. Its first lines describe every column |
| `scripts/mapping_depth_checks.py` | The six depth checks of *Mapping all libraries*: the copies that stay, the runs of odd depth, depth per sequence, branches against each other, every leaf against its branch, and the stretches in small windows. Its first lines state each check |
| `scripts/mapping_exclusions.py` | The rules E4, E5 and E6: what the mapping adds to the stretches that are not used. Its first lines state the rules |
| `scripts/duplicate_origin.py` | Where the duplicates come from, and the read pairs in the wrong library. Its first lines give the reasoning |
| `scripts/mapping_figures.py` | The four figures of *Mapping all libraries* |
| `scripts/depth_lib.py` | Used by the mapping scripts: windows, single-copy depth and runs. It repeats two functions of `copies_lib.py`, so that a change here does not map everything again |
| `scripts/unmapped_reads_table.py` | The reads that did not map, per library, with the check against `samtools flagstat`, and where the mapped ends of the half-mapped pairs sit |
| `scripts/unmapped_contigs.py` | One row per contig assembled from the unmapped reads, the two tests for copies of the reference, and the rule for decoys. Its first lines state the rule and describe every column |
| `scripts/unmapped_contig_names.py` | What the contigs are: the class of each from its BLAST matches, its rRNA matches, and the class `adapter`; the reads of every library on each class; where the reads on the decoys were in round 1; the decoys tied to a place in the reference. Its first lines define the classes |
| `scripts/decoys_classes_figure.py` | The figure of *What the decoys are* |
| `scripts/blast_classes.py` | Used by the script above and the one below: the class of a BLAST match (plant, fungus, bacterium and so on) from BLAST's labels of the organism |
| `scripts/unmapped_left_sample.py` | The sample of reads that do not map in round 2: the class of each read's best match, per library, and the estimate for all such reads |
| `scripts/unmapped_one_quality.py` | The pairs with one end mapped: which end did not map, and the base quality of both |
| `scripts/round_moved_library.py` | For one library: the reads that are on a decoy in round 2, and where each was in round 1. Its first lines define perfect, good and poor |
| `scripts/round_compare.py` | The two rounds compared: reads per library, and depth in every window. Its first lines describe every column |
| `scripts/round_tables_diff.py` | Sets the tables of the same checks in the two rounds against each other, row by row |
| `scripts/decoy_exclusions.py` | The rule E7: what the mapping with decoys adds to the stretches that are not used. Its first lines state the rule |
| `scripts/decoys_figures.py` | The figure of *What the decoys changed* |
| `scripts/check_blast_db.py` | Compares the local BLAST databases with the published copy |
| `scripts/blast_summary.py` | Summary of the BLAST searches of the other-organism contigs |
| `scripts/unplaced_blast_summary.py` | Summary of the BLAST searches of the unplaced and of the unassigned contigs, per window and per contig. Its first lines describe the columns of its tables |
| `scripts/contig_blast_table.py` | Writes the table of all contigs outside the chromosomes shown in this report |
| `scripts/blast_tools.py` | Used by both summaries: reads BLAST's output and adds up the alignments of a contig per database sequence. Its first lines define the measures |
| `scripts/read_classes.awk` | One pass over the alignments of a library: every alignment put in a class by what a read filter could use, and every clipped end written down. Its first lines describe the classes |
| `scripts/read_filters.py` | The reads that every cutoff keeps: the tables, the summary and the two figures of *Which reads* |
| `scripts/clip_breaks.py` | The positions where clipped ends pile up, their share of the depth, and what the reference is there |
| `scripts/pileup_setting.sh` | One chunk of the reference under one setting of the read filters: `bcftools mpileup` with the reads of a branch as one sample. Its first lines describe the arguments and what bcftools does not count |
| `scripts/disagreement_sites.py` | The sites: kind, the two shares, what each branch says, depth, and the count at every cutoff and under every setting. Its first lines define every word used in *Where the reads disagree with the genome* |
| `scripts/disagreement_figures.py` | The six figures of the sites |
| `scripts/disagreement_depth.py` | The two limits on depth as cutoffs: the table, the summary and the figure of *The depth of a site* |
| `scripts/disagreement_along.py` | The sites in windows along every chromosome and per chromosome: the tables, the summary and the figure of *Where along the chromosomes* |
| `scripts/disagreement_spectrum.py` | Which base changes the substitution sites are, by class of site and by which branches show the alternative. Its first lines define the words |
| `scripts/organelle_sites.py` | The pileups of the organelles side by side: all read pairs and random shares of them, under two mapping quality cutoffs |
| `scripts/kmer_low_runs.awk` | The read count of the k-mer at every position of a haplotype, tallied, and the runs of k-mers with a low count |
| `scripts/kmer_candidates.py` | The sites that Merfin is asked about, as a VCF file |
| `scripts/kmer_checks.py` | The k-mers of the reads against the reference: quality values, low runs, and the sites of the pileup laid over both. Its first lines define the words |
| `scripts/correction_pileup.sh` | One chunk of the haplotypes or one piece of an organelle, piled up with the reads that the rule of the correction counts, with the depth of the base before every insertion or deletion |
| `scripts/correction_sites.py` | The rule of the correction: every site at which at least half of the reads do not show the reference, the tests in turn, and for each site the first test that it fails. Its first lines state the rule and define its words |
| `scripts/correction_overlaps.py` | Takes out the changes that touch the same bases of the reference as another change. Its first lines say when two changes touch |
| `scripts/correction_check.py` | The checks of the corrected reference and of the chain file: the changes made a second time, the sequences without a change, the lengths, and what liftOver does with the test positions |
| `scripts/correction_kmers.py` | The k-mers of the reads in the reference before and after: quality values, low runs, and for every change whether a low run lies over it |
| `scripts/correction_report.py` | The tables, the summary and the two figures of *The reference, corrected* |
| `scripts/lift_lists.py` | Moves lists of stretches to the corrected reference: writes the first and the last base of every stretch for liftOver, joins them again, and works out every new position a second time from the list of changes. Its first lines say why a stretch is moved by its ends |
| `scripts/lists_check.py` | The moved lists against the two references: the N of every stretch before and after, and that a masked stretch is N at every base |
| `scripts/round_runs_overlap.py` | Tables of stretches of two mappings, compared by the bases that they share, with the depth of the stretches that only one mapping has in both |
| `scripts/mask_final.py` | The mask: the moved lists, and rules E4 to E6 applied to the third mapping. Its first lines state the rules and describe the columns |
| `scripts/correction_recount.py` | The rule of the correction applied to the third mapping, set against the list of changes: what the reads show now at each change, and the sites that pass now |
| `scripts/library_check.py` | Every library at the sites that are private to a branch, and the table of the libraries that are watched. Its first lines define the words and say when a library is listed |
| `envs/kmers.yaml` | The software of the `kmers` target and of the k-mer check of the correction, which Snakemake installs on its own (`--sdm conda`) |
| `envs/liftover.yaml` | UCSC liftOver, for the test of the chain file. Installed the same way |
| `report_files/unassigned_contigs.tsv` | One row per contig: length, GC, group, whether it is in the reference (the same answer as the duplicate rule gives), the stretch of chromosome it copies and its differences from it, and the other measurements. `start` and `end` are as in a BED file: start counted from 0, end not included |
| `report_files/unassigned_contigs_summary.txt` | Every number quoted in *Left-out contigs* |
| `report_files/unassigned_read_screen.tsv` | One row per contig: share of 21-mers found and 21-mer depth in each library screened |
| `report_files/other_organism_by_library.tsv` | The other organism in each library screened |
| `report_files/unassigned_contigs.png` | The figure of *Left-out contigs* |
| `report_files/duplicate_contigs.tsv` | One row per contig outside the chromosomes: whether it is a duplicate, the sequence that matches most of it and where, how much is matched and at what identity, and for a contig aligned end to end its differences. `start` and `end` are as in a BED file |
| `report_files/duplicate_contigs_summary.txt` | Every number quoted in *Duplicate contigs*, with the result of step 1 under other settings |
| `report_files/duplicates_in_reference_round0.tsv` | One row per left-out contig: how many of its sampled 21-mers are in the unmasked reference, which was built without it, the least found first |
| `report_files/masked_regions.tsv` | One row per masked stretch: where, the rule, the copy that stays, how much the two differ, copies in the tree, and the reason in words. In all tables of *Copy number*, `start` and `end` are as in a BED file |
| `report_files/masked_regions.bed` | The masked bases. The mapping reference is made from this file |
| `report_files/excluded_regions.tsv` | One row per excluded stretch and rule, with the reason in words |
| `report_files/excluded_regions.bed` | The excluded bases as decided before the mapping, merged, without what is masked. `excluded_regions_final.bed` (below) is the list with what the two mappings added |
| `report_files/near_identical_pairs.tsv` | The 62 pairs: the two stretches, how much they differ, whether each touches a gap or a sequence end, depth, copies in the tree, and the decision |
| `report_files/pieces_between_gaps.tsv` | The 12 pieces: what matches each, whether it is a duplicate, depth, and the decision |
| `report_files/duplicate_contigs_depth.tsv` | The depth test of the 274 left-out duplicates: the stretch that each repeats, its depth, copies in the tree, and the decision |
| `report_files/depth_runs.tsv` | The 46 runs of odd depth |
| `report_files/copies_summary.txt` | Every number quoted in *Copy number*, the settings used, and what other thresholds would give |
| `report_files/copies_depth.png`, `report_files/copies_tests.png` | Depth along the chromosomes, and the two depth tests |
| `report_files/copies_closeup_1.png`, `report_files/copies_closeup_2.png`, `report_files/copies_closeups.txt` | A close-up of every place with 1 Mbp or more of masked sequence, and the list of what each shows |
| `report_files/reference_round0.tsv`, `report_files/reference_round1.tsv` | Sequences, bases and N in each part of the unmasked reference and of the mapping reference |
| `report_files/masked_in_reference_round1.tsv` | One row per masked stretch: how many of its sampled 21-mers are still in the mapping reference, the least found first |
| `report_files/mapping_libraries.tsv`, `report_files/mapping_branches.tsv` | One row per library (all 48, with a column `used`) and one row per branch (its libraries in use, summed): reads, mapping, duplicates, mismatches, insert size, depth, and the parts that are not haplotypes |
| `report_files/mapping_mismatches_by_cycle.tsv` | Mismatches per 100 mapped reads at every read cycle, one column per library |
| `report_files/mapping_summary.txt` | Every number quoted in *What each library gave* |
| `report_files/mapping_stays.tsv`, `report_files/mapping_stays_by_branch.tsv` | The copy that stays of each masked stretch: relative depth before and after masking, for all reads and at mapping quality 30 or more, pooled and per branch |
| `report_files/mapping_depth_runs.tsv`, `report_files/mapping_forecast_check.tsv` | The runs of odd depth measured on all libraries, and the forecast runs with what was measured there |
| `report_files/mapping_depth_by_sequence.tsv` | One row per sequence of the reference: relative depth, pooled and per branch |
| `report_files/mapping_branch_runs.tsv` | The runs where a branch differs from the others, with the values of its leaves |
| `report_files/mapping_leaves_at_branch_runs.tsv`, `report_files/mapping_leaf_check.tsv` | The seven stretches with every library's ratio, and one row per library: whether it agrees with its branch |
| `report_files/mapping_branch_stretches_windows.tsv` | The seven stretches and their flanks in 10 kb windows: relative depth of every branch |
| `report_files/mapping_depth_summary.txt` | Every number quoted in the five depth parts of *Mapping all libraries* |
| `report_files/excluded_after_mapping.tsv`, `report_files/excluded_after_mapping_summary.txt` | The stretches that rules E4 to E6 add, each with its reason, and the totals |
| `report_files/excluded_regions_round1.tsv`, `report_files/excluded_regions_round1.bed` | The excluded stretches after the first mapping, rules E1 to E6: one row per stretch and rule, and merged |
| `report_files/excluded_after_decoys.tsv`, `report_files/excluded_after_decoys_summary.txt` | The stretches that rule E7 adds after the mapping with decoys, each with its reason, and the totals |
| `report_files/excluded_regions_final.tsv`, `report_files/excluded_regions_final.bed` | All excluded stretches, rules E1 to E7: one row per stretch and rule, and merged. The later stages use the BED file |
| `report_files/duplicate_origin_libraries.tsv`, `report_files/duplicate_origin_runs.tsv`, `report_files/duplicate_origin_summary.txt` | Copies per library and where their clusters were, read pairs in the wrong library per run, and every number quoted in *Where the duplicates come from* |
| `report_files/mapping_libraries.png`, `report_files/mapping_stays.png`, `report_files/mapping_depth.png`, `report_files/mapping_branches.png` | The four figures of *Mapping all libraries* |
| `report_files/unmapped_reads.tsv`, `report_files/unmapped_mapped_ends.tsv`, `report_files/unmapped_reads_summary.txt` | The reads that did not map in round 1, per library; the mapped ends of the half-mapped pairs per part of the reference; and every number quoted in *The reads that did not map* |
| `report_files/unmapped_contigs_neither_summary.txt`, `report_files/unmapped_contigs_either_summary.txt` | Every number quoted in *Two assemblies* and *The decoys*, for each assembly, with what other length cuts would give |
| `report_files/unmapped_contigs_neither.tsv.gz` | One row per contig of the assembly that gives the decoys (92,160): length, GC, low complexity, rRNA genes, reads per kind, depth, libraries and branches with reads, the place its reads are tied to, the copy tests, and whether it is a decoy. The decoy `umr_<number>` is the contig `neither_<number>` |
| `report_files/unmapped_contigs_neither_adapter.tsv` | The adapter sequences found in the contigs: contig, adapter, strand and position |
| `report_files/unmapped_contigs_neither_names.tsv.gz` | One row per contig searched (92,160): its class, the windows matched by each search, group and organism of the best match, identity, organelle, adapter, rRNA match, the reads on it in round 2, and how many of them had mapped in round 1 |
| `report_files/unmapped_contigs_neither_names_by_library.tsv` | One row per library: its reads on the decoys of each class, and the same per million of its reads |
| `report_files/unmapped_contigs_neither_names_summary.txt` | Every number quoted in *What the decoys are* |
| `report_files/decoys_classes.png` | The figure of *What the decoys are* |
| `report_files/unmapped_left_sample.tsv`, `report_files/unmapped_left_sample_summary.txt` | The sample of reads that do not map in round 2, per library and kind: reads by the class of their best match; and every number quoted in *What still does not map* about the sample |
| `report_files/unmapped_one_quality.tsv`, `report_files/unmapped_one_quality_summary.txt` | The pairs with one end mapped, per library: how often the end that did not map is read 2, and base quality and GC of both ends; and the numbers quoted |
| `report_files/reference_round2.tsv` | Sequences, bases and N in each part of the reference with decoys |
| `report_files/decoys_libraries.tsv` | One row per library: reads and unmapped reads in both rounds, reads on decoys by where they were in round 1 and how they had mapped, split pairs, and depth of the chromosomes in both rounds |
| `report_files/decoys_changed_windows.tsv.gz`, `report_files/decoys_changed_stretches.tsv` | The windows whose pooled depth changed by 0.02 of single-copy depth or more, and the stretches that lost 0.05 or more |
| `report_files/decoys_mapping_summary.txt` | Every number quoted in *What the decoys changed* |
| `report_files/decoys_libraries.png` | The figure of *What the decoys changed* |
| `report_files/mapping_round2_libraries.tsv`, `report_files/mapping_round2_branches.tsv`, `report_files/mapping_round2_summary.txt`, `report_files/mapping_round2_depth_summary.txt` | The tables and summaries of *Mapping all libraries*, made again from round 2 |
| `report_files/mapping_round2_against_round1.txt` | Every check table of round 2 against the one of round 1: rows in both, and the largest change of every column |
| `report_files/blast_databases.tsv` | The BLAST databases: version, files, size, sequences and bases, published and found |
| `report_files/other_organism_blast.tsv` | The ten best database sequences for each other-organism contig in each search, with organism, class, order and family |
| `report_files/other_organism_blast_summary.txt` | Every number quoted in *Naming the other organism* |
| `report_files/unplaced_blast.tsv`, `report_files/unassigned_blast.tsv` | One row per contig: windows matched by each search, bases matched by plants and by other organisms, organelle and rRNA sequence, best matches, and for windows without a match the share of their 21-mers found in the chromosomes. The second file also has each contig's group |
| `report_files/unplaced_blast_windows.tsv`, `report_files/unassigned_blast_windows.tsv` | The same per 10 kb window, with the best match and the best match that is not a plant |
| `report_files/unplaced_blast_summary.txt`, `report_files/unassigned_blast_summary.txt` | Every number quoted in *Are the contigs outside the chromosomes plant?* |
| `report_files/contig_blast_table.md` | The table of all 288 contigs shown in that section |
| `report_files/reads_filters_summary.txt`, `report_files/reads_filters_libraries.tsv`, `report_files/reads_sequence_classes.tsv` | Every number quoted in *Which reads*; and the reads that pass each central filter, per library and per class of sequence |
| `report_files/reads_cutoffs.tsv.gz`, `report_files/reads_clipped.tsv` | The reads and bases kept at every value of every cutoff, pooled and per library; and the reads by clipped share, with what else is known about them |
| `report_files/reads_cutoffs.png`, `report_files/reads_clipped.png` | The two figures of *Which reads* |
| `report_files/clip_breaks_summary.txt`, `report_files/clip_breaks_histogram.tsv`, `report_files/clip_breaks.png` | Every number quoted in *Where clipped reads pile up*, the breaks by share of the depth and by what the reference is there, and the figure |
| `report_files/disagreements_summary.txt` | Every number quoted about the sites, in nine parts |
| `report_files/disagreements_by_share.tsv.gz`, `report_files/disagreements_cutoffs.tsv.gz` | Sites at every whole percent of share, per setting, kind and group; and sites at or above every cutoff from 50% to 100%, with and without the conditions on branches and depth |
| `report_files/disagreements_bands.tsv`, `report_files/disagreements_two_shares.tsv` | Sites per band of share by kind, what the branches say, depth and distance to the next site; and sites by both shares at once |
| `report_files/disagreements_runs.tsv` | One row per length of run of one base: runs in the chromosomes, sites, and sites by share and by direction of the change |
| `report_files/disagreements_branch_patterns.tsv` | The patterns of branches at the sites where the branches differ, with their counts |
| `report_files/disagreements_settings.tsv` | One row per setting of the read filters: its options, positions by depth, sites by share, and the reads at the clean differences among branches |
| `report_files/disagreements_depth.tsv`, `report_files/disagreements_depth_summary.txt` | Positions and sites of each class by relative depth, and every number quoted in *The depth of a site* |
| `report_files/kmers_summary.txt`, `report_files/kmers_qv.tsv`, `report_files/kmers_low_runs.tsv`, `report_files/kmers_sites.tsv`, `report_files/kmers_run_lengths.tsv`, `report_files/kmers_rules.tsv` | Every number quoted in *The k-mers of the reads*; the quality value per haplotype and chromosome at every threshold; the low runs by lowest count; the sites of the pileup by kind, share and length of run: in a low run, and what Merfin says; and the same for the sites that each rule for changing the reference would change |
| `report_files/kmers.png`, `report_files/kmers_genomescope.png` | The figure of *The k-mers of the reads*, and GenomeScope's fit to the k-mer counts of the reads |
| `report_files/disagreements_windows.tsv`, `report_files/disagreements_by_sequence.tsv`, `report_files/disagreements_along_summary.txt` | Sites of each class in windows of 1 Mbp and per chromosome, and every number quoted in *Where along the chromosomes* |
| `report_files/organelles_summary.txt`, `report_files/organelles_sites.tsv` | Every number quoted in *The organelles*; and every listed site of the chloroplast and the mitochondrion in every run (two settings, three shares of the read pairs), with the share of the alternative in each branch |
| `report_files/disagreements_spectrum_summary.txt`, `report_files/disagreements_spectrum.tsv`, `report_files/disagreements_spectrum_patterns.tsv` | The base changes of the substitution sites: the numbers quoted, every class of site by depth and share, and the clean differences by which branches show the alternative |
| `report_files/disagreements_share.png`, `report_files/disagreements_cutoffs.png`, `report_files/disagreements_runs.png`, `report_files/disagreements_bands.png`, `report_files/disagreements_branches.png`, `report_files/disagreements_depth.png`, `report_files/disagreements_along.png`, `report_files/disagreements_read_filters.png` | The eight figures of the sites |
| `report_files/correction_changes.vcf.gz`, `report_files/correction_changes.vcf.gz.tbi` | Every change, in positions of the old reference: one record each, with the reads counted, the two shares, the depth, the kind, and the reads of every branch |
| `report_files/correction_round2_to_round3.chain.gz` | The chain file: moves positions of the old reference to the corrected one (*The chain file*) |
| `report_files/correction_summary.txt` | Every number quoted in *The reference, corrected*, in twelve parts |
| `report_files/correction_depth_of_sites.tsv` | The sites that pass the two shares and are of a kind that is changed, by relative depth in classes of 0.1: per kind, in and outside the stretches that are not used, and how many were changed |
| `report_files/correction_depth_and_kmers.tsv` | The same sites in classes of depth split at the limits of the rule and at the lower limits that were tried, per kind and length of run: how many were changed, how many Merfin was asked about, and at how many it keeps the alternative |
| `report_files/correction_funnel.tsv`, `report_files/correction_usual_depth.tsv`, `report_files/correction_overlaps.tsv` | Sites left after each test of the rule; the usual depth of the haplotypes and of each organelle sequence; and the changes left out because they touch another (none) |
| `report_files/correction_by_kind.tsv`, `report_files/correction_runs.tsv` | Changes by kind, with bases inserted and deleted; and changes in runs of one base by the length of the run and by how much it changes |
| `report_files/correction_by_sequence.tsv`, `report_files/correction_windows.tsv` | Changes per sequence, with its length before and after, and per window of 1 Mbp. Positions are those of the old reference |
| `report_files/correction_branches.tsv`, `report_files/correction_branches_keep_reference.tsv` | What the branches show at the changes, by kind; and the branches that keep the reference, with the number of changes at which they do |
| `report_files/correction_and_central_setting.tsv` | The sites of the correction set against the sites that pass the two shares under the central setting of the measurement (mapping quality 30) |
| `report_files/correction_beside_a_site_not_changed.tsv` | One row per change that lies within 20 bases of a site that was not changed although at least half of the reads do not show the reference there: the distance, the kind of that site, its share, and the test it failed |
| `report_files/correction_checks.txt` | The 11 checks of the corrected reference and of the chain file, each with its result |
| `report_files/correction_kmers.tsv`, `report_files/correction_kmers_changes.tsv`, `report_files/correction_kmers_low_after.tsv` | The k-mers of the reads before and after: quality value, k-mers not found and low runs at each count; the changes by whether a low run lay over them before and after; and the 74 changes with a low run after |
| `report_files/correction_changes.png`, `report_files/correction_chromosomes.png` | The two figures of *The reference, corrected* |
| `report_files/reference_round3.tsv` | Sequences, bases and N in each part of the corrected reference |
| `report_files/masked_regions_round3.tsv`, `report_files/masked_regions_round3.bed`, `report_files/excluded_regions_final_round3.tsv`, `report_files/excluded_regions_final_round3.bed` | The masked and the excluded stretches (rules E1 to E7) in positions of the corrected reference. The tables keep the positions before the move in `start_round2` and `end_round2` |
| `report_files/lists_round3_moved.tsv`, `report_files/lists_round3_summary.txt`, `report_files/lists_round3_checks.txt` | One row per moved stretch with both positions; the totals per list; and the count of N before and after the move |
| `report_files/mapping_round3_libraries.tsv`, `report_files/mapping_round3_branches.tsv`, `report_files/mapping_round3_summary.txt`, `report_files/mapping_round3_depth_summary.txt` | The tables and summaries of *Mapping all libraries*, made again from the third mapping |
| `report_files/mapping_round3_stays.tsv`, `report_files/mapping_round3_depth_runs.tsv`, `report_files/mapping_round3_branch_runs.tsv`, `report_files/mapping_round3_leaf_check.tsv` | Four tables of the depth checks of the third mapping: the copies that stay, the runs of odd depth, the runs where a branch differs, and every library against its branch |
| `report_files/mapping_round3_against_round2.txt`, `report_files/mapping_round3_stretches_against_round2.txt` | Every check table of the third mapping against the one of the second, row by row; and the tables of stretches by the bases that they share, with the runs that only one mapping lists |
| `report_files/mask_round3.bed` | **The mask that the later stages read:** seq, start, end, the lists (masked, excluded or both) and the rules. Merged: no two rows overlap or touch |
| `report_files/mask_round3.tsv`, `report_files/mask_round3_summary.txt` | The mask with one row per stretch and rule, the reason in words, and the mapping that the row was decided on; and every number quoted in *The mask* |
| `report_files/excluded_after_correction.tsv` | The stretches that rules E4 to E6 give on the third mapping, with the bases of each that neither list held before |
| `report_files/correction_recount_summary.txt`, `report_files/correction_recount.tsv`, `report_files/correction_recount_passing.tsv` | Every number quoted in *The rule of the correction, applied again*; the changes by kind and by what the reads show now; and one row per site that passes the rule on the third mapping |
| `report_files/correction_recount_at_changes.tsv.gz`, `report_files/correction_recount_funnel.tsv`, `report_files/correction_recount_usual_depth.tsv` | One row per change with the two shares of the reads at its place in the third mapping; the sites left after each test of the rule; and the usual depth |
| `report_files/library_check_sites.tsv`, `report_files/library_check_groups.tsv`, `report_files/library_check_libraries.tsv`, `report_files/library_check_summary.txt` | The 2,004 sites with their group; the reads of every library at the sites of every group; one row per library; and every number quoted in *Libraries that are watched* |
| `report_files/libraries_watched.tsv` | The libraries that are not used or that a check singles out: the evidence of both checks, and the decision from `config/libraries_watched.tsv` |
