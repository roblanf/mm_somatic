# Meelup Mallee somatic mutation analysis: decisions and ideas

A running list for the somatic mutation analysis, starting with SNVs. Each entry has the date it was added. Only idea 3 has been run so far. The stage-by-stage outline of the analysis is in `README.md`. Each stage has its own folder with its workflow, and a report once the stage has been run: `stage_00_read_qc/` (read QC, with its report in `README.md`) and `stage_01_genome/` (mapping so far, not yet run).

## Decisions

- **Callable regions only (2026-12-11).** Ignore all low-complexity regions. Work only in callable, high-complexity regions where read mapping is as certain as possible. Replicate leaves do not protect against repeat and paralog artefacts, because those replicate perfectly, so a mask defined in advance has to do that job.
- **Strictly branch by branch (2026-12-11).** Genotyping starts from the genome and the three leaf libraries of one branch, with no reference to any other sample. The output for each branch is genotype probabilities at each site, keeping all the underlying information: allele counts, base qualities, mapping qualities and so on. This keeps the information from each branch independent. Branches are compared only afterwards, by comparing those genotype likelihoods in light of cell layers and somatic mutation.
- **Polish the genome first, with all libraries together (2026-12-12).** Step 1 maps all 48 libraries and corrects the genome where the short reads consistently disagree with it. This is the only step that pools samples. The corrected genome is for this analysis.
- **Genotype likelihoods without the genome (2026-12-12).** Likelihoods are computed from the mapped reads alone. The genome's base at a site is not an observation and not a prior, so nothing pushes a result towards what the genome says. Mapping is the one unavoidable way the genome still acts. This replaces "starts from the genome" in the decision above: the genome gives the coordinates and nothing else.
- **Combining branches comes later (2026-12-12).** Combining all the data would give more power, but each branch is analysed completely independently first. That first analysis is also the sanity check for anything that follows.
- **Substitutions first (2026-12-12).** Insertions and deletions later.
- **Error rates from the data (2026-12-12).** Each library's error rates are measured from its own reads above a base-quality cut, with a test of whether per-base quality scores add anything.
- **Other variant callers flag sites only (2026-12-12).** A caller that tests against the reference may mark candidate sites but never supplies the likelihood. Two will be tried alongside our own likelihood, because calls made by two unlike callers were confirmed far more often than calls made by one (Fan et al. 2016, doi:10.1186/s13059-016-1029-6).
- **Masks (2026-12-12).** Depth and mapping quality from the pooled mapping may shape the callable regions; pooled allele counts may not. Repeats are masked too: the assembly has no repeat annotation, so RepeatModeler and RepeatMasker are run here. The masks are settled only after the mapping has been looked at carefully.
- **Left-out contigs as decoys, except the copies (2026-12-12).** The contigs left out of the two haplotype files were to be added to the mapping reference, so that reads from them are not forced onto the chromosomes. When the 117 unassigned contigs arrived, 107 of them proved to be second copies of sequence already in the haplotype files. With those in the reference, reads from 8.96 Mbp of chromosome would have two equally good targets. So only the ten contigs that are not copies are added: an rDNA array, a telomere array and eight contigs of another organism (see `stage_01_genome/README.md`).
- **Foreign DNA goes to decoys (2026-12-12).** The Mash check found DNA in several libraries that is not in the assembly, some of it shared between leaves of one branch (see `stage_00_read_qc/README.md`). A foreign read that maps wrongly to a conserved gene would look like a mutation shared by the leaves of a branch. So after the first mapping round the unmapped reads are assembled, the contigs are identified, and they are added to the mapping reference as decoys. No read is classified and removed before mapping, because classifiers confuse plant and microbe in exactly the conserved sequence where the risk lies.
- **Light read QC (2026-12-12).** Adapter trimming and removal of very poor read pairs only, with Mash sketches of the raw reads as a check that every library is the same plant.
- **Organelles get their own track (2026-12-12).** The chloroplast and mitochondrion are followed separately at every stage. Their depth is very high (see idea 3), so depth limits are set explicitly in every tool and downsampling is tried before calling and polishing.
- **Tools (2026-12-12).** Standard tools, pinned in `environment.yml`. Where a tool's latest release will not install beside the others, it gets its own environment and is not held back at an older release (fastp, `stage_00_read_qc/envs/fastp.yaml`).
- **One step at a time (2026-12-12).** Each step is run, its results are looked at in detail, and the next starts only when we are happy with them. The Mash check of the raw reads comes first, before any mapping.
- **False copies are masked before mapping (2026-12-13).** Where the reference holds a stretch twice and read depth shows that the tree has it once, one copy is replaced by N in the mapping reference, so that the reads have one place to map. Coordinates do not change. Written rules decide which stretches and which copy (see `stage_01_genome/README.md`, *Copy number*).
- **Anything mildly suspect is excluded (2026-12-13).** The genome is large enough that there is no point in working with stretches we are even mildly suspicious of. Near-identical stretches that the tree really has twice, arrays of repeats and runs of odd depth stay in the reference, so that their reads have a place to map, but are not used for calling.
- **Good decoys for everything (2026-12-13).** The mapping reference should give every read a good place to map, also in sequence that will not be used for calling somatic mutations. Sequence is not taken out of the reference because it is suspect: it stays as a decoy and is left out of calling by a list. A mask removes only a second copy of sequence that stays.
- **Built to be run again on a new genome (2026-12-13).** The assembly will be improved, and the whole pipeline will then be run again from the new files. So no code names a sequence or a position, every decision is a written rule with its thresholds in a config file, and each stage report says how to run the stage again.
- **One library is not used (2026-12-13).** The raw files of one library are labelled `MMB`, with no letter for the leaf. It had been taken for leaf C of branch B (`MMBC`), because leaves A and B of that branch are present under their names and leaf C is not. That was a guess. Read depth after mapping is evidence against it: at the stretches where branches differ in the number of copies, this library has the deletion on chromosome 5 and the array sizes of branches L, R, S and T, and not those of the other two leaves of B. So one library was labelled ambiguously and is not included. It is listed in `config/libraries_not_used.tsv`, its files keep the name `MMBC`, and it is mapped and reported so that the check can be repeated. Branch B has two leaves. Branch B may be dropped later; that is decided when its results are seen.
- **`MMEA` stays in branch E (2026-12-13).** It differs from the other two leaves of E at three arrays of repeats and matches no other branch. Arrays may change size more easily than single-copy sequence, so this is weaker evidence than a deletion. It is kept, and watched when point mutations are called.
- **The mapping of all libraries adds to the excluded stretches (2026-12-13).** Three rules, applied after the mapping: every run of odd depth measured on all libraries (E4), every copy that stays of a masked stretch and still lacks confident mapping (E5), and every stretch where a branch differs from the others in depth (E6). Nothing is taken off the list of before, and the mapping reference does not change.
- **The last read cycle is ignored at calling (2026-12-13).** Cycle 151 has about nine times the mismatches of the cycles before it. The reads are not trimmed, so nothing is mapped again.
- **Changes in copy number are a track of their own (2026-12-13).** Large deletions and changes in the size of tandem repeats and arrays are shared by groups of branches, and the groups agree between stretches. Changes this rare are hard to argue against as markers of how the stems are related. A finer scan (10 kb windows) comes later, as its own analysis, and its groups are compared with those from point mutations.

The 48 libraries were ordered as PCR-free, to keep polymerase errors made before sequencing out of the data. Whether they are is a known uncertainty (below).

## Known uncertainties

- **PCR-free libraries, or one to two cycles of PCR (2026-12-13).** The libraries were ordered as PCR-free and most likely are. The duplicates in the first mapped libraries leave a doubt, so this stays open, and nothing in the analysis may rely on there being no polymerase errors made before sequencing.
  - Evidence: the three libraries of branch A (MMAA, MMAB, MMAC), a sample of one read pair in 16 on the nuclear sequences (3.8 M pairs). 3.1% of the pairs are a second copy of one strand of one molecule. Of these copies, 7% to 11% are in the library's other run. A copy that is in both runs existed before either run was loaded, and a library made without any copying step has none. Chance gives about 12 such pairs per library in the sample. There are 2,806 to 4,718.
  - Copies that existed before the runs were loaded are 0.45% to 0.70% of a library's pairs. A lightly amplified library of one to two billion fragments would give that at this depth.
  - The other copies, 2.5% to 2.6% of the pairs, were made within a run: they are in the same run as their partner, spread at random over both lanes and all tiles. Almost none are optical (0.4% of the copies). They say nothing about PCR.
  - What PCR would cost: a slightly higher error rate in single reads, and the wording of the methods. Duplicates are marked per library across both runs, whatever made them. Each branch has three separately made libraries, so a polymerase error cannot be shared between the leaves of a branch.
  - The same counts for all 48 libraries go into the stage 1 report (`stage_01_genome/scripts/duplicate_origin.py`).
  - Questions for the sequencing centre, noted and not yet asked:
    1. Which library kit was used, and how many PCR cycles, if any?
    2. Was the pool denatured once and that stock used for both runs of a pair (426 and 427; 429 and 435)?
    3. Was clustering done on the instrument, with one template tube feeding both lanes?
    4. Was PhiX added to run 429 but not to run 435? In run 429, 0.45% to 0.53% of the reads of these three libraries are PhiX. In run 435, 4 to 14 reads are.

## Ideas

1. **One pooled map-and-recall pass to check the reference (2026-12-11).**
   - Pool all 48 libraries (about 290× per haplotype), map once, and call against the reference.
   - Sites where every library disagrees with the reference are either consensus errors in the assembly or mutations on the lineage of the stem the assembly came from. At QV 58 to 60 the assembly should hold 1,000 to 2,000 consensus errors, the same order as the somatic differences expected between distant stems, so this class has to be dealt with explicitly.
   - The result is one corrected (or masked) reference used for every branch. No per-stem references: expected somatic divergence is about one SNV per megabase, far too little to affect read alignment.
   - This is the only step that pools samples. Everything after it is branch by branch.
   - The same pass may show which stem the assembly came from: at sites that mutated on that stem's lineage, its close relatives match the reference and every other branch carries the other allele. A filter that removes "variants present in most samples" would delete exactly these sites.
   - Check with a small experiment before building anything larger, for example on whichever branch turns out to differ most from the reference.

2. **Read cell layers from allele fractions (2026-12-11).**
   - With reads mapped to both haplotypes, each site is effectively haploid. Published work on potato, apricot and walnut suggests a mutation fixed in the inner layers (L2 and L3) should appear in about 0.8 of a leaf's reads on that haplotype, one fixed in the epidermis (L1) in about 0.2, and one fixed in all layers in all of them.
   - Look at these fractions in each of the three leaves and in the combined branch sample, as a multinomial, and estimate the layer shares from the data rather than assuming them.
   - Sites where every library carries a second allele at the same low fraction may be differences between the layers that are shared across the whole clone. Collapsed repeats are the main confounder; the long reads behind the assembly are an independent check.

3. **Compare three ways of mapping on one branch (2026-12-11).** Both haplotypes together, and each haplotype alone. Compare mapping quality, depth and callable fraction. Stretches that are identical between the haplotypes get mapping quality zero when both are present; measure how much of the genome that affects.

   **Result (2026-12-12).** Branch A (leaves MMAA, MMAB, MMAC, both runs, 70.6 M read pairs, untrimmed) mapped with bwa-mem2 2.3 to three references, each with the two organelle genomes added. Duplicates were marked per leaf library with samtools 1.24 and depth was measured with mosdepth 0.3.14. The script is `exploration/mapping_test/run_mapping_test.sh` (gitignored).

   | | Both haplotypes | *decipiens*-like only | *virginea*-like only |
   |---|---|---|---|
   | Reads mapped (%) | 98.9 | 97.8 | 97.6 |
   | Properly paired (%) | 98.3 | 90.1 | 89.5 |
   | Mismatches per aligned base (%) | 0.34 | 2.31 | 2.48 |
   | Insert size, mean ± SD (bp) | 353 ± 84 | 473 ± 944 | 477 ± 962 |
   | Supplementary alignments (millions) | 0.3 | 2.8 | 3.0 |
   | Mapped reads with mapping quality 0 (%) | 8.1 | 9.4 | 9.5 |
   | Mapped reads with mapping quality ≥ 30 (%) | 88.8 | 81.9 | 81.2 |
   | Mean chromosome depth, all reads (×) | 17.9 and 17.9 | 33.1 | 35.7 |
   | Mean chromosome depth, mapping quality ≥ 30 (×) | 16.2 and 16.3 | 27.9 | 29.7 |
   | Chromosome bases covered at mapping quality ≥ 1 (%) | 94.8 and 95.4 | 96.0 | 96.8 |
   | Chromosome bases with ≥ 10 reads at mapping quality ≥ 30 (%) | 86.5 and 87.6 | 91.2 | 92.7 |

   Where two values are given they are the *decipiens*-like and *virginea*-like chromosomes. Depth excludes duplicates.

   - Mapping to both haplotypes together is far cleaner: reads divide evenly between the haplotypes, the mismatch rate falls sevenfold to about the sequencing error rate, and almost all pairs are proper.
   - The cost is small. Uniquely mapped reads cover about 1.3 percentage points less of each chromosome set than in the single-haplotype mappings, which bounds what is lost to sequence shared by the two haplotypes.
   - About 5% of each chromosome set has no uniquely mapped reads under any of the three references.
   - The unplaced *virginea*-like contigs have depth 9.8× from all reads but 0.1× from uniquely mapped reads, so they are not callable. The unplaced *decipiens*-like contigs fall from 14.0× to 6.6×.
   - Organelle depth is about 4,100× (chloroplast) and 490× (mitochondrion).
   - Branch A is one of the deepest branches. The shallowest (P) has about three quarters as many reads.

4. **Keep counts per run as well as per leaf (2026-12-11).** Each leaf library was sequenced on two runs. A real mutation should appear in all three leaves and both runs, a library artefact in both runs of one leaf, and a sequencing artefact in one run only.
