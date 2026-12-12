# Meelup Mallee somatic mutation analysis: decisions and ideas

A running list for the somatic mutation analysis, starting with SNVs. Each entry has the date it was added. Only idea 3 has been run so far.

## Decisions

- **Callable regions only (2026-12-11).** Ignore all low-complexity regions. Work only in callable, high-complexity regions where read mapping is as certain as possible. Replicate leaves do not protect against repeat and paralog artefacts, because those replicate perfectly, so a mask defined in advance has to do that job.
- **Strictly branch by branch (2026-12-11).** Genotyping starts from the genome and the three leaf libraries of one branch, with no reference to any other sample. The output for each branch is genotype probabilities at each site, keeping all the underlying information: allele counts, base qualities, mapping qualities and so on. This keeps the information from each branch independent. Branches are compared only afterwards, by comparing those genotype likelihoods in light of cell layers and somatic mutation.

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
