# copyproof

*Proofreading genome assemblies with the sample's own short reads: copies that are missing,
doubled or unsupported, sequence on the wrong haplotype, and read sequence the assembly lacks.*

**Status: working prototype (0.1.1).** The tool runs end to end on a laptop and has been tested on
synthetic genomes, on the T2T-HG002 Q100 truth genome with and without planted errors, on other
HG002 assemblies scored against that truth, on the HPRC release-2 assembly of HG01943 and, with
every threshold fixed beforehand, on that of NA19240. 0.1.0 is frozen at the thresholds that
last test ran with ([docs/thresholds.md](docs/thresholds.md)). 0.1.1 makes the same calls and
adds a label, not yet tested on a new person, for missing alleles that part of the cells carry.
What was measured, and what was not, is in [NOTEBOOK.md](NOTEBOOK.md) and under
[experiments/](experiments/). What is left to do is listed under [What is open](#what-is-open).

| File | What it is |
|---|---|
| [GUIDE.md](GUIDE.md) | The original design: why, with which data, and how to tell whether it works |
| [NOTEBOOK.md](NOTEBOOK.md) | Running log of experiments and decisions, newest first |
| [UPDATE_2026-11-16.md](UPDATE_2026-11-16.md) | Progress update: what was built and measured, what changed since the review of 14 November, and suggested next steps |
| [docs/method.md](docs/method.md) | How each channel works, as built |
| [docs/outputs.md](docs/outputs.md) | Every output file and column |
| [docs/thresholds.md](docs/thresholds.md) | Every numeric threshold: its value, where it came from, what was checked |
| [experiments/](experiments/README.md) | One folder per experiment: question, commands, result tables. Its index says where every number above comes from |
| [resources.tsv](resources.tsv) | Public data the work uses |
| `engine/` | The k-mer engine (`cpk`, Rust) |
| `src/copyproof/` | The Python package: model, segmentation, calls, evidence cards |
| `scripts/` | Data fetching, error planting, scoring and experiment drivers (`scripts/dev/`: aids for re-classifying cached segments) |
| `tests/` | Engine tests against a naive reference; synthetic genomes with planted errors of each class |

## The idea

Assembly QC in current releases asks whether read coverage looks wrong. Some copies are real but
misplaced: scaffolded into the wrong haplotype, collapsed onto a twin copy, or duplicated at a
join. Their coverage is normal, so they pass.

copyproof asks different questions, of every sequence in a release:

- **Does each sequence occur as often in the assembly as the reads say it should?** (S1) Every
  k-mer of the assembly has a multiplicity in the whole release and a count in the reads. A
  collapsed copy raises the reads' count by one copy's worth; a false duplication lowers it.
- **Do the reads carry sequence that is nowhere in the assembly?** (S2) Solid read k-mers absent
  from the release are localised by the flanks of the reads that carry them: a missing allele, a
  missing junction, or missing sequence.
- **Is every stretch on its own parent's haplotype?** (S3) With both parents' reads, k-mers
  inherited from exactly one parent show phase switches and misplaced scaffold pieces.
- **Does any long read link each scaffold join?** (S4, optional) Reads around every run of N are
  fetched through the index of a read-to-assembly BAM, which can stay remote.

It reports issues with their evidence, says what it could not assess, and draws one evidence card
per issue.

## What it finds

Measured on public data; each line links to the record with commands and tables.

**Real assemblies of one person, scored by a truth genome**
([experiments/2026-11-13_hg002_assemblies](experiments/2026-11-13_hg002_assemblies/README.md)).
Thirteen HG002 assemblies, three of them earlier drafts of the truth genome, were run with HG002's
36x short reads and scored against the k-mers of T2T-HG002 Q100, without alignment.

![Thirteen HG002 assemblies scored against the truth genome](experiments/2026-11-13_hg002_assemblies/scoreboard.png)

- About 95% of high-confidence copy-number issues are confirmed by the truth genome: 1,199 of
  1,258 in twelve assemblies. The thirteenth holds 150 Mb of surplus sequence and adds 3,380 of
  3,390, which makes the sum 4,579 of 4,648 (99%).
- The share is about the same before and after the method stopped changing: 737 of 770
  (95.7%) in the six assemblies scored while its rules were still being revised, 462 of 488
  (94.7%) in the six run afterwards. All are assemblies of one person read with one set of
  reads, so this is not the held-out test.
- The ones not confirmed number 1 to 10 per assembly, whether the confirmed ones number 0 or
  3,380, so the count says more than the share. The three drafts, which have almost no errors
  left, get 3 unconfirmed issues each beside 4, 3 and 0 confirmed.
- Placed in the truth genome and sorted, the 69 unconfirmed issues are: 27 on Epstein-Barr virus
  or mitochondrial sequence, which a cell holds in other numbers than a genome lists; 24 on real
  differences from the truth genome that the scoring rule did not count; and 18 with only the
  reads behind them, 15 of those on acrocentric short arms. None lies on a known issue of the
  truth genome. Long reads hold the truth genome's count at the loci of 13 of the 18.
- Of the surplus copies of 5 kb and more that lie in assessable sequence, 73% to 79% are found; of
  the collapsed copies, 25% to 54%; under 5 kb, 9% to 18%.
- Strong missing-allele calls are true 96% of the time on HG002; one-sided missing sequence is
  not (46% when strong), and is reported accordingly. On HG002, 7% of the strong missing-allele
  calls have k-mers in neither parent's reads, and the truth genome holds 51 of those 71. In the
  HPRC releases of HG01943 and NA19240, 32% and 52% do, at read counts below one copy
  ([experiments/2026-11-14_missing_alleles_by_parent](experiments/2026-11-14_missing_alleles_by_parent/README.md)).
  The long reads those two releases were built from hold these alleles as well, beside the
  release's sequence: at 275 of 276 and 441 of 460 events a part of the long reads at one place
  hold the allele, as a change in part of the cells gives. By its own reads the release is not in
  error at those 716 events. At 2 of the 736, nearly all long reads hold the allele, which is what
  an error of the assembly gives
  ([experiments/2026-11-14_missing_alleles_long_reads](experiments/2026-11-14_missing_alleles_long_reads/README.md)).

**Errors planted in the truth genome**
([experiments/2026-11-13_planted_errors](experiments/2026-11-13_planted_errors/README.md)). 111
edits of known kind, size and place in Q100, read with real short reads.

| Planted | Found, from 5 kb | Found at 2 kb |
|---|---|---|
| False duplication (tandem, or an identical extra sequence) | 46 of 47 | 3 of 8 |
| Deleted stretch, as a collapse on the homologue | 25 of 28 | 0 of 8 |
| Deleted or overwritten haplotype stretch, as a missing haplotype | 34 of 40 | 5 of 8 |
| Inversion breakpoint | 0 of 32 as a missing junction; all 24 that have k-mers show as unread assembly k-mers | |

Of 656 issues on the planted genome, 13 are neither at an edit nor present on the unedited genome.

With long reads (real HiFi reads, fetched near the edits from a public alignment and aligned
again to the planted genome with minimap2) the false adjacencies are reported: `FALSE_JOIN` at 23
of the 24 inversion breakpoints and at 21 of 36 joins left by a deletion (16 of 20 from 10 kb, 5
of 8 at 5 kb, 0 of 8 at 2 kb), all of high confidence and none away from an edit. The 8 joins of
inversions closed with a run of N are `UNSUPPORTED_JOIN`, of low confidence. The calls rest on
the aligner's secondary records: without them the same audit finds 8 of the 24 breakpoints and 3
of the 36 deletion joins.

**The truth genome itself**
([experiments/2026-11-13_hg002_q100_false_flags](experiments/2026-11-13_hg002_q100_false_flags/README.md)).
With short reads alone: about 25 high-confidence issues per haplotype, and an issue within 5 kb of
0.11% of 20,237 duplication boundaries (the design's target was at most 2%). With long reads
added, 1,123 runs of assembly k-mers that no short read holds are sorted by whether long reads
hold them: they do for 957; of the 119 they do not hold, 115 lie on the list of known issues that
the truth genome's own curators publish. Where the reads can be compared with the assembly there
(110 of the 119), they hold a different length of sequence in 106: an insertion or deletion,
often in a homopolymer.

**The truth genome with its parents**
([experiments/2026-11-13_hg002_trio](experiments/2026-11-13_hg002_trio/README.md)). No scaffold
piece is called misplaced (0 of 18). Phase switches, all false here, number 24 (0.4 Mb); the
strongest are the immunoglobulin heavy-chain locus, where a parent's B-cell line has lost the
haplotype it passed on. Before two filters that this run led to, there were 143. Of 12 planted
haplotype swaps the hapmer channel finds 7, the parent-free missing-haplotype call 11.

**HG01943 in HPRC release 2, the case this was built for**
([experiments/2026-11-13_hg01943_trio](experiments/2026-11-13_hg01943_trio/README.md)). All five
defects of the locus are flagged with 2 off-target calls, where the published QC of that assembly
finds 0 to 2. Two of copyproof's rules were added after its first run scored 3 of 5, so this is
not an independent test of those two. Genome-wide it reports one scaffold piece on the wrong
haplotype (the known one). Seven more scaffold joins have a surplus copy beside them, but none
shows what marks the known four: sequence repeated beside another join of the same scaffold.

![A scaffold piece on the wrong haplotype](experiments/2026-11-13_hg01943_trio/card_misplaced_piece.png)

*An evidence card: the piece between two joins of a paternal scaffold carries only maternal
hapmers; to its right the reads hold one copy more than the release.*

**A second person, with every threshold fixed beforehand**
([experiments/2026-11-14_na19240_heldout](experiments/2026-11-14_na19240_heldout/README.md)).
NA19240 in HPRC release 2, run at the thresholds of the commit that produced the results above.
The scores, their denominators and the predictions were written down, committed and pushed before
the run. No truth genome exists for this person. Two other assemblies of her stand in for one, and
on HG002 that stand-in confirmed 62% to 85% of the issues where the truth confirmed 96%.

- All seven declared comparisons hold. Of 81 high-confidence copy-number issues, both other
  assemblies confirm 46 with the same number of copies (predicted from HG002: 74 of 119), the
  Verkko assembly alone 75, and neither 6.
- Of the surplus copies of 5 kb and more on which the two assemblies agree, 64 of 76 are found
  (predicted: 117 of 127). That is within what the test allows (p = 0.066), and a real drop of
  some points cannot be excluded.
- Errors planted in this release are found as in the truth genome, from 5 kb: 47 of 48 false
  duplications, 28 of 31 deletions as a collapse, 41 of 43 as a missing haplotype.
- Collapses could not be judged. Where the other assemblies hold more than the release and no
  collapse is called, the reads agree with the release at 10 of 12.
- On another assembly of the same person, phased without the parents, the hapmer audit calls 13
  high-confidence phase switches; trio-phased haplotypes confirm 7 and contradict none.

**Not yet measured.** The thresholds were adjusted on HG002 and HG01943
([docs/thresholds.md](docs/thresholds.md) says which, and what moving them does). Frozen, they
were tested on one more person, with reads of the same kind, an assembly of the same pipeline and
no truth genome. Whether a call is true has been measured on HG002 only. Only human assemblies at
30x to 36x of 150-bp reads were run.

## Install

Needs Rust (for the engine), Python 3.10 or newer, and `samtools` for BAM/CRAM inputs.

```bash
cd copyproof/engine && cargo build --release
```

```bash
cd copyproof && python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
```

```bash
cd copyproof && .venv/bin/python -m pytest
```

Three of the tests align simulated long reads and are skipped when `minimap2` or `samtools` is
not installed. On GitHub the same steps run for every pull request and every push to `main` that
changes `copyproof/` (`.github/workflows/copyproof.yml` at the repository root): the engine is
built and tested with `cargo`, then the Python tests run with both tools installed, so that none
is skipped.

## Run

A release is every FASTA shipped for the sample: both haplotypes and any unplaced, EBV or
mitochondrial sequence. Leaving a file out makes its sequence look collapsed elsewhere.

```bash
copyproof run --out HG01943.copyproof \
  --asm pat=HG01943_pat_hprc_r2_v1.0.1.fa.gz --asm mat=HG01943_mat_hprc_r2_v1.0.1.fa.gz \
  --reads HG01943.final.cram --reference GRCh38_full_analysis_set_plus_decoy_hla.fa \
  --parent mother=HG01942.final.cram --parent father=HG01941.final.cram \
  --threads 10
```

- `--asm LABEL=FASTA` gives each file a group label; `--group-regex LABEL=REGEX` assigns
  sequences by name instead (for one FASTA that holds both haplotypes).
- `--reads` takes FASTQ/FASTA (gzipped or not) or BAM/CRAM.
- `--parent NAME=READS` twice switches on the hapmer audit and labels missing k-mers by parent.
- `--long-read-bam URL` (long reads aligned to the release, indexed; it can stay remote) adds the
  join audit and lets long reads settle what short reads cannot: whether assembly sequence that
  no short read holds is real. The file must keep the aligner's secondary records (minimap2
  writes them unless told otherwise): the `FALSE_JOIN` call counts them.
- `--sample 8` halves memory (about 12 GB instead of 20 GB) at the cost of resolution.

Start with `issues.tsv`, `summary.json` and `cards/`. [docs/outputs.md](docs/outputs.md) explains
every file. A run draws cards for its best-scoring issues; for any other issue or region:

```bash
copyproof cards --run HG01943.copyproof --region "HG01943#1#CM089354.1:47300000-47900000"
```

## What it costs

Measured on a 10-core, 64 GB laptop (Apple M1 Max), k = 31, 1 in 4 k-mers tracked:

| Step | Input | Time | Peak memory |
|---|---|---|---|
| Count read k-mers | 107 Gb of 151-bp reads, two gzipped FASTQ files | 5 min | 20 GB |
| ... from a CRAM, through samtools | 30x | 30 min | 20 GB |
| Scan a diploid assembly | 6.0 Gb, one read set | 1.5 min | 17 GB |
| Window statistics | 6.0 million 1-kb windows, 6 processes | 1.2 min | about 12 GB |
| Copy number, with the lookup of other copies | | 1 to 4 min | |
| Missing sequence | one more pass over the reads | 5 to 15 min | |
| Long-read audit | about 2,000 remote region fetches | 10 to 20 min | |

No temporary files are written. A read set is counted once and its database (about 7 GB) serves
any assembly of the same sample; a scan writes a track of 10 to 13 GB. Stages are cached, so a
re-run after changing a threshold takes about 2 minutes.

These times need a disk that keeps up. A scan ends by writing its track in one stream, and the
other steps read it back. The portable USB drive used for this work takes writes at speed for a
while and then nearly stops for 10 to 20 minutes; on it the same scan took from 1.5 to over 20
minutes (NOTEBOOK entry o).

## What it cannot do

- It makes no copy-number statement where more than half of a window's k-mers occur more than
  8 times in the release (satellites, rDNA, large high-identity arrays), nor at extreme GC. These
  windows are listed in `cannot_assess.bed` (about 11% of a human genome).
- One copy more or fewer is a small step where the assembly already holds many: collapses in
  sequence held 4 to 8 times are mostly missed, and changes under 5 kb are mostly missed or of
  low confidence.
- Short reads fail on some sequence. A depth change that scales every k-mer class alike is filed
  under depth anomalies, not issues, and a real error inside such a stretch is missed. Stretches
  of 1 to 3 kb where one allele has no short reads at all look like a missing copy; without long
  reads they are low-confidence issues.
- An inversion or a false join leaves no missing k-mers when the other haplotype is right. Its
  unread assembly k-mers are reported only with long reads (`--long-read-bam`), and then from
  the secondary records of the alignment, because the reads that cross the join are placed on
  the other haplotype. On planted joins, deletions of 2 kb were missed (0 of 8), and an
  inversion closed with runs of N was reported like any unlinked scaffold gap.
- A junction whose far side is a high-copy repeat is detected weakly (reads are not recruited
  from high-copy sequence).
- One copy too many in the assembly and one copy too few in the reads' DNA are the same
  observation. Cell lines rearrange (immunoglobulin loci in B-cell lines, sub-clonal losses), so
  an issue becomes an error only when the assembly's own long reads agree.
- A change carried by a fraction of the cells has no class. The copy-number states are whole
  copies, or one factor for every k-mer. A loss in 60% of the cells lowers a haplotype's own
  k-mers to 0.4 of their depth and the shared ones to 0.7, which fits neither. By the
  classifier's rules such a stretch lands among the depth anomalies and is not reported. That
  is a reading of the rules, not a result: HG01103, the guide's second case and a sub-clonal
  loss, has not been run.
- Calls land on the copies that remain. When a duplicate is collapsed, the reads pile up on its
  twin; which haplotype lost the copy is decided by haplotype-specific k-mers when there are any,
  and an identical extra copy cannot be told from the copy it repeats.
- Without the parents there is no phase audit. With them, the audit is specific for whole
  scaffold pieces and weak for switches under 50 kb (the missing-haplotype call finds those
  without parents), and where the parents' samples are cell lines, a switch at an immunoglobulin
  locus says something about the parents' cells, not the assembly.
- On an assembly that was phased with the parents' k-mers, the phase audit reads the evidence
  the assembler used and is not an independent test of phasing. There it finds what went wrong
  after phasing, such as HG01943's piece, scaffolded into the wrong haplotype. Of the 121 HPRC
  release-2 samples with both parents sequenced, 120 were assembled in trio mode
  (`../data/sample_overlap.tsv`). The audit tests phasing itself only on an assembly phased
  another way whose parents are sequenced.

## What is open

Work stopped on 2026-11-16 for a review ([UPDATE_2026-11-16.md](UPDATE_2026-11-16.md)). Its first
two steps were taken on 2026-12-04: 0.1.0 is frozen, and 0.1.1 labels missing alleles that part
of the cells carry. What the two settled is listed last. Its third step, a pilot scan of
release-2 samples, was fixed beforehand on 2026-12-08, and part 1 of it, five samples, ran on
2026-12-21 and 2026-12-22
([experiments/2026-12-07_pilot_scan](experiments/2026-12-07_pilot_scan/README.md)). Nothing else on
this list has been started, and each item names the record that says more.

**To correct**

- The remark on what made the changes that part of the cells carry
  ([experiments/2026-11-14_missing_alleles_long_reads](experiments/2026-11-14_missing_alleles_long_reads/README.md),
  "What this does not show") names one published description of the T>G signature of B cells,
  with A or T before the T (Alexandrov et al. 2013). A later paper, found after the remark was
  written and not yet checked for that record, appears to describe the same signature from the
  other strand, as A>C at an A that follows A or T (Kasar et al. 2015, Nature Communications
  6:8866, https://pmc.ncbi.nlm.nih.gov/articles/PMC4686820/). Written from the T, that puts the A
  or T after it, where the excess lies in that record's table. Neither description settles it;
  comparing the events' 96 classes with the published profile of the signature would.
- The same record says that 13 of NA19240's 441 events rest on one or two long reads. No table
  in its folder holds that count; its `tables.py` should write one.

**To decide**

- Whether part 2 of the pilot scan runs: its seventeen drawn samples, from which alone the
  rates per haplotype can be estimated. With it: who makes the blind review of the long-read
  check, which part 1's record owes, and what is removed from the data drive first.
- What to make of the two declared comparisons that did not hold in part 1. Of the surplus
  copies of 5 kb and more that two other assemblies lack, copyproof found 172 of 248 on the three
  named samples where 117 of 127 was predicted; at most of the missed ones it holds a segment of
  its own that it keeps as an anomaly of depth. And the release's own long reads hold 351 of 421
  labelled alleles beside the release's sequence where 694 of 698 was predicted.
- How a list names an allele that a release lacks. Part 1's lists hold a row a place, 1,522 rows
  for 959 alleles, and a review of the method found faults in them that the record counts: rows
  at which most long reads hold the release's sequence, alleles with the pattern of a change in
  part of the cells (most of them on the one sample without parents), and rows that lie one base
  beside their base. The rows were made anew on 2026-12-24, an allele a row, into lists beside
  the first: 708 of the 959 alleles are listed, each once, 690 of them at the base that the long
  reads' alignment gives; 240 with the pattern are in a table of their own, and 11 are no longer
  listed.
  Open: whether the package itself should name an allele once and at its base; whether the
  pattern's bound of two reads is the right one, since 102 of the 240 have nearly all long reads
  for the allele; and what to make of the 573 listed alleles that long reads hold at two places.
- What to do with what part 1's lists hold beside HPRC's own calls. Of the 853 listed wrong bases
  at which a release is one base too long or too short, 557 lie at no call of any of seven runs
  of Flagger and NucFlag from HPRC's bucket, and 211 of the 285 best supported. Of the 396 listed
  alleles of that kind, with an allele a row, 373 lie at no call. The lists are examples and not a
  count, and no one has reviewed a place by eye.
- After the pilot scan: whether the label `part_of_cells` should take a release's own long reads
  into its rule, and whether its second term, a read count below one copy, should stay. The label
  rests on the parents' reads and the read count (below). In the samples it was made on, the long
  reads speak against it at 4 of 698 labelled events, and the second term only costs labels on two
  releases while it separates on HG002
  ([experiments/2026-12-04_part_of_cells_label](experiments/2026-12-04_part_of_cells_label/README.md)).
- On NA19240 the long-read audit lowered the confidence of surplus copies that another assembly
  confirms, at 3 of the 5 it looked at. The long reads there are the ones the release was built
  from. The counts are small, and nothing was changed.
- Three changes to the long-read audit that the planted joins suggest, none of them tried: take
  a read's sequence from its primary record; do not count an alignment as running through a run
  when it holds a long insertion or deletion there or has a mapping quality under 20; let the
  two unlinked joins of one inversion vouch for each other. Each needs the truth genome's count
  of false flags again. `--long-read-bam` is also not yet written into `run.json` (NOTEBOOK
  entry q). None of the three is in 0.1.0; the update leaves them for 0.2.

**Not run**

- A second person with a truth genome. Without one, whether a call on a new person is true
  stays unmeasured (NOTEBOOK entry s). The guide's rung 5 on its other three people (HG00733,
  HG02818, NA19036) ran in part 1 of the pilot scan, against other assemblies and not a truth.
- The guide's rung 6, the scan of whole releases. Part 1 of the pilot scan is five releases, none
  of them drawn at random.
- A test of the label `part_of_cells` on a person it was not made on. HG002, HG01943 and NA19240
  were all looked at before the rule was written. The pilot scan of the update's step 3 is its
  first test, so the rule has to be public before the pilot's first run (NOTEBOOK entry x).
- HG01103, the guide's second case, a loss in part of the cells. S6 of the guide was not built.
- For the missing alleles that part of the cells carry: HG002 with long reads, the weak
  placements, and changes of this kind that a release took in (NOTEBOOK entry u).
- The planted-join test on a Winnowmap alignment and with ONT reads, and a count of false flags
  for the minimap2 alignment on unedited sequence (NOTEBOOK entry q).
- Reads of a third kind at the two loci where long and short reads both fall short of the truth
  genome's count, and a score that also counts k-mers above multiplicity 8 (NOTEBOOK entry r).

**Settled on 2026-12-04, with the freeze of 0.1.0** (NOTEBOOK entry w)

- The two threshold values that are not the best on the data they were chosen on stay as
  shipped: `min_seg_class` 20, not 10, and `margin` 3, not 2. They are the values the held-out
  test ran with. On NA19240 the alternatives were no worse, which is no reason to switch. Every
  value of 0.1.0 is the one in commit `1465496` ([docs/thresholds.md](docs/thresholds.md);
  [experiments/2026-11-14_na19240_heldout](experiments/2026-11-14_na19240_heldout/README.md),
  "The two candidate values").
- A missing allele none of whose k-mers is in either parent's reads says so in its summary, and
  that this is not by itself an error of the release. The call is unchanged: class, confidence
  and counts are those of any other missing allele ([docs/outputs.md](docs/outputs.md), "A
  missing allele in neither parent's reads"). The rule followed with 0.1.1 (below).
- `scripts/eval_assemblies.py` stays as it was frozen for the held-out test. It scores the
  copy-number issues whose channel is exactly `S1`, and so leaves out those that the long-read
  audit has marked `S1+S4`. For a run with long reads the complete counts are given beside the
  script's. On NA19240 the script counts 76 high-confidence copy-number issues, 42 confirmed by
  both other assemblies and 70 by the Verkko assembly (`na19240_long_cn_scores.tsv`). With the
  38 issues marked `S1+S4` counted as well, these are 79, 44 and 72
  (`after_long_reads_score1.tsv`; both tables in
  [experiments/2026-11-14_na19240_heldout](experiments/2026-11-14_na19240_heldout/README.md)).
  For later runs `scripts/eval_assemblies_all_channels.py` writes the complete counts: it runs
  the frozen script's own code with the marked issues counted, into tables named
  `PREFIX.all_channels`. It is tested on a synthetic run and has not been run on NA19240's.
- A GitHub Actions workflow builds the engine and runs the tests for every pull request and
  every push to `main` that changes `copyproof/` ([Install](#install)).

**Settled on 2026-12-04, with the label of 0.1.1** (NOTEBOOK entry x)

- A missing allele is labelled `part_of_cells` when no k-mer of it is in either parent's reads
  and its read count is below the depth of one copy. The label is a column of `issues.tsv`.
  Class, role, confidence and score do not change, the labelled issues stay in the list and in
  its counts, and `summary.json` counts them once more by themselves
  ([docs/outputs.md](docs/outputs.md), "The label `part_of_cells`"). In six finished runs every
  issue of the channel is the call that 0.1.0 makes, 8,168 of 8,168.
- Decided against, each with its reason in [docs/thresholds.md](docs/thresholds.md) or NOTEBOOK
  entry x: counting an allele as in neither parent's reads when under half of its k-mers are in
  each, as the two records do; a read count below 0.8 of one copy; a class or a role in place of
  the column; and long reads as a third term. What a release's own long reads hold at a labelled
  allele is left to the adjudication of the pilot scan.
- What it marks in finished runs of the three people it was made on
  ([experiments/2026-12-04_part_of_cells_label](experiments/2026-12-04_part_of_cells_label/README.md)):
  on the HPRC releases of HG01943 and NA19240, 712 of the 736 events in neither parent's reads,
  and no placement in a parent's reads. Of the 712, the long reads hold the allele beside the
  release's sequence at 694, speak against the label at 4 and are too few at 14. Of the
  high-confidence `MISSING_ALLELE` issues, 535 of 1,085 and 884 of 1,258 carry the label. None of
  this is a test of the rule.
- The rule cannot label an allele of a sample without both parents' reads, a change in fewer
  cells than the channel places, a change that a release took in, or alleles that are reported
  together as a missing haplotype.

## Conventions

- Reads, alignments, k-mer databases and assemblies stay out of git; the repository `.gitignore`
  excludes them.
- Flagged loci are "issues" until adjudicated. Share them with the releasing consortia as issues.
- Licences follow the repository root: code under MIT, text under CC BY 4.0.
