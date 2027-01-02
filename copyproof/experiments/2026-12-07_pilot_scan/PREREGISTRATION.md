# Pilot scan of 20 HPRC release-2 samples: what is fixed before the first run

**Status.** Written on 2026-12-07 and committed on 2026-12-08, before any read, assembly or
quality-control file of a pilot sample was downloaded or opened. It takes effect with its push:
the driver does not run a pilot sample before that. `prereg.sha256` holds the checksum of every
file named here as it was committed, and GitHub's time for the push is added to it as soon as
GitHub's record shows it. What changes after the push is listed in section 7, with the time and
the reason.

This is step 3 of the review ([`../../UPDATE_2026-11-16.md`](../../UPDATE_2026-11-16.md)): a pilot
scan with rung 5 of the guide inside it. [`PLAN.md`](PLAN.md) holds the logistics: downloads, disk,
time, the driver, and the rehearsal that comes before the push.

**The code under test** is the tag `copyproof-0.1.1` (`FROZEN_TAG`; commit `425f397`), with every
default it carries ([`../../docs/thresholds.md`](../../docs/thresholds.md)). The driver refuses to
run when `src/`, `engine/` or one of the scripts whose rule an earlier record fixed differs from
the tag. Nothing under `src/` or `engine/` changes during the pilot. A fault there that blocks a
run stops the pilot; it is not repaired.

**What the pilot tests for the first time.**

- The thresholds of commit `1465496` on people other than HG002, HG01943 and NA19240.
- The label `part_of_cells` on people it was not made on. Its rule reached GitHub with commit
  `46849b6` at 2026-12-05T13:18:31Z.
- A run of 0.1.1 on real data. None exists: the label's record made the calls again from stored
  tables.

## 1. Samples

Twenty samples of HPRC release 2 (`samples.tsv`).

- **Three are named**, because they have HGSVC3 assemblies as well: HG00733, HG02818 and NA19036.
  HG00733 and HG02818 have both parents in the NYGC 30x set and trio-phased releases. NA19036 has
  no parents in the set, and its release was phased with Hi-C.
- **Seventeen are drawn at random** by `draw.py` from `../../../data/sample_overlap.tsv`: the 121
  release-2 samples with both parents in the NYGC 30x set, without HG01943 and NA19240, on which
  copyproof has been run, and without HG00733 and HG02818. That leaves 117. Each gets the SHA-256
  of `20261207:SAMPLE`; the 17 with the lowest numbers are drawn. The seed is the day the pilot was
  asked for and was fixed before the script first ran. `draw.tsv` lists all 117 in the order of
  the draw.

  Drawn, in that order: HG01175, HG01109, HG03704, HG01981, HG03834, HG02258, HG01884, HG01940,
  HG02622, HG00621, HG02145, HG00438, HG01978, HG03098, HG01993, HG00735, HG02015. All 17 releases
  are hifiasm assemblies phased with the parents; 12 samples are female and 5 male.
- **Reserves.** A sample that cannot be run for a reason that has nothing to do with its results
  (a file that is not public, or that does not match its published checksum after a second fetch)
  is replaced by the next in the order of the draw: HG04228, then HG00673. The record names every
  replacement. No sample is replaced for what a run shows.
- **Order.** The three named samples first, then the 17 in the order of the draw.
- **Two parts.** Part 1 is the first five samples of that order: HG00733, HG02818, NA19036,
  HG01175 and HG01109. Then the driver stops. Part 2, the other fifteen, runs on the maintainer's
  word. The results of part 1 are seen before part 2 runs. So everything in this document is fixed
  for both parts now, every number is given for part 1 when it ends and for all samples when
  part 2 ends, and neither replaces the other. A change made between the parts is listed in
  section 7 with what had been seen by then. If part 2 is not run, the record says so, and the
  pilot is the five samples.

## 2. What is run on each sample

`scripts/run_pilot.py` runs the stages below for one sample after the other
(`scripts/run_pilot.py DATA --dry-run` prints every command). `DATA` is the data root.

**Reads.** The NYGC 30x CRAM of the sample and, where they are in the set, of both parents, each
checked against its published MD5 and counted once with the command `copyproof run` uses:

    samtools fastq -@ 4 -F 0x900 --reference GRCh38_full_analysis_set_plus_decoy_hla.fa P.final.cram \
      | cpk count --out DATA/kmerdb/P.nygc --k 31 --sample 4 --threads 10 --genome-size 3.1g -

The count must hold as many reads as the NYGC index lists for the file.

Each read set is counted once, and every run of a sample reads that one count. Two counts of one
file are not the same k-mer for k-mer: when three read sets were counted again, 143 to 235 of some
680 million k-mers differed, by one in their count or by being kept in one database only, and no
issue changed (`PLAN.md`, "What the rehearsal found"). A sample whose reads have to be counted a
second time is named in the record.

**The scored run** (`short`). The release's two haplotype files, the sample's reads and both
parents' reads, no long reads:

    scripts/run_sample.py --out DATA/work/pilot/S/short \
      --asm pat=S_pat_hprc_r2_v1.0.1.fa.gz --asm mat=S_mat_hprc_r2_v1.0.1.fa.gz \
      --db sample=S.nygc.cpkdb --db mother=M.nygc.cpkdb --db father=F.nygc.cpkdb \
      --reads S.final.cram --reference GRCh38_full_analysis_set_plus_decoy_hla.fa --threads 10

This is the run of the held-out test: no long reads, because nothing that the thresholds were set
or tested on had any. Every count of section 3 is of this run unless it says otherwise.

- For HG00733 and HG02818 the exact k-mer counts of the two HGSVC3 assemblies ride along as two
  more read sets (`--db verkko=... --db hifiasm=...`), as in the held-out test: the scoring reads
  them, the calls do not.
- NA19036 has no parents' reads. Its run is `--asm hap1=... --asm hap2=... --db sample=...`: the
  copy-number and the missing-sequence channel, no phase audit and no label. The pipeline takes
  the second and third read set for the parents, so the two label sets cannot ride along; the
  release is scanned once more with them, for the scoring alone (`labelscan`).

**The run with the release's own long reads** (`long`). The same command with
`--long-read-bam ADDRESS --cards 150`, where `ADDRESS` is HPRC's alignment of the release's HiFi
reads to the release (`downloads.tsv`). It is read remotely, by region. Scan, windows and recruited
reads are those of the scored run. This run adds the join audit and what 0.1.1 lets long reads
settle; it is reported beside the scored run and scores nothing of section 3, except the two
classes that only it has.

In this run copyproof asks the alignment file about some 3,000 places with one request each, and
a place whose request fails is marked and not asked again. The issue list then depends on which
requests failed (`PLAN.md`, "What the rehearsal found"). So the driver asks those places again
(`complete_fetches.py`: the package's own function, with the k-mers the package asks about, up to
six times over 38 minutes) and runs the same command once more, which makes the issue list from
the completed table. No rule and no code of the package changes by this. The places asked again
are listed per sample (`fetches_asked_again.tsv`); a place that stays without an answer stops the
sample's stage.

**Adjudication** (`adjudicate.py`, section 4) and the cards the review may be drawn from
(`review.py`).

**Rung 5, on the three named samples only.**

- `scripts/eval_assemblies.py --run short --refs verkko hifiasm`, the frozen scorer; for the run
  with long reads also `scripts/eval_assemblies_all_channels.py`.
- Errors planted in the release with the design of rung 2 (`scripts/plant_errors.py`: seed
  20261113, the same kinds, sizes and number per cell, 3 Mb apart, on sequences of at least 12 Mb,
  outside HPRC's satellite annotation, outside HPRC's Flagger and NucFlag calls and outside what
  the scored run could not assess). The planted genome is run like the scored run and scored by
  `scripts/eval_planted.py` against it.
- For HG00733 and HG02818: the hapmer audit on the HGSVC3 Verkko assembly, with the release's two
  haplotypes as label sets, scored by `../2026-11-14_na19240_heldout/hapmers_against_hprc.py`.

The files of an HGSVC3 Verkko assembly that are counted and run are the seven kinds of the
held-out test: both haplotypes, unassigned and disconnected sequence, rDNA, and the EBV and
mitochondrial exemplars. The batch that holds the three named samples also ships every EBV and
mitochondrial contig and the sequences set aside as contaminants; these are not used.

## 3. What is declared

`predictions.tsv` holds every number below with its source; `predictions.py` reads them from the
committed tables of the earlier records. `tables.py pilot` sets the pilot's numbers beside them.

**The rule for "holds"** is the held-out test's: a count holds unless its share is below the
predicted one by a one-sided Fisher exact test at 5%. No correction is made for the number of
comparisons. A count without a denominator is "no count". Every comparison is reported with its
counts, whether it holds or not.

### 3.1 The frequent classes, per haplotype

*What is counted.* For each class, the high-confidence issues of the scored run that lie on the
sequences of one haplotype of the release, of any role. A sample's value is the mean of its two
haplotypes. `MISSING_ALLELE` is also counted with and without the issues labelled `part_of_cells`.
`UNSUPPORTED_JOIN` and `FALSE_JOIN` exist only with long reads and are counted in that run.

*The estimate.* From the 17 drawn samples, which are a random sample of the 117: the mean per
haplotype with a 95% interval (bootstrap over samples, 10,000 resamples, seed 20261207,
percentiles), the median, the lowest and the highest. The three named samples are listed beside
the estimate and are not part of it: they were chosen, and one of them is of another pipeline.
Part 1 holds two drawn samples. Their two values are given with their mean and without an
interval: an interval is given from five drawn samples up.

*What is expected.* Two releases have been run. The median of the drawn samples is expected
between half of the lower and twice the higher of their two values. This is an expectation made
from two people, not a test; a median outside it is reported as such.

| Class, high confidence | NA19240 | HG01943 | Expected median per haplotype |
|---|---|---|---|
| `MISSING_ALLELE` | 629 | 542.5 | 271 to 1,258 |
| ... labelled `part_of_cells` | 442 | 267.5 | 134 to 884 |
| ... without the labelled | 187 | 275 | 94 to 550 |
| `MISSING_HAPLOTYPE` | 38 | 22 | 11 to 76 |
| `EXPANSION` | 34 | 43.5 | 17 to 87 |
| `BASE_ERROR` | 38 | 21 | 10.5 to 76 |
| `COLLAPSE` | 6 | 18 | 3 to 36 |
| `PHASE_SWITCH` | 9 | 3.5 | 1.75 to 18 |
| `UNSUPPORTED_JOIN`, with long reads | 3.5 | 5.5 | 1.75 to 11 |
| `FALSE_JOIN`, with long reads | 1.5 | 2.5 | 0.75 to 5 |

(`predictions.tsv`, rows "per haplotype"; `rehearsal/per_haplotype.tsv`. Both releases as the
rehearsal ran them again, with 0.1.1 and without long reads. NA19240's numbers are those of the
held-out test's scored run. HG01943 had only a run with long reads; counted without the issues the
long reads had made or changed, it gave the numbers above but for one: 41.5 surplus copies per
haplotype, where its scored run has 43.5. The table takes the scored run's number.)

*Rare classes.* `UNSUPPORTED`, `MISPLACED_PIECE` and `MISSING_JUNCTION` had 0 or 1 high-confidence
issue per release. For these the pilot gives the number of drawn samples with one or more and a
one-sided 95% upper bound on that share (Clopper-Pearson); the full scan gives the estimate.

### 3.2 The seven comparisons of the held-out test, on the three named samples

The scores, their denominators and the predictions are those of NOTEBOOK entry p, unchanged
(`../2026-11-14_na19240_heldout/predictions.tsv`, from HG002):

| Score | Predicted |
|---|---|
| 1. High-confidence copy-number issues confirmed by both other assemblies | 74 of 119 |
| 2. Assessable discordances of 5 kb and more found: the others hold more (collapse) | 1 of 3 |
| 2. The same, the others hold fewer (surplus copy) | 117 of 127 |
| 3. Planted false duplications found, from 5 kb | 46 of 47 |
| 3. Planted deletions found as a collapse on the homologue, from 5 kb | 25 of 28 |
| 3. Planted deleted or overwritten stretches found as a missing haplotype, from 5 kb | 34 of 40 |
| 3. Planted swaps found as a phase switch | 7 of 12 |

Each of the three samples gets each comparison, by the rule above: 20 in all, because NA19036 has
no parents' reads and so no phase switch to find. The three samples' counts are also summed and
tested the same way; that sum is a second reading, declared here, and changes no verdict of a
sample. All three samples are in part 1, so these verdicts are complete when part 1 ends.

Known beforehand, from the held-out record:

- With 20 comparisons at 5% each, one "does not hold" is expected by chance when every true share
  equals its prediction.
- The comparison on collapses can show next to nothing: its prediction is 1 of 3.
- "Both other assemblies" depends on the second judge. On NA19240 the HGSVC3 hifiasm assembly
  carried surplus copies of its own and confirmed 44 of 69 surplus copies where the Verkko
  assembly confirmed 64. Every count is therefore also given for the Verkko assembly alone, the
  hifiasm assembly alone, and either.
- NA19036 differs in three ways at once: no parents, a release phased with Hi-C, and short reads
  at about 54x. A comparison that does not hold there cannot be assigned to one of them.
- The prediction is an anchor from one person and another pair of assemblies, not a guarantee.

### 3.3 The label `part_of_cells`

*The declared number.* Of the labelled events that the release's own long reads can sort, the
share that they hold beside the release's sequence. Predicted: 694 of 698
(`../2026-12-04_part_of_cells_label/events_by_long_reads.tsv`, the two releases the rule was made
on). The pilot's number is the sum over the samples with parents' reads, and it holds by the rule
above. It is given twice: when part 1 ends, over its four such samples (HG00733, HG02818, HG01175,
HG01109), and when part 2 ends, over all 19. Both verdicts are reported.

- An *event* is the placements of one allele (`twin_group`) with at least one strong
  `MISSING_ALLELE` placement. It is *labelled* when one of its strong placements carries the label
  in the run's `issues.tsv`.
- The long reads sort an event as section 4 says, from all its rows. *Can sort* is every group but
  "too few reads to say"; *beside the release's sequence* is "a minority do" or "about half do".
- Events of one sample are not independent draws, and the prediction was made on the samples it
  describes. So the share is also given sample by sample, with the lowest named, and the 95%
  interval of the sum is given beside the verdict.

*Reported with it, without a verdict* (`label_terms.tsv`, `label_by_sample.tsv`):

- how many strong placements pass each term of the rule, and how the long reads sort them: no
  k-mer in either parent's reads and read below one copy (labelled); no k-mer in either parent's
  reads and read at one copy or more (term b; the long reads held all 8 such events beside the
  release's sequence on the two releases); in a parent's reads (none can be labelled);
- the labelled events that the long reads sort against the label, one by one;
- the share of high-confidence `MISSING_ALLELE` issues that carry the label, per sample (49% and
  70% on the two releases, 8% on HG002's `hprc_year2`);
- the events in a parent's reads that the long reads can sort, and how many of them the long reads
  hold: 854 of 893 on the two releases.

The pilot decides nothing about the rule. Whether long reads enter it, and whether its second term
stays, is for after the pilot ([`../../README.md`](../../README.md), "To decide").

### 3.4 The phase audit where it is independent

HG00733 and HG02818 have Verkko assemblies in HGSVC3 that were phased with Strand-seq, without the
parents. The audit is run on each with the trio's reads, and every call is held against the
release's two trio-phased haplotypes by the rule of entry p (20 k-mers and three to one). So far
this rests on one person: NA19240's Verkko assembly
(`../2026-11-14_na19240_heldout/verkko_hapmers_summary.tsv`).

Both samples are in part 1. Two comparisons get a verdict, for each of the two samples:

| | Predicted, from NA19240 |
|---|---|
| Switch calls with 10 sites or more that the trio-phased haplotypes confirm, of those they confirm or contradict | 7 of 7 |
| Assessed sequences of the two haplotype files for which hapmers and the trio-phased haplotypes name the same parent, of those the haplotypes can name | 103 of 103 |

Expected beside them, without a verdict: some tens of switch calls per assembly, about a fifth of
them with 10 sites or more (NA19240: 65 and 13); about half of those unclear by the trio-phased
haplotypes (6 of 13); calls with under 10 sites contradicted at about a third of those that get a
verdict (8 of 24); no misplaced piece.

The counts of 50-kb bins are reported and not tested. On NA19240, 482 of the 660 bins that follow
the other parent were flagged, and nearly all of them lie in two stretches of 12.4 Mb. Whether
another assembly has such stretches decides its bin counts, so a share of bins cannot be predicted
from one person.

Not independent, as before: the release's haplotypes were phased with the same parents' k-mers.
And the three named samples' Verkko assemblies are of an earlier batch than NA19240's, phased with
an earlier release of the Strand-seq pipeline.

The phase switches called on the trio-phased releases themselves are counted (3.1) and not tested:
there the audit reads the evidence the assembler used.

## 4. Adjudication

### 4.1 What the release's own long reads check

`adjudicate.py` asks, for every high-confidence issue of the scored run, what the long reads the
release was built from hold at that place. HPRC's alignment of those reads to the release is read
by region. Each issue gets one of three answers: **the long reads show it**, **the long reads do
not show it**, **cannot say**. One class is **not checked**.

| Class | What is asked | The long reads show it when | They do not show it when |
|---|---|---|---|
| `MISSING_ALLELE` | the reads that cover the allele's place, sorted by whether they hold the allele's k-mers or the release's | a minority, about half or nearly all hold the allele | 10 reads or more hold one of the two, and none the allele |
| `MISSING_HAPLOTYPE` | the same, at each of its alleles | 3 or more alleles are sorted, and the long reads hold the allele at half of them or more | 3 or more are sorted, and at none |
| `BASE_ERROR` | the same, at the allele beside the run of unread k-mers | nearly all hold the allele: the release's sequence there is not in its reads | the long reads hold the release's sequence there |
| `COLLAPSE`, `EXPANSION`, `UNSUPPORTED` | the copies of the issue's k-mers in the long reads, by two measures of one copy | one measure stands near the call's number of copies and the other is not against it | one stands near the release's number and the other is not against it |
| `MISSING_JUNCTION` | whether the junction's k-mers are in the long reads there | 80% or more of them are in two long reads or more | 20% or fewer are, with 5 long reads or more there |
| `MISPLACED_PIECE` | the joins at the piece's two ends, from the join audit of the run with long reads | no long read links one of them, and none is linked | every join that could be assessed is linked |
| `PHASE_SWITCH` | not checked | | |

The rules in full:

- **Alleles.** The sorting is the block "Sorting" of NOTEBOOK entry u, by the functions of
  `../2026-11-14_missing_alleles_long_reads/placements.py`, which are not changed: a read covers a
  placement with 100 bases to spare on either side; it holds the allele, or the release's
  sequence, when its stretch there holds one or more of those k-mers; fewer than 10 reads that hold
  either is "too few reads to say"; a share under 0.25 is a minority, up to 0.75 about half, above
  that nearly all. An event is sorted from every row that carries its number. A missing allele
  takes the group of its event.

  For a missing allele, "the long reads show it" has two meanings that the tables keep apart.
  *Nearly all*: the release's sequence at that place is not what its own reads hold. *A minority or
  about half*: the long reads hold both. For an allele in a parent's reads that is inherited
  sequence which the release lacks at a place where reads of both haplotypes lie; for an allele in
  neither parent's reads it is what a change in part of the cells gives, and no error of the
  release.
- **A missing haplotype** is asked at each allele of its run, strong or weak, as
  `issues_from_missing` forms the run. Fewer than 3 sorted alleles, or some but under half held, is
  "cannot say".
- **A base error** is a run of the release's k-mers that no short read holds, with an allele of
  the reads within 60 bases. It takes the highest group among those alleles. What the run with
  long reads found at the same run of k-mers by its own rule is given beside it.
- **Copies.** The tracked k-mers of the issue that the release holds as often as the issue's
  commonest class, each with every place of the release where it lies (the run's own lookup of
  other copies). Long reads are fetched at all those places, each read once, primary records only,
  and the k-mers are counted in them. Their median count is set against the count of one copy in
  two ways.

  - *By the whole release.* The count of one copy is the median, over 200 windows of 10 kb of
    ordinary sequence, of the median count of the k-mers that the release holds once (windows the
    run could assess, 50 kb or more from every issue, on sequences of 1 Mb or more, taken in the
    order of a hash of the sample, the sequence and the window).
  - *By the locus.* The count of one copy is the median count of the k-mers that the release
    holds once inside the same stretches. It is used when there are 20 or more of them and the
    issue's own class is held more than once.

  Each measure puts the long reads between the release's number of copies (0) and the call's (1).
  The long reads show the call when one measure stands at two thirds or more and the other above a
  third. They do not show it when one stands at a third or less and the other below two thirds.
  Anything else is "cannot say": the two measures are on either side, or both in the middle.

  Without the second measure, a call of fewer copies is "cannot say" unless the first measure
  stands at a third or less: fewer reads cannot be told from sequence that is read thinly. Where
  the issue's own k-mers are held once (`UNSUPPORTED`, and a collapse of sequence held once),
  nothing at the locus can be that measure, and the first stands alone.

  "Cannot say" as well: an issue with fewer than 50 such k-mers, with k-mers at more than 300
  stretches or 3 Mb of the release, or without located copies; and an issue at whose locus the
  release holds 20 k-mers or more once, half or more of which are in no long read: no depth can be
  taken there, and the first measure is not trusted there either. An issue longer than 1 Mb is
  asked over its first 1 Mb.

  The first measure is put to ordinary sequence in every sample: each control window is taken once
  as a call of one copy fewer and once as a call of one copy more. A sample in which more than 1 in
  20 of the windows is answered "the long reads show it" has its answers on copies reported apart.
- **Classes that only the run with long reads has** (`UNSUPPORTED_JOIN`, `FALSE_JOIN`, and the
  base errors it adds) are made from these long reads, so the long reads cannot check them. They
  are counted (3.1) and go to the review.

*What the answers are worth, as far as it was tried before the push* (`rehearsal/`; `PLAN.md`,
"What the rehearsal found"). All of it is on genomes that had been run before. It describes the
check and tests no rule.

**Alleles.** The sorting gives back the published table of the long-read record on NA19240, and
the label record's table on HG01943, cell by cell, with the alignment read remotely.

**Copies.** The copy check was changed once, before any pilot sample was run. As first written it
had the first measure only. It was put to two sets of calls in the truth genome, with real HiFi
reads at a count of 34 per copy:

| Calls | Rule | Shown | Not shown | Cannot say |
|---|---|---|---|---|
| 49 copy-number issues of the truth genome's own run, of either confidence: calls on a genome taken as right | first measure alone | 30 | 15 | 4 |
| | both measures | 0 | 18 | 31 |
| 40 high-confidence copy-number issues at errors planted in the truth genome, whose k-mers all lie where reads had been fetched: true calls | first measure alone | 36 | 0 | 4 |
| | both measures | 32 | 0 | 8 |

Where the first measure showed a call on the truth genome, the long reads are thin on every copy
of the stretch, as the short reads are: both kinds of read hold some short stretches poorly, and
by the alignment alone the depth there is 0.2 to 0.7 of ordinary sequence. All 4 high-confidence
issues of that run were among the 30. The second measure was added for this. Of 39 control windows
of the planted genome taken as calls, none is shown by the first measure. These numbers are of the
data the rule was changed on.

NA19240, at a count of 17 per copy, is the first data the changed rule was not changed on. She has
no truth genome; the two HGSVC3 assemblies stand in, by the frozen scorer's table
(`rehearsal/copy_check_beside_the_other_assemblies.tsv`):

| The two HGSVC3 assemblies | Issues | Shown | Not shown | Cannot say | Shown by the first measure alone |
|---|---|---|---|---|---|
| both confirm it | 46 | 36 | 2 | 8 | 39 |
| one confirms it | 29 | 15 | 2 | 12 | 23 |
| neither confirms it | 6 | 1 | 1 | 4 | 3 |

By class the picture differs. Of her 68 high-confidence surplus copies (`EXPANSION`) the check
answers 48 and shows 47; 46 of the 47 are confirmed by one assembly or both, and the one it does
not show by neither. Of her 12 collapses it shows 4 and does not show 4, and all 8 are confirmed
by one assembly or both; at the two not shown that both confirm, the long reads hold 0.65 and 0.71
of one copy. So for a collapse "the long reads do not show it" has not gone with a call that the
other assemblies contradict. The check asks where the release holds its one copy. The reads of a
copy that the release lacks need not lie there, and where a release lost a copy its long reads may
have been thin.

HG01943, at a count of 32 per copy, has no other assemblies. Of its 36 high-confidence collapses
the check shows 9 and does not show 20. At 15 of the 20 the long reads hold the stretch's k-mers
at fewer copies than the release does, where the short reads count more (3 of the 4 not shown on
NA19240; `rehearsal/collapses_by_the_two_measures.tsv`). So "not shown" is expected often for
this class, and by itself it does not say that a collapse call is wrong.

**Missing haplotypes.** The truth genome with planted errors has long reads aligned to it within
50 kb of every planted error. Of the 65 high-confidence `MISSING_HAPLOTYPE` issues of its run
(`rehearsal/haplotype_check_at_planted_errors.tsv`), 41 lie where those reads are:

| High-confidence missing haplotypes of the planted genome | Issues | Shown | Not shown | Cannot say |
|---|---|---|---|---|
| at a planted deletion or overwritten stretch | 30 | 30 | 0 | 0 |
| at the homologous place of an overwritten stretch | 11 | 10 | 1 | 0 |
| elsewhere, where no long read was fetched: the truth genome's own calls | 24 | 0 | 0 | 24 |

The pipeline names a missing allele or haplotype at two places when two haplotypes could hold it
(`locus` and `twin`). The long reads can tell the two apart: the one planted case that is not
shown is the homologous place of a 10-kb overwritten stretch, where reads longer than the stretch
lie on the right haplotype by their flanks and hold the release's sequence. So an issue that is
not shown may be the other place of one that is shown, and the answers on these two classes are
counted place by place as well. On NA19240, 11 of the 16 high-confidence missing
haplotypes that are not shown are a `twin`, and 6 of the 8 that are shown are a `locus`; on
HG01943, 10 of the 14 and 17 of the 23.

The same rules on the truth genome's own run, whose calls are on a genome taken as right and
which has no parents' reads (`rehearsal/allele_check_trials.tsv`):

| High-confidence calls of the truth genome's own run | Issues | Shown | Not shown | Cannot say |
|---|---|---|---|---|
| `MISSING_HAPLOTYPE` | 21 | 3 | 15 | 3 |
| `MISSING_ALLELE` | 62 | 42 | 20 | 0 |
| `BASE_ERROR` | 2 | 2 | 0 | 0 |

Of the 18 missing haplotypes that get an answer, 15 are not shown. Of the 3 that are shown, 2 lie
inside an interval of the truth genome's own list of known issues and the third 14 kb from one
(`rehearsal/haplotype_check_on_the_truth_genome.tsv`). So this rule has been tried on both sides:
it shows planted errors, and mostly does not show calls on a genome taken as right.

The missing alleles differ. At 42 of the 62 the long reads hold the allele, a minority or about
half of them and never nearly all: part of the reads of both kinds hold sequence that the truth
genome lacks. For a missing allele "the long reads show it" does not say that the release is
wrong, as the rule above states; the tables keep "nearly all" apart from "a minority or about
half".

**Base errors.** On NA19240, 60 of the 76 high-confidence base errors lie where fewer than 10 long
reads can be sorted, and get "cannot say": wrong bases gather where the long reads are few. Of the
other 16, nearly all long reads hold the reads' allele at 12 (shown) and about half at 4 (not
shown). The run with long reads finds, by its own rule, the release's k-mers in no long read at 14
of these 16 and is unclear at 2 (`rehearsal/base_errors_by_two_checks.tsv`). On the truth genome
both high-confidence base errors are shown.

On HG01943, at a count of 32 per copy, 9 of the 42 get "cannot say" and the other 33 are shown.
At 8 of the 33 the run with long reads, by its own rule, calls the release's k-mers carried: 2 to
8 long reads there hold the release's sequence and 26 to 33 the reads' allele. The two rules
differ at such a place. The declared check goes by the share of the reads; the package's rule asks
whether long reads hold the release's k-mers. The pilot reports both, side by side.

**Junctions and pieces.** Not tried where the answer is known: the run of the planted genome has
no high-confidence `MISSING_JUNCTION`, and the truth genome, which has no parents' reads, can have
no `MISPLACED_PIECE`. HG01943 has one of each (table below), and both are shown.

**The answers on the two releases that had been run**, per class, for the high-confidence issues
of the scored run (`rehearsal/adjudication.tsv`):

| Class, high confidence | NA19240: issues | shown | not shown | cannot say | HG01943: issues | shown | not shown | cannot say |
|---|---|---|---|---|---|---|---|---|
| `MISSING_ALLELE`, labelled `part_of_cells` | 884 | 855 | 2 | 27 | 535 | 533 | 2 | 0 |
| `MISSING_ALLELE`, not labelled | 374 | 246 | 27 | 101 | 550 | 509 | 27 | 14 |
| ... of them at a `locus` | 187 | 124 | 12 | 51 | 287 | 267 | 13 | 7 |
| ... of them at a `twin` | 187 | 122 | 15 | 50 | 263 | 242 | 14 | 7 |
| `MISSING_HAPLOTYPE` | 76 | 8 | 16 | 52 | 44 | 23 | 14 | 7 |
| ... of them at a `locus` | 41 | 6 | 5 | 30 | 25 | 17 | 4 | 4 |
| ... of them at a `twin` | 35 | 2 | 11 | 22 | 19 | 6 | 10 | 3 |
| `EXPANSION` | 68 | 47 | 1 | 20 | 87 | 51 | 0 | 36 |
| `COLLAPSE` | 12 | 4 | 4 | 4 | 36 | 9 | 20 | 7 |
| `BASE_ERROR` | 76 | 12 | 4 | 60 | 42 | 33 | 0 | 9 |
| `UNSUPPORTED` | 1 | 1 | 0 | 0 | 1 | 1 | 0 | 0 |
| `MISSING_JUNCTION` | 0 |  |  |  | 1 | 1 | 0 | 0 |
| `MISPLACED_PIECE` | 0 |  |  |  | 1 | 1 | 0 | 0 |
| `PHASE_SWITCH` | 18, not checked |  |  |  | 7, not checked |  |  |  |

The count of one copy in the long reads is 17 on NA19240 and 32 on HG01943. Of the control windows
taken as calls, none is shown: 124 windows on NA19240 and 89 on HG01943, each in both directions
(`rehearsal/controls_as_calls.tsv`).

Both are releases that copyproof had been run on, and the label's rule was made on both. These
numbers say what the check has answered so far. None of them is a prediction, and no answer of
the pilot is tested against them.

*What is reported* (`adjudication.tsv`). Per class, over the drawn samples and over all: the
high-confidence issues, the three answers, and of the answered the share shown, with its 95%
interval. For `MISSING_ALLELE` and `MISSING_HAPLOTYPE` also place by place (`locus`, `twin`); for
`MISSING_ALLELE` also by "in a parent's reads" or not and by group.

An answer is not a verdict on the release. The long reads are of the same cell line as the short
reads, and a release holds what the larger part of its own reads held. What "the long reads show
it" excludes is that the issue is something only short reads see.

### 4.2 The blind review that calibrates the check

A person looks at a small sample of issues and records what they see, without the check's answer.

- **Which issues** (`review.py`). Per class of the scored run, by the answer of the check:
  `MISSING_ALLELE`, `MISSING_HAPLOTYPE`, `EXPANSION`, `COLLAPSE` and `BASE_ERROR` 16 cards each (8
  shown, 6 not shown, 2 cannot say); `PHASE_SWITCH` 16; `UNSUPPORTED`, `MISPLACED_PIECE` and
  `MISSING_JUNCTION` up to 8 each; and from the run with long reads `UNSUPPORTED_JOIN` and
  `FALSE_JOIN` 8 each. At most 136 cards. Where an answer has fewer issues than its share, the
  class's other answers fill it. A missing allele or haplotype is taken once, at its `locus`.
- **How they are drawn.** Within a sample, issues of one class and answer are put in the order of
  the SHA-256 of `20261207-review:SAMPLE:RUN:ISSUE`. Cards are taken turn by turn through the
  samples in the order they were run: every sample's first, then every sample's second. Nothing but
  the issue lists, the answers and the hash decides.
- **When.** Once, when part 1 has ended, from its five samples: the check is calibrated before
  fifteen more samples are put to it. Part 2 gets no second review unless the maintainer asks for
  one; it would be drawn from the fifteen by the same rule.
- **What the reviewer gets.** The evidence card that 0.1.1 draws for the issue from the scored
  run (class, place, summary sentence, the copies in the reads by k-mer class, the parents' hapmer
  sites, where reads and release differ), under a card number in a hashed order; the place; and
  the release's own long reads at that place, in a genome browser or as a picture drawn from the
  alignment alone. Which of the two is fixed with the decision of who reviews, before the first
  card is shown.
- **What the reviewer does not get.** The score, the confidence, the answer of the check, the
  counts behind it, and what other assemblies or HPRC's own calls hold.
- **What the reviewer records**, per card (`review_sheet.tsv`): *do the short reads show what the
  call names?* (yes, no, cannot tell); *do the long reads show it?* (yes; no, they agree with the
  release; both, some hold the release's sequence and some the other; cannot tell); a few words on
  what it is; a note.
- **What is made of it.** Per class, the reviewer's reading of the long reads against the check's
  answer, as counts: agree, disagree, and one or both cannot say. No threshold is set for it. The
  cards on which they disagree are listed one by one.
- **Who reviews** is decided by the maintainer before the first card is shown, and the record
  names the kind of reviewer. A review by a language model is named as such.

## 5. What is not looked at before the scored runs are done

HPRC's Flagger and NucFlag calls of a pilot sample are not opened before that sample's scored run
is done. Only the tables that say where the files are were read, to list addresses and sizes. For
the three named samples the calls are fetched in the stage that plants errors, which comes after
the scored run and reads them only to keep planted errors away from them. For the other samples
they are fetched when every scored run is done.

The repository holds per-sample summaries of HPRC's published calls for every release-2 sample
(`../../../reviews/assembly_qc_baseline/`), and its review of 2026 names some release-2 samples.
Neither was read for a pilot sample, and both stay unread until the scored runs are done.

## 6. What stops the pilot, and what is reported whatever the outcome

**Nothing that a run shows changes a rule, a number of this document or the list of samples.**
The pilot pauses once by plan, after part 1; whether part 2 runs is the maintainer's decision, and
the record says what was known when it was taken. Otherwise it stops, and the maintainer is told,
when:

- a fault under `src/` or `engine/` blocks a run;
- the rehearsal does not give back the held-out record's numbers on NA19240 (before the push);
- a stage fails, or a file does not match its published checksum after a second fetch;
- the data drive has less than 150 GiB free;
- the release's own long reads cannot be reached for a sample: its scored run stands, and its
  adjudication waits.

**Reported whatever the outcome** (the record of stage 3):

- every sample that was started, with what happened to it, and every replacement; which part each
  ran in, and when part 2 was decided;
- every comparison of section 3 with its counts and its verdict, those that do not hold among them;
- the estimates of 3.1 for every class, and the bounds for the rare ones;
- the answers of the long-read check for every class, the control windows of every sample, and the
  review's sheet beside its key;
- what was run and how long it took; what went differently from this document;
- everything that was looked at after the results were seen, marked as such and kept apart.

**Reported without a prediction:** issues by class, role and confidence; the run with long reads
beside the scored run; for the named samples the strong missing-allele calls that the other
assemblies hold, the assembly k-mers that no read holds, and the scores of the run with long reads
with every channel counted; the overlap of the issues with HPRC's Flagger and NucFlag calls, by
the two tables of the held-out record.

## 7. Changed after this was fixed

Sections 1 to 6 stand as they were pushed on 2026-12-08. Every later change to a file named in
`prereg.sha256` gets a line there with its time and its reason, and an entry here.

### 2026-12-21: the fourth and fifth samples of part 1

Decided before any file of a pilot sample was downloaded or opened, and written down while the
first sample, HG00733, was being fetched. Nothing of HG01258, HG02615, HG01175 or HG01109 had been
fetched or opened.

**What is run.** Part 1 is HG00733, HG02818, NA19036, HG01258 and HG02615, in that order. HG01175
and HG01109, the first two of the draw, keep their places in it and open part 2, which then holds
all 17 drawn samples. If part 2 runs, the pilot is 22 samples (`samples_as_run.tsv`).

**Why.** The maintainer's decision of 2026-12-21: part 1 should hold the samples on which a finding
can be supported best. Of the 121 release-2 samples with both parents in the NYGC set, three have
two or more other assembly sets by the repository's sample table
(`../../../data/sample_overlap.tsv`): HG01258, HG02615 and HG00706. The named samples have one,
HGSVC3's. After the named samples, HG01258 and HG02615 stand highest in that table's ranking of
release-2 samples. They were chosen for their other assemblies and are no random sample. In the
order of the draw they are numbers 76 and 111.

**What stays.** No rule, threshold or prediction changes, and no declared script or table:
`draw.tsv`, `samples.tsv`, `downloads.tsv` and the driver are as they were pushed. The driver is
given the list as run (`--samples samples_as_run.tsv --downloads downloads_as_run.tsv`).
`as_run.py` writes both tables and stops if the files of the 20 declared samples do not come out
as `downloads.tsv` has them. The driver tells a sample's stages from two columns, in which the two
chosen samples are like a drawn one. So they get the stages of a drawn sample: no planted errors
and no audit on a Verkko assembly.

**What it does to the declared numbers.**

- *3.1.* Part 1 holds no drawn sample and gives no value toward the estimate. The estimate is made
  from the 17 drawn samples when part 2 has run, as declared. The two chosen samples are listed
  beside it, as the three named ones are, and are not part of it.
- *3.2 and 3.4.* Unchanged: they are of the three named samples.
- *3.3.* The samples with parents' reads are HG00733, HG02818, HG01258 and HG02615 when part 1
  ends, and 21 samples when part 2 ends. The number is given at both times, as declared.
- *4.1.* "Over the drawn samples" is over the 17 of part 2. Part 1's tables give every sample.
- *4.2.* The review is drawn when part 1 has ended, from its five samples as run.
- *Downloads.* Part 1 fetches 237.7 GiB instead of 218.3, and part 2 777.3 GiB instead of 686.3
  (`downloads_as_run.tsv`).

**What is added for the two chosen samples, without a prediction.** `second_judge.py` scores their
copy-number issues against their assemblies from other reads, with the frozen scorer and the
driver's own commands for a sample with HGSVC3 assemblies (`judges.tsv`):

| Sample | Judge | Made of | GiB | What it can judge |
|---|---|---|---|---|
| HG01258 | `hifi_trio` | PacBio HiFi reads of the 1KGP PacBio collection, other reads than HPRC's; hifiasm with the parents' reads | 1.62 | copies and bases: an assembly of HiFi reads, as the release is. It shares the release's assembler and the parents, so an error that both make the same way is not seen |
| HG01258 | `ont_hifiasm` | nanopore R10.4.1 reads (LSK114, dorado sup) of the 1kG-ONT collection; hifiasm in its nanopore mode, without the parents | 5.54 | copies: another technology and no parents. For bases it is weaker than a HiFi assembly |
| HG01258 | `ont_shasta` | nanopore R10.4.1 reads (LSK114) of the 1kG-ONT collection; Shasta and HapDup, the dual assembly | 5.64 | copies of larger stretches: a draft from another technology and another assembler. Not bases |
| HG02615 | `ont_shasta` | nanopore R9.4.1 reads (LSK110, guppy sup) of the 1kG-ONT collection; Shasta and HapDup, the dual assembly | 5.47 | copies of larger stretches only: a draft from the older nanopore chemistry, and the sample's one assembly of both haplotypes from other reads. Not bases |

For every pair of a sample's judges the script reports the high-confidence copy-number issues
confirmed by each, by both and by either, and the assessable discordances found. HG02615 has one
judge and is scored with it alone. Its two Flye assemblies (nanopore R9, and ultra-long R10) hold
each stretch once and not once a haplotype. The scorer labels a k-mer with the number of copies an
assembly holds, so it cannot take them. The seven comparisons of 3.2 are not applied to the two
samples: their predictions were declared for the three named ones, and these judges are of other
kinds. The script was tried on NA19240 with her two HGSVC3 assemblies as the judges: every table
of the scorer came out as the driver had made it (`rehearsal/second_judge_on_NA19240_beside_the_driver.tsv`).

**What was known of the two samples.** copyproof has been run on neither. HG01258 was used once
before in this repository, outside copyproof: a test of assemblers took its chromosome-20 reads,
with the HPRC release as truth (`../../../litmus/L4_assembly/`; `../../../data/inputs_HG01258.tsv`,
`../../../data/error_profile_HG01258_chr20.tsv`). Those files were not read for this change. HPRC's
own calls of the two samples stay unopened until their scored runs are done (section 5).

### 2026-12-21: a card for every high-confidence issue

An output is added; no rule changes. As declared, cards are drawn for the candidates of the review
and for the 150 best-scoring issues of the run with long reads. The package draws a card from the
run's track, and the driver removes a sample's track when the sample after it has finished.
`cards_for_every_issue.py` draws, in between, the card of every high-confidence issue of both runs,
with the package's own command. For this the driver is called one sample at a time (`--first 1`,
`--first 2`, and so on). What it runs for each sample is what it would run in one call.

### 2026-12-21: the list of places, and a sheet of the long reads at a place

Two outputs are added. No rule changes and no call is made. Both were changed on the same day,
before any result of a pilot sample existed, on a review of the method (next entry): what follows
is how they stand.

**The list** (`the_list.py`). Per release, every place that the reads it was built from do not
support:

- the high-confidence issues of the scored run that the release's own long reads show as well
  (section 4.1);
- the high-confidence issues that only the run with long reads has: bases that neither the short
  nor the long reads hold, with or without a long read that runs through. These are made with the
  long reads and cannot be checked by them (4.1); a column keeps the two kinds apart.

For each place the list gives what the short reads and the long reads hold there, its card, and
HPRC's own Flagger and NucFlag calls that overlap it. Those calls are read only when the sample's
scored run is done (section 5). Alleles labelled `part_of_cells` are written beside the list and
are not counted in it. A row that the list leaves out stays in its table with the reason. The
declared tables are counted as declared.

The package writes an issue at every place of a finding, and the list names every finding once,
where its own reads point. In the rehearsal (`rehearsal/the_list_counts.tsv`, made from the
rehearsal's kept folders on 2026-12-21):

- *A wrong base* that the scored run has comes a second time from the audit of the run with long
  reads, from the same start and over a stretch 30 bases longer. Where the scored run's issue is
  listed, the second row is not: 12 rows of NA19240 and 25 of HG01943. Where the declared check
  does not show that issue, or cannot say, the row stays as a place of the run with long reads,
  since neither kind of read holds the release's bases there: 3 rows of NA19240.
- *A missing allele* is named at two places when two haplotypes could hold it, and the declared
  check answers for the allele as a whole (4.1: "A missing allele takes the group of its event").
  The list names the allele where the long reads at that very place hold it, and says how
  strongly. Where nearly all long reads hold the allele, the release's sequence at that place is
  not what its reads hold: 55 of NA19240's 185 listed places and 118 of HG01943's 462. Where about
  half do, the reads hold two versions and the release one: 89 and 252. Where a minority do, most
  reads hold the release's sequence: 41 and 92. A place where no long read holds the allele is
  left out, because there the reads agree with the release, and so is one with too few long reads
  to say: 53 and 8 places of NA19240.
- *A copy too many* is written by the package at every copy it can tell apart: at the `locus`,
  whose own k-mers lack reads, and at each `partner`, whose own k-mers are read. Of NA19240's 47
  such rows that the check shows, 10 are at a locus, 32 at a partner and 5 unresolved; so most
  rows pointed at a copy that the reads do hold. The list joins the rows of one event by the
  copies each row names, and lists the event at its locus: 23 events for NA19240, of which 6 have
  one locus shown, 2 have two (the reads of one copy lie spread over two copies of the release,
  and it is one of the two), and 15 have none, which are listed at one row with words that say so.
  HG01943's 51 rows are 21 events. A copy too few is listed the same way.
- *The mitochondrial genome.* A cell holds many copies of it, so more reads than one copy is what
  is expected on it and on its copies in the nuclear sequence. The package knows such sequence
  only by its name, and release 2 names it by an accession. Both rehearsal samples have a
  high-confidence `COLLAPSE` over the whole of it, and it is the mitochondrial genome in both:
  0.938 and 0.924 of its 31-mers are in the mitochondrial sequence of GRCh38 (`mitochondrial.py`,
  `rehearsal/mitochondrial_sequence.tsv`). The list names no place on a sequence of 16 to 17 kb,
  and no copy-number event that has a row there or names such a sequence among its copies. The
  rule goes by length, and `mitochondrial.py` checks it for each sample.
- *Joins.* The package's audit of a join needs 500 bases on both sides of a place and does not
  look whether they are there. Where it calls a false join within 500 bases of the end of a
  sequence or of a run of N, the list says in plain words that the bases there are in no read and
  that a join cannot be told: 1 of NA19240's 3 false joins and 2 of HG01943's 5. A place that the
  package ends past the end of its sequence is ended there. A join that no HiFi read spans
  (`UNSUPPORTED_JOIN`) is not listed: every one in the rehearsal is across a run of N, 5 of
  NA19240's 7 across runs of 15,164 N or more, which no HiFi read could span, and HiFi reads alone
  do not say that a join is wrong. That the package calls no false join in a release does not say
  that the release has none.

The list also says where a place lies, because a count of wrong bases says little without it: the
size of its sequence, the way to the nearer end, whether the place is the whole of a small
sequence, and from HPRC's annotation of the release whether it lies in rDNA, in a satellite,
between the satellites of a centromere or in a segmental duplication. Places under 10 kb apart are
one group. Of NA19240's 485 listed wrong bases, 212 lie in satellites (194 of them in HSat1A, in
59 groups), 33 in rDNA, 27 in segmental duplications and 2 between the satellites of a centromere;
211 lie in none of these, in 166 groups, 118 of them on a sequence of 10 Mb or more and at no call
of HPRC's (`rehearsal/the_list_where.tsv`). HG01943's annotation is not on the drive, and its
places say "not looked at". The annotation of a named sample is fetched by a declared stage; that
of the two chosen samples is fetched when the maintainer allows it.

In all, NA19240's list is 708 places: 645 findings, at 679 stretches of the release when
overlapping places are joined, in 496 groups. HG01943's is 913 places, 712 findings, 867 stretches
and 819 groups.

**The sheet** (`evidence_sheet.py`). For a listed wrong base, missing allele or join: HPRC's
alignment of the release's HiFi reads at the place, base by base, with the versions the reads hold
there and how many reads hold each. The package's card of such a place shows the 20 kb around it
and nothing of the claim itself. For the places of the scored run the reads are those that the
long-read check keeps. For the places that only the run with long reads has, some 150 bases around
each are read once more from HPRC's alignment, by the function the check fetches with. A join is
drawn over a wider stretch and without letters, with the reads that run through the stretch, are
cut off in it or end in it; a join too long to draw whole, across a long run of N, gets a sheet
for each of its edges. A copy-number issue of the scored run gets a sheet of its depth instead:
along every stretch of the release that holds the issue's k-mers, the long reads that lie there,
set against the long reads' count of one copy in ordinary sequence. Those reads are the ones the
check keeps for its copy check.

On a sheet a read holds the release's sequence when it does so at every position at which a
quarter or more of the reads differ from the release, and 3 bases either side of each. What single
reads hold between such positions is not compared, so that a chance error of one read is not
counted. A read that the aligner split in two pieces is one read. Positions count from 1. A place
gets a sheet only where the reads over the whole stretch drawn were fetched, and nothing is
written beside the release's files. The sheets' table for NA19240 is
`rehearsal/NA19240.evidence.tsv`.

### 2026-12-21: after a review of the method

On 2026-12-21, while the first pilot sample was running and before any result of a pilot sample
existed, the maintainer asked for a review of the method as built, and then for its findings to be
acted on before the first report. The review was made in another session, on the stored tables of
the rehearsal samples and on the code. What it found in the list is in the entry above. The rest:

- **Nothing is cleaned during part 1.** As declared, a sample's large files go when the sample
  after it has finished. A second pass over a sample may now be needed, and outputs that the
  maintainer has asked for read the tracks. So the driver is called with every stage but `clean`
  (`--stages`, an option it has): the tracks, the read databases, the releases and each child's
  read file stay through part 1. The parents' read files still go when their reads are counted,
  inside the count stage; they can be fetched again. With nothing cleaned, part 1 holds 447 GiB by
  `disk_budget_as_run.tsv` (what each sample keeps and what its clean would have removed), and
  about 42 GiB more for the two chosen samples' other assemblies and their databases, of the 848
  that were free.
- **Two checks after the scored run** (`checks_after_the_scored_run.py`), for failures that would
  pass unnoticed. The step that looks for missing sequence takes reads up to a cap and the read
  file is sorted by position, so a run at the cap has looked at part of the genome only. And
  nothing in a run checks that the reads and the release are of one person; the share of the
  release's k-mers that no read holds does (a quality value of 50.95 and 52.03 for the two
  rehearsal samples and their own reads; under 45 fails; the case of another person's reads was
  not run). The driver is a declared file and is left as it is: the script stands beside it, is
  run when a sample's scored run is done, and a failure writes the file that stops the driver
  before its next stage (`rehearsal/checks_after_the_scored_run.tsv`).
- **Every qualifying place asked of the long reads** (`long_run_every_place.py`). The run with
  long reads asks the long reads at the 3,000 strongest runs of unread k-mers and no further.
  NA19240 has 4,377 such runs, so the 1,377 weakest, of 4 or 5 unread k-mers each, were never
  asked; HG01943 has 2,184, all asked. The number is a setting of the frozen package for which the
  frozen run script has no option, and the driver does not run when that script differs from the
  tag. So the declared run with long reads stays as declared, in `long/`, and the declared tables
  are made from it. Where a sample has more than 3,000 such runs, a second pass asks at all of
  them, into a folder of its own, by calling the frozen script with that one setting replaced; the
  list can then be made from it and says which run it read. The second pass was tried on no sample
  before the pilot: the rehearsal samples' tracks were gone.

None of this changes a rule, a threshold, a prediction, a declared script or a declared table.
Faults that the review found in the package itself are listed in `PLAN.md` for a later version and
are not repaired during the pilot: the list works around those that touch it.

### 2026-12-21: two outputs more, from files that a sample keeps

Asked for by the maintainer after the review of the method, and added before any result of a pilot
sample existed. Neither makes a call or changes one; neither lists a place or takes one off the
list.

**The corrections** (`evidence_sheet.py`, `SAMPLE.corrections.tsv`). At a wrong base or a missing
allele, every position at which a quarter or more of the long reads differ from the release, a row
a position: what the release has, what the commonest other version of the reads is, and how many
of the reads there hold it. Where nearly all do, over three quarters, the reads' version is what
the release should hold. Bases that the reads lack one after the other are one row. NA19240 has
562 such rows at its listed places: 98 with another base, 351 with bases that the release lacks
and 113 with bases that the reads lack; 284 of its 485 listed wrong bases have at least one
(`rehearsal/NA19240.corrections.tsv`).

**The parents' reads as a witness** (`parents_as_a_witness.py`). The scored run of a sample with
both parents has counted every tracked k-mer of the release in each parent's reads. For every
place that the run with long reads asked the long reads about, the script counts how many of the
release's k-mers that no short read of the sample holds are held by a parent's reads; the list
then says so at a wrong base (`the_parents_reads_there`), and where the scored run carries other
assemblies of the same person, what those hold (`the_other_assemblies_there`). It was run on the
two rehearsal samples from the tracks that the records of 13 and 14 November keep, the rehearsal's
own being gone, at the places of the rehearsal's runs with long reads.

On NA19240 (`rehearsal/NA19240.parents_as_a_witness.by_the_long_reads.tsv`; 3,000 places, and her
two HGSVC3 assemblies as a third witness): where the long reads do not hold the release's k-mers
(520 places), the parents' reads do not hold them at 497, and at 432 of those neither other
assembly does; a parent's reads hold them at 5, and at 4 of those both other assemblies do. Where
the long reads hold them (505 places), a parent's reads hold them at 283, both other assemblies at
256 of those; neither parent's reads hold them at 143, though both other assemblies do at 55 of
those. So a parent's reads that hold the release's k-mers speak for the release, and parents'
reads that do not hold them say little by themselves. Where the long reads are too few to say
(1,975 places, which make no issue), the parents' reads do not hold the release's k-mers at 1,845,
and at 1,750 of those neither other assembly does: places that the release's HiFi reads cannot
answer and that other reads could. On HG01943 (2,184 places), where the long reads do not hold the
release's k-mers (659), the parents' reads do not hold them at 633 and hold them at 6.

Of NA19240's 485 listed wrong bases, her two other assemblies do not hold the release's k-mers at
421 and hold them at 24; a parent's reads hold them at 4 (`rehearsal/the_list_counts.tsv`). For
the three named samples the other assemblies ride along in the scored run as declared, for the
scoring; reading them place by place is added here.

**Stretches of excess depth as candidates for a collapse** (`collapse_candidates.py`) were asked
for as well, with their false calls counted first. The package files such a stretch as uneven
depth and reports nothing there, and the review found missed collapses among them. Counted where
the truth is known, on the 14 HG002 assemblies that an earlier record scored against the truth
genome (`rehearsal/collapse_candidates_where_the_truth_is_known.tsv`): 240 of their 783 stretches
of excess depth lie at a true collapse, 209 of the 240 in the three oldest assemblies and one
nanopore-only draft; the three assemblies nearest the truth genome have 113 such stretches and
none at a true collapse, and the truth genome against its own reads has 41, every one a false
call. Under a bound on their strength that leaves none on the truth genome, 41 of 44 lie at a true
collapse, and 43 of the 44 are in the three oldest assemblies: the eleven others have one between
them. The bound was chosen on these same assemblies. So for a release of this quality the
stretches are no candidates worth listing. All of them would be 33 for NA19240 and 362 for
HG01943, with few true ones to expect, and the strong ones none and 2
(`rehearsal/collapse_candidates.tsv`). They are written to a table of their own for each sample
and stay out of the list.

**A trial with the nanopore reads** (`nanopore_trial.py`) is written and has not run: it reads a
file that no part of the pilot has read, and waits for the maintainer's word. HPRC publishes,
beside the alignment of a release's HiFi reads, one of its nanopore reads. On NA19240, which is no
pilot sample, the trial asks that alignment at the 3,000 places of the rehearsal's run with long
reads, with the package's own function and rule and the same k-mers (made again from the kept
track; their number is the run's at all 3,000 places). What it is to report was fixed before it
ran: at the places where the HiFi reads say that they hold the release's k-mers (505) or do not
(520), how often the nanopore reads say the same; at the 1,975 places where the HiFi reads are too
few to say, what the nanopore reads say; and at each of these, what NA19240's two other assemblies
hold. A nanopore read has more errors than a HiFi read and they are not spread evenly, so the
package's rule, made for HiFi reads, may not hold for them: the trial is to say, and nothing of it
enters a list before that is known.

### 2026-12-21 and 2026-12-22: after results of the first two samples

What follows was added or changed after results of pilot samples had been seen: HG00733's from
19:24 CST on 2026-12-21, HG02818's from 00:11 on 2026-12-22. None of it changes a rule, a
threshold, a prediction, a declared script or a declared table, and none of it is a declared
number: what these scripts give was looked at afterwards and is reported as such. Where a rule of
an added script was fixed on a pilot sample's tables, the entry names the sample; it is applied to
the other samples as it stands. The counts given for pilot samples are those seen when the rule
was made; their tables come with the record of part 1.

**The trial with the nanopore reads has run** (NA19240, 2026-12-21, 21:16 to 22:24 CST, all 3,000
places answered in one round; `rehearsal/NA19240.nanopore_points.tsv`,
`rehearsal/NA19240.nanopore_beside_hifi.tsv`). What it was set to report:

| The HiFi reads | Nanopore: carried | not carried | unclear |
|---|---|---|---|
| carried (505) | 434 | 45 | 26 |
| not carried (520) | 16 | 491 | 13 |
| too few to say (1,975) | 80 | 1,612 | 283 |

Where both kinds of read answer, they give the same answer at 925 of 986 places. Her two other
assemblies: both hold the release's k-mers at 343 of the 434 places that both kinds of read carry,
and neither holds them at 432 of the 491 that neither kind carries; at the 45 places that the HiFi
reads carry and the nanopore reads do not, neither assembly holds them at 37.

What the trial was not set to ask, and what limits it: whether a nanopore answer can be trusted
where the HiFi reads cannot give one. The same table answers that. Of the places at which the
HiFi reads are too few to say, both other assemblies hold the release's k-mers at 32, so that the
sequence there is real: the nanopore reads carry it at 4, do not at 13 and cannot say at 15. In
the sequence where HiFi reads are thin, the package's rule fails on nanopore reads for most of what
is real. So the 1,612 places are no findings of the nanopore reads; at 1,575 of them neither other
assembly holds the release's k-mers, and it is that, with the parents' reads, on which they rest.
A nanopore answer is a second witness where the HiFi reads answer, and none where they do not.

The trial read reads of the R10.4.1 chemistry. HPRC's nanopore alignments of part 1's samples are
of that chemistry for HG02818 and NA19036 and of the older R9.4.1 for HG00733, HG01258 and HG02615,
on which the rule was not tried. `nanopore_trial.py ask` is run on the pilot samples as it stands,
each into a folder of its own; a sample's own table of the two kinds of read is the trial for its
chemistry, and nothing that the nanopore reads give enters a list.

**The witnesses of a listed wrong base, side by side** (`wrong_bases_by_their_support.py`). A row a
listed wrong base, a column a witness that the list or the sheets already hold, and the places
counted step by step: listed; in ordinary sequence (the list's `where` is "none of these"); on a
sequence of 10 Mb or more; neither parent's reads hold the release's k-mers; no other assembly of
the person holds them; nearly all long reads hold one other version at a position there. A sample
without a witness of a kind skips that step, and the table says so. The steps were fixed on
HG00733's tables. On NA19240, from the rehearsal's tables: 485, 188, 169, 164, 147 and 79 places,
the 79 in 61 groups, 42 of them at no Flagger or NucFlag call
(`rehearsal/NA19240.wrong_bases_by_their_support.counts.tsv`).

**The long reads read by read at every place asked, and what only part of them hold**
(`reads_at_every_place_asked.py`). The run with long reads calls a run of the release's k-mers
carried when 80% of them are each found in two long reads or more. Two reads are enough, and the
run keeps no reads, so its answer does not say what share of the long reads hold the release's
sequence. The script reads the long reads at every place asked, from the alignment that the
long-read check read, and counts them as the sheets do. On HG00733 a median of about half of the
long reads hold the release's sequence at a carried place, and three quarters or more do at few.
At the maintainer's word (2026-12-21) it writes, for each sample, a table of the positions at
carried places where a quarter or more of the long reads hold something else than the release,
each with what it is taken for:

- *a base that part of the cells behind the long reads carry*: the reads differ by another base,
  ten long reads or more lie there, and neither parent's reads hold the place's k-mers (for a
  sample without parents, that witness is missing and the table says so);
- *a length that part of the long reads hold*: the reads differ by a number of bases, which at a
  run of one base or a short repeat is not told apart from an error of the reads;
- *a version that a few long reads hold against nearly all the others*: a quarter or fewer hold
  the release's version and over three quarters hold one other version. But for those few reads
  such a place is a wrong base of the list;
- *in a parent's reads too*; and *too few long reads there to say*.

Beside each: how many of the reads are placed with a mapping quality of 20 or more, what lies
around the place (telomere repeats, a run of 8 or more of one base, a short repeat of 12 bases or
more, or none of these), the other assemblies, and HPRC's annotation and calls where given. The
rules were fixed on HG00733's tables; the third value was added after the first table of that
sample had been seen. Nothing of this table is on the list.

**Telomere repeats are named** (`the_list.py`, column `where`). HPRC's annotation, as the list
reads it, names no telomere repeats, so a wrong base in the repeats at a chromosome's end was said
to lie in none of the annotated kinds: 64 of HG00733's 336 such places, on which it was seen. A
place of the run with long reads whose stretch, as that run cut it out, is TTAGGG or CCCTAA for a
third or more, and for which the annotation names nothing or was not given, now lies in "telomere
repeats". Nothing else of a list changes. In the rehearsal's lists that is 23 wrong bases and 2
false joins of NA19240 and 22 and 3 of HG01943; NA19240's wrong bases in none of the annotated
kinds are 188 in 157 groups, where the entry above has 211 in 166, and the 118 of them on
sequences of 10 Mb or more at no call of HPRC are unchanged (`rehearsal/the_list_where.tsv`).

**A labelled allele at a place where no long read holds the release's sequence is listed**
(`the_list.py`). An allele labelled `part_of_cells` stands beside the list. The label goes by the
short reads' count alone. Where long reads at the place hold the allele, enough of them to be
sorted as nearly all, and not one holds the release's sequence, the release's own long reads do
not bear the release out there, whatever share of the cells carries the allele: the place is
listed as any other allele that the release lacks, with words that say both. That is 2 places of
HG02818, on which it was seen, 1 of NA19240 and none of HG00733 or HG01943; NA19240's list is 709
places in 646 findings, where the entry above has 708 in 645 (`rehearsal/the_list_counts.tsv`).
For half an hour on 2026-12-22 the rule was wider, every labelled allele that nearly all long
reads hold (8 places of HG02818 and 2 of NA19240). It was narrowed when the reads were looked at:
at seven of those ten the release's sequence is in 3 to 12 of its own long reads, which is what
chance gives where the cells that carry a change are about six in ten. Those stay beside the list.

**A named sample without parents** (NA19036). Its two other assemblies are not in its scored
run but in a scan of their own, which the driver makes for the scoring. `parents_as_a_witness.py`
given that scan writes what those assemblies hold at each place and nothing of parents, the list
then says nothing of parents there, and its counts take the other assemblies all the same (they
had been counted only where parents were). Made before that sample had finished its stages.

**The steps for a finished sample** (`after_a_sample.py`) are two more: the table of the
witnesses of a wrong base after the sheets, and again after the second pass; and last the long
reads read by read at the places of the second pass, or of the declared run where there is none.

**A watch for remote reads that stop moving** (`stalled_remote_reads.py`). On 2026-12-21 the
machine ran out of battery and slept from 20:24 to 20:28 CST. One read of HPRC's alignment never
moved again after the wake, with its connections open; it was stopped by hand and its step asked
again. The steps that read a remote alignment ask again when a request fails, and none gives up
on one that neither fails nor moves. The watch looks once a minute at this session's reads of a
remote alignment and stops one that was running across a sleep and has not moved for 5 minutes
since the wake, or any other after 45 minutes, which is longer than the data drive's own pauses.
It makes no call and reads no result.

**Files fetched beside the driver.** HPRC's annotation of HG01258 and HG02615 (satellites and
segmental duplications, 8 files, 37,477,863 and 38,237,715 bytes) on 2026-12-21 at 20:10 CST,
after the change above had reached GitHub and with the maintainer's word; each file has the MD5
that the server gives for it, and none has been used: neither sample has run. HPRC's nanopore
alignments were read by region for NA19240, HG00733 and HG02818, and its HiFi alignments once more
for the counts above; nothing of them is kept but tables and the alignments' indexes.

**A third fetch for NA19036, a step outside section 6.** On 2026-12-22 the driver stopped at
NA19036's check stage twice, after the first fetch (01:34 CST) and after the second (01:50): the
same two files of the HGSVC3 collection, one haplotype of the Verkko assembly and one of the
hifiasm assembly, did not match their published MD5, with another MD5 each time and the published
size both times. By section 6 the pilot stopped there and the maintainer was told. The cause was
read from the two files of the second fetch: each holds, once, 199 bytes of the server's own
error text (`ConnectionClosedException`, "Premature end of Content-Length delimited message
body") in the place of the file's bytes, at the byte that the numbers in the text give; every
other block of both files checks. The server had lost the connection to its own store in the
middle of an answer and written its error into the body, and the fetch went on from its byte
count. The maintainer's word, to "Let the pilot's driver go on with NA19036, using the two
checked copies?": "Yes, go on" (2026-12-22). The two files of the second fetch were moved aside
and are kept; copies fetched over one connection, each with its published MD5, were put in their
place; and the driver's check stage, unchanged, found all twelve of the sample's files to match
their published MD5 (08:27 CST) before anything of the sample was counted or run. The two files
of the first fetch had been removed to make the second.

### 2026-12-22: after results of the three named samples

What follows was added on 2026-12-22 after the three named samples had finished their declared
stages (NA19036 at 10:43 CST) and after the comparisons of section 3.2 had been computed for them
with the declared script. It was written from 12:08 to 12:19 CST, while HG01258's reads were being
counted and no result of the fourth or the fifth sample existed, but for one paragraph, which gives
its own time. As in the entry above, none of it changes a rule, a threshold, a prediction, a
declared script or a declared table, and none of it is a declared number.

**What the sample's own reads hold where the other assemblies differ from the release**
(`discordances_by_the_reads.py`). The comparison "2 loss" of section 3.2, of the surplus copies of
5 kb and more that both other assemblies lack, those that the package finds, did not hold on any
of the three named samples: 42 of 52, 87 of 114 and 43 of 82, against the 117 of 127 predicted. The
verdicts stand as they are. The script was written to see what the missed ones are: errors that
the package does not call, or places where both other assemblies are wrong. For every assessable
discordance of 5 kb and more it takes, from the windows that the scored run keeps, the sample's
short reads over the release's copies (1 where the reads hold what the release holds), sets beside
it the other assemblies' copies over the release's, and says where the reads lie between the two:
"the other assemblies' number" up to a quarter of the way to the release's, "the release's number"
from three quarters, "between" otherwise, and "beyond" one of them where the reads lie outside the
two by more than half the distance between them. It also says whether one of the package's own
copy-number segments of that direction, issue or anomaly of depth, covers half of the discordance.
The bounds were fixed on the three samples' tables. Seen on them when the script was written: at
the 248 assessable discordances of that kind the reads hold the other assemblies' number, or still
fewer copies, at 206, lie between at 39 and hold the release's number at 3; of the 76 that the
package missed, at 58, 15 and 3. A discordance is no finding by itself: the scorer marks every
stretch whose k-mers the other assemblies hold at another number, the copy that is surplus and the
copies that are not, so that neither the number of discordances nor their bases is that of errors.

**The script was brought in line with the record of 2026-11-14** (13:07 to 13:15 CST, after
HG01258's scored run had finished at 13:05:47; nothing of that sample was read for it, and its
discordances cannot exist before its second judge, which had not run). The record of the held-out
test on NA19240 had looked at her twelve missed discordances in the same way, with the same two
ratios (`../2026-11-14_na19240_heldout/after.py`, `after_missed_summary.tsv`,
`after_reads_as_referee.tsv`). Three things follow that record now. The depth of one copy is the
run's own, from its summary, where the script first took the first estimate that the windows' file
holds, which is up to 1.3% lower. Two columns go by that record's rules: to which of the two the
reads are nearer, by the midpoint, and the kind of the package's own segments, of either direction,
that covers most of the discordance, with "no segment" under a tenth. Run on the rehearsal's run of
NA19240, the script gives that record's two tables row for row, counts, bases and medians. With
the run's own depth the counts of the paragraph above are, as the script stands: 209, 36 and 3 at
the 248, and 59, 14 and 3 at the 76 missed. By that record's rules the reads are nearer to the
other assemblies at 236 of the 248 and at 68 of the 76 missed, and at the 76 missed the package
holds a segment judged a change of depth at 40, an irregular one at 22, an ambiguous one at 5, a
change of copies at 2, and no segment at 7. It makes no issue of the first two kinds.

**The immunoglobulin loci are named for a discordance** (the same script). The samples are B-cell
lines. In the three immunoglobulin loci a B cell removes DNA when it rearranges them, and the
cells of a line need not all carry one rearrangement, so that a difference there between
assemblies, or between an assembly and the reads, is no plain error of an assembly. A discordance
is said to lie in a locus when half or more of it aligns inside the locus on GRCh38 (the reference
that the pilot already holds; minimap2 2.30 with `-x asm20`, alignments of 1 kb or more at 95%
identity or more; the loci by NCBI Gene on GRCh38.p14: IGK, chromosome 2, 88,857,361 to 90,235,368;
IGH, chromosome 14, 105,586,437 to 106,879,844; IGL, chromosome 22, 22,026,076 to 22,922,913).
This was added when NA19036's largest missed discordances were seen to lie where those loci are.
Seen then: 43 of NA19036's 82 assessable discordances of that kind lie in a locus, and the package
found 9 of the 43; outside the loci it found 34 of 39. Seven sequences of its release of under
1 Mb, 2.6 Mb together, carry such discordances and lie in a locus over their whole length. None of
HG00733's 52 or HG02818's 114 lies in a locus. So the loci account for what NA19036 falls short by
beyond the other two samples, and not for the shortfall: outside the loci the three samples
together are 163 of 205, which by the test of section 3 still does not hold (p = 0.0013), and
NA19036 alone is 34 of 39 (p = 0.26). The lists do not name the loci; of the 2,704 listed places of the
three samples 17 lie in one by the same measure on the place and 5 kb either side, counted once by
hand and by no script of this folder.

**The nanopore reads' answers are counted by a script** (`nanopore_as_a_second_witness.py`). The
entry above says that a nanopore answer is a second witness where the HiFi reads answer and none
where they do not, from one table of NA19240. For the pilot samples the counts behind that were
first made by hand. The script makes them, the same way for each sample: the nanopore reads'
answers at every place asked by the HiFi reads' answer; at places whose sequence is taken as real
because a parent's reads or both other assemblies hold its k-mers, where the HiFi reads carry them
and where the HiFi reads cannot say; at the listed wrong bases; and at the places of the table of
what only part of the long reads hold; each also by what lies around the place. The break-down by
what lies around was added on NA19036's table: of its 40 places taken as real at which the HiFi
reads cannot say, 32 are in telomere repeats, so that its own table says little of other
sequence. On HG02818 the sentence above does not rest on telomere repeats: where a parent's reads
hold the k-mers and the HiFi reads cannot say, in neither a repeat nor a run of one base, the
nanopore reads carry them at 5 places, do not at 9 and cannot say at 4; where the HiFi reads carry
them, at 137 of 139. A listed place is matched to the place asked by its first base, since the
scored run and the run with long reads give a place's end differently.

**A chosen sample's other assembly as a witness** (`parents_as_a_witness.py`, `after_a_sample.py`;
14:02 to 14:05 CST, after HG01258 had finished its declared stages at 14:00 and its declared tables
had been made and read as a preview, and before a list of it existed). A named sample's two HGSVC3
assemblies are a witness at every place asked of the long reads, because they are in its scored
run or in the scan made for its scoring. A chosen sample's other assemblies are in the second
judge's scan only, which that script removes when it has scored. So that a chosen sample's listed
wrong bases have that witness as well, the scan is kept until the witness step has read it, and
the step sets beside the parents what those other assemblies hold of which `judges.tsv` says that
they can judge bases. That table was written on 2026-12-21, before any sample ran: for HG01258 it
names one assembly, of other HiFi reads (`hifi_trio`), and for HG02615 none, whose table of
witnesses then says that it has no such witness. The two scans are of the same release and the
same reads of the sample, and the step stops if a place has another number of unread k-mers in the
second. For HG01258 the scan was kept by writing the second judge's own marker of its last step
before that step ran (14:02), the script being under way without `--keep-track`.

**Words of one table** (`nanopore_as_a_second_witness.py`; 16:28 CST, after HG01258's table had been
read). The script said "both other assemblies" where the table of witnesses holds every other
assembly asked: two of a named sample, one of HG01258. It now says "the other assemblies". No
count changes; the tables of the four samples were made again with the new words.

**A script that copies tables** (`record_tables.py`; 16:57 CST). The declared script copies the
declared tables into the record. The tables of what this section added lie in each sample's
folder on the drive; this script copies them beside the record as they are and lists them with
their checksums. It computes nothing and stops if a table holds a local path.

**A count corrected** (17:55 CST, when the record of part 1 was written). The paragraph on the
immunoglobulin loci above says that 17 of the 2,704 listed places of the three named samples lie
in a locus. The 2,704 are the rows that the three lists mark as listed, and they include the 250
alleles that stand beside the lists as carried by part of the cells (14 of HG00733 and 236 of
HG02818). The three lists hold 2,454 places, and all 17 are among them.

### 2026-12-22: after the results of all five samples, and a review of the method

Written from 21:13 to 21:50 CST on 2026-12-22. By then every sample of part 1 had finished its
declared stages (the last at 17:22), every table of part 1 had been read, and the record of part 1
had been written and not committed. Nothing below is a declared number, changes a call, or takes
a place on or off a list.

**What led to it.** The maintainer had a review of the method made in another session on
2026-12-22. At about 18:45 CST the session that started the pilot passed on five of its findings,
all on the lists and on the words of the record: the rows for missing alleles, a pattern of a
change in part of the cells on NA19036, the package's sentence at a wrong base, that a list is no
count, and that "at no call of HPRC" was said of two files. At about 20:30 it passed on its
recount of the review's comparison of the three named samples' lists with four further files of
HPRC's calls. The pilot's session read neither the review's report nor its notes, which speak of
drawn samples (section 5). It checked the numbers passed on from the tables of part 1 and from the
review's copies of the call files, which lie on the data drive. The maintainer's word for the
changes below was given at about 21:10 CST.

**The listed places beside every run of HPRC's calls** (`hprcs_call_sets.py`; the files fetched
from 21:22:38 to 21:23:04, the tables last made at 21:36). The list holds the calls of the two
files that HPRC's index of release 2 names for a sample: the conservative track of Flagger v1.2.0
and NucFlag v0.3.3, on the HiFi reads. HPRC's bucket holds seven runs of Flagger v1.2.0 and v1.2.1
and of NucFlag v0.3.3 and v1.0.0-a2 for each of the five samples, and for four of them runs of
Flagger v1.1.0, an earlier version, which are left out. The script's `fetch` lists the bucket and
takes, for a sample whose scored run
is done, the files of the six tracks that the list did not compare (every call of Flagger v1.2.0
on the HiFi and on the nanopore reads, Flagger v1.2.1 on both, NucFlag v1.0.0-a2 on both) and the
files of NucFlag v0.3.3 that were issued a second time: 50 files of the five samples, 17,485,027
bytes, each with the size and the MD5 that the bucket lists. The 15 of them that the review had
fetched are the same by MD5. Its `count` sets every listed place beside all eight tracks, by three
rules for a call at a place (the list's own, overlap with the row; a call up to one base away; a
call up to 30 bases away), and writes the tables that the script's head names.

What was known when its rules were fixed: the three rules, and that the two labels of a possibly
heterozygous site are kept apart from the other labels, were fixed on the three named samples'
numbers as they were passed on, before the two chosen samples were counted. The sorting by the
kind of change and the table of moved places were written with them. The bound of 1,000 bases for
a call that names a place and not a region, and the table of the runs' own calls, were added after
the first tables of all five samples had been read.

For the three named samples the script gives the numbers that were passed on, which were of six
of the eight tracks. Wrong bases at a call of the two runs that the list compared, of other runs
only and of no run: 632, 275 and 369 by the list's own rule. Alleles, each counted once: 52, 242
and 381 by the list's own rule; 56, 368 and 251 with a call up to one base away; 57, 376 and 242
with a call up to 30 bases away. The two tracks more (every call of Flagger v1.2.0 on the HiFi
reads, NucFlag v1.0.0-a2 on the nanopore reads) change none of these numbers.

**A wrong base says what the long reads of its sheet hold** (`the_list.py --evidence`;
`after_a_sample.py`, step `counted`; made for the five samples from 21:29:07 to 21:29:15). The
package's sentence at a wrong base of the run with long reads, "in no short read and in no long
read", is its rule and no count: its engine keeps a k-mer that it met in one long read as absent.
The list's column `the_long_reads_here`, which was empty at a wrong base, now holds what the sheet
of the place counted: the long reads over the place, those that hold something else and those
that hold the release's sequence. The sheets are drawn from the list, so the list is made first
without this and, as the last step for a sample, once more with it. The seven lists of the five
samples (two samples have one of the declared run's places and one of the second pass) were made
again and compared with those before: every column but this one is the same in every row, this
column is the same in every row that is no wrong base, and the `.bed` file and the two tables of
counts are the same byte for byte. `evidence_sheet.py` prints the line of the declared check for
an allele's k-mers at a missing allele only, where it had printed any text of that column.

**The faults of the rows for missing alleles are counted** (`missing_alleles_by_their_places.py`;
21:31, its tables last made at 21:45). An allele a row, with every place it is named at and the
long reads there, from the list's own column, and the counts: the rows and the alleles they stand
for; the rows at which more long reads hold the release's sequence than the allele; the alleles
that long reads hold at one place only where two or more hold the allele and two or more the
release's sequence, with how the long reads at that place are split; and, for every exchanged
base that the sheets wrote for a listed place of a missing allele, where it lies by the row. The
bound of two reads is that of the count passed on. That count took the pattern for a change in
part of the cells. The split was added here when the first tables had been read: where nearly all
long reads at the place hold the allele, an error of the release with a few reads of the other
haplotype fits as well, and the record says so. For NA19036 the script gives
114 of 180 alleles with that pattern and 77 of the 126 rows at which nearly all long reads hold
the allele, and for the three named samples 295 exchanged bases inside their row, 95 on the base
before its start, 68 on the base at its end and 8 further away: the numbers that were passed on.

**The tables are copied** by `record_tables.py`, which names the new ones and the log of the
fetch.

**What is not done.** The rows for missing alleles are as they were. Making them anew, an allele a
row with its position from the correction and the alleles with the pattern set apart, is a
follow-up (`PLAN.md`).

### 2026-12-24: the rows for missing alleles, an allele a row

Written from 18:31 to 18:32 CST on 2026-12-24, before any row was made by it, and not pushed before
the rows were made: for its time there is the local clock and no outside witness. By then the
record of part 1 was on GitHub (commit `3be8fcb`, at 2026-12-24T23:31:39Z by GitHub's activity
record, and on main from 23:41:42Z), every table of part 1 had been read, and the faults of the
rows for missing alleles had been counted (the entry above; the record of part 1, "Known faults of
the lists"). The maintainer's word for making the rows anew was given at about 18:21 CST. The rule
below is therefore written on the results of the five samples of part 1 and is held out for none
of them. No drawn sample had been run, and the pilot had fetched and opened nothing of one.
Nothing below is a declared number or changes a declared table. The first lists stay as they are,
beside the new ones.

**What was looked at before the rule was fixed.** The tables of part 1 as the record holds them
(`part1/afterwards/`), and no read anew. An allele is named at one, two or four places. No allele
has a listed place with the label `part_of_cells` beside a listed place without it. For the 1,522
listed rows it was counted how many positions the sheets wrote for each, and how far these lie
from the row: none for 339 rows, a position in the row or on the base before or after it for
1,151, and only positions further away for 32. Of the 1,229 positions written, 1,169 lie in the
row or on the base beside it and 60 further away. The new script's table of counts gives these
numbers (`SAMPLE.missing_alleles.counts.tsv`).

**What is made** (`an_allele_a_row.py`; `after_a_sample.py`, a last step `alleles`). A new list,
in which a missing allele is one row. It is made from the first list of a sample, as the step
`counted` left it, from the table of corrections of its sheets, and from the two call files of
HPRC that the list compares. Nothing else is read: no read, and no sheet is drawn anew. Every row
of another kind is the first list's row, unchanged but for the number of its group, which is
counted over the places of the new list.

**An allele** is the rows of the first list's table that carry one allele's number (`event`),
listed or not.

**Where an allele's row lies.** At one of its places: among the places where the first list has it
as listed, the one at which the long reads hold it most strongly. Most strongly goes by the group
of the declared check at the place (nearly all of the long reads hold the allele, before about
half, before a minority), then by the number of long reads that hold the allele, then by the
fewer that hold the release's sequence, then by the order of the first list's table. The other
places are named in the row, each with what the long reads hold there, and the row's words say
when long reads hold the allele at more places than one.

**Its position** is taken from the table of corrections and not from the gap between the reads'
flanks, which can lie one base beside the base (the entry above). The sheet of a place writes
every position of the stretch drawn at which a quarter or more of the long reads, and two at
least, hold something else than the release. The allele's positions are those that the sheet of
the row's place wrote in the first list's row or on the base before or after it, and the new row
runs from the first of them to the last. Where the sheet wrote positions only further away, none
is taken for the allele's: the first list's row stands, and the table of alleles names the
nearest with its distance. The aligner may put a change of length in a repeat some bases aside,
and a change that lies apart may be another one. Where the sheet wrote no position, the first
list's row stands as well. A column says which of the three it is.

**Where an allele goes.** By the first of these that holds:

1. *No place of it is listed in the first list.* It stays out, with the first list's reason.
2. *Every place where the first list has it as listed carries the label `part_of_cells`.* Beside
   the list as before, now an allele a row. The exception of 2026-12-22, a labelled allele at a
   place where long reads hold it and none the release's sequence, is the first list's and is
   kept.
3. *The pattern of the entry above.* Over all the places it is named at, long reads hold it at one
   place only, and there two or more hold the allele and two or more the release's sequence. Not
   in the list. These alleles are written to a table of their own, with how the long reads at that
   place are split (nearly all, about half or a minority of them for the allele), and their
   positions are taken out of the table of corrections. The pattern proves no cause. It fits a
   change that part of the cells carry and reads of another copy of the sequence, and, where
   nearly all long reads hold the allele, an error of the release as well.
4. *At every place where it is listed, a minority of the long reads hold it.* Not in the list; it
   stays in the list's table with that reason.
5. *Otherwise* it is in the list, once.

The bounds are those already in use: the groups of the declared check (of the long reads that hold
either version, under a quarter is a minority and over three quarters nearly all; section 4.1),
and two reads for the pattern, as it was counted on 2026-12-22.

**The table of corrections** is written anew beside the new list. A position is left out when
every row of the first list that names it is a place of an allele with the pattern. Every other
position stays. Where a place of an allele names it, the position says which allele, whether its
place is the place of that allele's row, and whether it is taken as the allele's position; a
position at another place of an allele does not count as listed. A position that several rows
name is written under the first of them that the new list lists.

**What stays.** The first lists, their sheets and their tables of corrections are not changed or
removed. The new files go into folders of their own (`list_an_allele_a_row`, and
`list_every_place_an_allele_a_row` for a sample with a second pass). The record of part 1 keeps
its numbers, which are of the first lists, and gets the new ones beside them, dated.
`hprcs_call_sets.py count` is to be run on the new lists as it was run on the first.

**What was made, and when.** The rows were made for the five samples, seven lists in all, from
18:40:36 to 18:40:50 CST on 2026-12-24, by the step `alleles`. From 18:43:39 to 18:44:03 they were
made again, by the same commands, after seven rows had been added to the script's table of counts:
how a new row lies by the first list's row, and HPRC's calls of the two runs at the alleles in the
list. Of the 56 files, the seven tables of counts differ and the other 49 are the same byte for
byte; the files as first made are kept on the data drive. The rule was not changed after the first
row was made. The folders of the first lists and the two tables of their sheets hold the same 90
files with the same checksums as before. `hprcs_call_sets.py count` was run on the five new lists
of record at 18:44; run again on the first lists by the same command, it gives the tables of
2026-12-22 byte for byte. `record_tables.py` names the 50 new tables and copied them at 18:45.
