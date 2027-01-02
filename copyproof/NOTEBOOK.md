# copyproof notebook

A running log of what was tried, what was seen and what changed, newest entry first. The guide proposes; this log records what the data decided.

## Entry template

```
### YYYY-MM-DD: short title
Question:  what this was meant to answer (link the GUIDE section or decision, e.g. D2)
Run:       commands or script; inputs (ids from resources.tsv); tool versions; where outputs live (outside git if large)
Seen:      the numbers that matter, with units and denominators
Decision:  what changes in the plan, or "no change"
Next:      the next step
```

## Open decisions

| # | Decision (GUIDE §9) | Status | Decided in |
|---|---|---|---|
| D1 | Read source for copy number | short reads detect; long reads adjudicate by k-mer content (`--long-read-bam`). At a false join whose other haplotype is right they adjudicate by alignment instead, from the aligner's secondary records | h, k, q |
| D2 | k-mer size | 31 throughout; other sizes not tried | a |
| D3 | Coordinate frame | the release's own sequences; nothing is projected to a reference | a |
| D4 | Segmentation | HMM over 1-kb windows with additive and depth-factor states, then classification per segment with one shared regional factor | e, i, j |
| D5 | Negative-control denominator | fixed in g before the run; result 0.11% | g, h |
| D6 | Thresholds and score | rules with log-likelihood margins; changed on rungs 1 to 4, then frozen at commit 1465496 and tested on NA19240 with the scores fixed beforehand: all seven declared comparisons hold, without a truth genome. 0.1.0 ships these values, `min_seg_class` 20 and `margin` 3 among them. 0.1.1 adds a label for missing alleles that part of the cells carry and changes no value and no call. Every value and its origin: `docs/thresholds.md` | e, h, i, j, l, m, n, p, s, w, x, y |
| D7 | Non-trio assemblies | S1, S2 and S4 need no parents. S3 needs both, readable; it is specific for misplaced pieces and weak for switches under 50 kb, which S2 finds without parents | c, h, l, m |
| D8 | Reuse or build | built one engine (`cpk`) | a |
| D9 | Cost | measured: about 5 minutes to count 36x of FASTQ (30 from CRAM), 5 to 10 minutes per assembly after that when the disk keeps up. A scan ends by writing a 10- to 13-GB file; on the USB disk used here that step took 1 to 20 minutes | b, l, m, o |
| D10 | Change of course | not needed: 25 high-confidence issues per haplotype on a truth genome | h, j |

## Baselines to reproduce

These values come from the pilot work in this repository. M0 and M1 should reproduce them before anything new is built on them.

| What | Value | Source |
|---|---|---|
| HG01943 read copy number in the duplicated segment (k-mers; CRAM index) | 3.13; 3.05 | report F4; `kmer_cn_track.py`, `crai_cn.py` |
| HG01943 assembly copy number in 10-kb bins | 87 bins at CN 3, 17 at CN 2, 3 at CN 4 | report F4 |
| HG01943 junction 31-mers in HPRC R2 | 0 of 28 | `regression_tests.md`, R1 |
| HG01943 piece B hapmers, maternal vs paternal | 5,638 vs 0 | R1 |
| HG01943 joins spanned by any read | 0 of 4 | R2 (T1); report F4 |
| HG01943 junction reads ending at the two ends of the maternal copy | 31 and 30 | report F4 |
| R2 targets hit: HMM-Flagger HiFi, conservative / full | 0/5 / 2/5 | R2 |
| R2 targets hit: HMM-Flagger ONT, conservative / full | 0/5 / 2/5 | R2 |
| R2 targets hit: NucFlag | 2/5 | R2 |
| NucFlag genome-wide MISJOIN calls, HG01943 paternal / maternal | 1,054 (about 361 per Gb) / 1,220 | R2 |
| HG01103 junctions in the trio assembly FASTA / seen via the published BAM | 16 of 16 / 5 of 16 | R3, R4 |
| HG01103 lost segments: paternal/maternal haplotagged depth | 0.42–0.46 (kept segments 0.95–0.97) | R5 |
| Case driver run time at 2 threads | HG01943 9 min 48 s; HG01103 8 min 2 s | `regression_tests.md` |
| Known low-confidence intervals in hg002v1.1 | 3,172 intervals, 38.8 Mb | resources.tsv: `hg002_known_issues_v1.1` |
| Samples with both parents in NYGC 30x | HPRC R2 121 of 223; HGSVC3 30 of 63 | `../data/sample_overlap.tsv` |

## Log

How this log was kept: entry g was written before its experiment, as the guide asks for a decision that must not
follow the result. Entries a to f and h to l were written in the evening of the same day, from the working record
of the session, after the experiments they describe; their numbers were not all recomputed when they were written.
Entries m, n and o were written within the hour of their experiments. Entry p, like g, was written before its
experiment; what was added to it afterwards is marked with the time. Entry s, its result, was written within the
hour of the runs. Entry t was written within the hour of its tables, which were made from finished runs.
Entry u fixed how its placements are sorted before any long read was searched and gives the time; the rest of
it was written within the hour of its tables. Entry v reports no experiment: it lists what was open when work
stopped for a review. Entry w records a decision and the changes made with it, and was written on the day,
before they were committed. Entry x does the same for the label of 0.1.1; its counts are from stored tables of
finished runs and were written within the hour of the tabulation. Entry y, like g and p, was written before the
runs it declares; the rehearsal it reports was made on the same day, on people that had been run before, and
was written within the hour of its last table. Entry z was written with the record of part 1, from that record's
tables. Entry aa was written within the hour of its tables; its rule had been written into the pilot's
pre-registration before a row was made, by the local clock.
The experiment folders are regenerated from the run directories by the scripts named in each, and are the
reference where a number here and a number there differ.

### 2026-12-24 (aa): the rows for missing alleles of part 1, an allele a row

Note:      a follow-up of entry z, made from the tables of part 1 and from no read. The rule is in section 7 of
           the pilot's pre-registration, in the entry of 2026-12-24, and was written before a row was made by
           it. It is written on the results of the five samples and is held out for none of them. Every
           number here is in the record of part 1 (`experiments/2026-12-07_pilot_scan/README.md`, section 1,
           "The rows for missing alleles, an allele a row") and in the tables it names.
Question:  what do the lists of part 1 hold of missing alleles when an allele is named once, at the place its
           long reads point to and at the base that the long reads' alignment gives, and when the alleles
           with the pattern of a change in part of the cells are set apart?
Run:       `experiments/2026-12-07_pilot_scan/an_allele_a_row.py`, as the last step (`alleles`) of
           `after_a_sample.py`, for the five samples on 2026-12-24 from 18:40 CST; then `hprcs_call_sets.py
           count` on the new lists. Inputs: each sample's first list and the table of corrections of its
           sheets, on the data drive, and HPRC's call files as fetched on 2026-12-22. The first lists are
           unchanged, byte for byte. Tables in `part1/afterwards/` (`...an_allele_a_row...` and
           `SAMPLE.missing_alleles...`).
Seen:      The 1,522 rows of the first lists are 959 alleles. 708 are in the new lists, a row each. 240 have
           the pattern (long reads hold the allele at one place only, where two or more hold it and two or
           more the release's sequence) and are in a table of their own, 114 of them of NA19036. 11 were
           listed only where a minority of the long reads hold them and are no longer listed. The 371
           labelled alleles stay beside the list, a row each where they were 403 rows. The new lists hold
           2,747 places in 2,715 findings, where the first held 3,561 in 2,966.
           For 690 of the 708 the position is the one that the sheet of the place wrote: an exchanged base
           at 264, more bases than the release has at 341, fewer at 79, several positions at 6. 635 rows
           are not the first list's row.
           At the row of 397 nearly all long reads hold the allele, at 155 of them none the release's
           sequence. At 311 about half do, and at 78 more long reads hold the release's sequence than the
           allele. Long reads hold 573 of the 708 at two places or more, of which the pattern says nothing.
           Beside the seven runs of HPRC's tools, by the list's own rule: 391 of the 708 at no call (386
           with a call one base away counted, 379 up to 30 bases), where the first lists gave 576, 413 and
           402 of 959. Of the 396 alleles at which a release is one base too long or too short, 373 lie at
           no call. Every one of the 266 with an exchanged base lies at a call, 193 of them at a label of a
           possibly heterozygous site alone.
Decision:  none on a rule of the package or on a threshold. Both lists stand: the first as the record of
           part 1 has them, the new ones beside them.
Next:      the maintainer's decisions of entry z, which stand. For the package, after the pilot: that it
           names an allele once and at its base.

### 2026-12-22 (z): the pilot scan, part 1: five samples

Note:      the result of part 1 of the pilot that entry y fixed. The record is
           `experiments/2026-12-07_pilot_scan/README.md`; every number here is in a table that it names.
           Part 2, the seventeen drawn samples, has not run. What was added after results had been seen is
           marked as such in the record and dated in section 7 of the pre-registration.
Question:  entry y's: do the thresholds of commit 1465496 and the label of 0.1.1 hold on people they were not
           made or tested on, what does a release hold that its own reads do not support, and what do the
           release's own long reads hold there?
Run:       `scripts/run_pilot.py` at the tag `copyproof-0.1.1`, one sample at a time, every stage but the
           last: HG00733, HG02818 and NA19036 (named), then HG01258 and HG02615 (chosen on 2026-12-21 for
           their assemblies from other reads, in the place of the first two of the draw). From
           2026-12-21, 15:15 CST, to 2026-12-22, 17:22. Then, for each sample, the scripts that section 7
           names: the list and its sheets, the witnesses of a wrong base, the long reads read by read,
           the nanopore reads, and for the two chosen samples the second judge. Tables in
           `part1/declared/` (`tables.py pilot`) and `part1/afterwards/` (`record_tables.py`); the large
           files are on the data drive, and nothing of a sample has been cleaned.
Seen:      Declared (pre-registration, section 3).
           3.2, on the three named samples: 17 of the 20 verdicts hold. The three that do not are one
           comparison on each sample, the surplus copies of 5 kb and more that both other assemblies lack:
           42 of 52, 87 of 114 and 43 of 82 found, together 172 of 248 against 117 of 127 predicted.
           3.3, the label: 351 of 421 labelled events held beside the release's sequence, against 694 of
           698: does not hold. On HG00733 no long read holds the allele at 48 of 61 labelled events.
           3.4, the phase audit on the two Verkko assemblies: all four verdicts hold (4 of 4 and 69 of
           69; 37 of 42 and 147 of 147).
           3.1: no estimate, since part 1 as run holds no drawn sample.
           4.1: the long reads show 91% of the missing alleles they can answer, 94% of the surplus
           copies, 82% of the wrong bases, 72% of the collapses and 53% of the missing stretches of a
           haplotype; at 570 control windows of ordinary sequence they show a copy change at none.
           The lists: 3,561 places in 2,966 findings on the five releases. They are examples that met
           the method's rules, not a count of a release's errors. Of 1,822 wrong bases, 480 pass every
           witness that their sample has. The 1,522 rows for alleles that a release lacks stand for 959
           alleles, and a review of the method on 2026-12-22 found faults in them, which the record
           counts: at 648 rows more long reads hold the release's sequence than the allele, and 240
           alleles have the pattern of a change in part of the cells, 114 of them on NA19036, which has
           no parents.
           Looked at afterwards, beside seven runs of Flagger and NucFlag from HPRC's bucket, where
           the lists had compared two: of the 853 wrong bases at which a release is one base too long
           or too short, 557 lie at no call of any run and 39 at a call of 1,000 bases or fewer; of
           the 969 others, 37 and 825. Of the 480 best supported, 212 lie at no call, and 211 of
           those are of that kind.
           Looked at afterwards: of the 76 missed surplus copies the sample's own short reads hold the
           other assemblies' number at 59, and the package holds a segment of its own at 69, kept as an
           anomaly of depth at 62. NA19036's further shortfall is its immunoglobulin loci (43 of its 82
           stretches; outside them 34 of 39 found). HG00733's release holds 954 bases that about half
           of its HiFi reads hold and none of its short reads; the other four releases hold 16 to 32.
Decision:  none on a rule or a threshold: the pilot decides nothing about them, and the verdicts stand as
           they are. Whether part 2 runs is the maintainer's decision.
Next:      the maintainer's decisions on part 2, on who makes the blind review of 4.2, and on what is
           removed from the data drive. Owed by the record: the review's sheet, and the two tables of the
           overlap with HPRC's calls. Owed by the lists: the rows for missing alleles made anew, an
           allele a row. For the package, after the pilot: the surplus copies that it sees
           and keeps as anomalies of depth, the label's use of the long reads, and the follow-ups of the
           plan.

### 2026-12-07 (y): a pilot scan of 20 release-2 samples, fixed before the first run; its rehearsal

Note:      written on the day, before the pre-registration was committed and before any read, assembly or
           quality-control file of a pilot sample was downloaded or opened. This entry names what is fixed
           and where; it reports no result of the pilot. The rehearsal it reports was made on people that
           had been run before, and every number of it is in-sample.
           Brought up to date on 2026-12-08, before it was committed with the pre-registration: by then
           the count of entry s had been corrected in a change of its own (149e628, merged as 0869c9a),
           which also brought 11 tests. The lines on the tests, on that count and under Next say so.
           Added on 2026-12-21: the maintainer allowed part 1 with its downloads and, before any pilot
           sample was run, changed its fourth and fifth samples to HG01258 and HG02615, which have
           assemblies from other reads. The two drawn samples they replace, HG01175 and HG01109, open
           part 2. Section 7 of the pre-registration records the change and what it does to the declared
           numbers, and four outputs added without a prediction: the two samples' other assemblies as a
           second judge, a card for every high-confidence issue, per release the list of places that its
           own reads do not support, and sheets of the long reads at those places. No rule, threshold or
           prediction changed, and no declared script or table; the pre-registration and the plan have
           dated additions. HG00733's download began that day at 15:15 CST. The Decision below stands as
           written for everything else. The same day, before any result of a pilot sample existed, the
           maintainer had the method reviewed as built and its findings acted on before the first
           report: the list names every finding once and where its own reads point, nothing is
           cleaned during part 1, two checks stand beside the driver, and a second pass asks the long
           reads at every qualifying place (section 7, "after a review of the method"). The faults
           found in the package are listed in the plan for a later version.
           Added on 2026-12-22: after results of the first two samples had been seen, section 7 has an
           entry more. The nanopore trial ran on NA19240 and is reported there, with the control that
           limits it to a second witness where the HiFi reads answer. Two tables are added per sample
           without a prediction: the witnesses of each listed wrong base side by side, and what only
           part of a release's long reads hold. The list names telomere repeats, lists a labelled
           allele where no long read holds the release's sequence, and gives a sample without parents
           its other assemblies as a witness. No rule, threshold or prediction changed, and no declared
           script or table. The result of part 1 comes with its record.
Question:  the third step of the review (`UPDATE_2026-11-16.md`; D6, D9): do the thresholds of commit 1465496
           and the label of 0.1.1 hold on people they were not made or tested on, how many issues of each
           class does a release carry, and what do the release's own long reads hold at them?
Run:       none on a pilot sample. `experiments/2026-12-07_pilot_scan/`: `PREREGISTRATION.md` (what is
           declared), `PLAN.md` (how it is run), `draw.py` (the draw), `predictions.tsv` (every declared
           number with its source), `adjudicate.py`, `complete_fetches.py`, `review.py`, `tables.py`,
           `scripts/run_pilot.py` (the driver), `tests/test_pilot.py`. The code under test is the tag
           `copyproof-0.1.1` (425f397); nothing under `src/` or `engine/` changes. The rehearsal: the driver
           on NA19240 as a named sample and on HG01943 as a drawn one, with HG01943's reads counted again,
           and `adjudicate.py` on the truth genome with and without planted errors (`rehearsal.py DATA
           --trials --databases`; tables in `rehearsal/`). `cargo test --release --locked` in `engine/` and
           `python -m pytest -rs` (Rust 1.93.0, Python 3.14.6 on macOS, minimap2 2.30, samtools 1.22.1).
Seen:      16 engine tests and 69 Python tests pass, none skipped: the 57 of `main` and 12 for the pilot's
           scripts (58 on 7 December, when `main` had 46). The engine built from the tag is the binary of
           every earlier run, by SHA-256.
           Both people give back their stored runs: the 95 numbers that an earlier record gives for them
           come out the same. NA19240: the scored run's 2,438 issues are the same calls, and the seven
           numbers of entry s are 46 of 81, 2 of 14, 64 of 76, 47 of 48, 28 of 31, 41 of 43 and 8 of 12.
           HG01943: 2,737 issues with long reads, the same calls as on 13 November, and 535 of 1,085
           high-confidence missing alleles labelled, as in entry x.
           A request to the alignment file that fails is not asked again by the package, and the issue
           list then depends on which requests failed: 10 of 3,082 places on NA19240 in the rehearsal, 3
           others in the stored run of entry s, and 1 of 2,235 in HG01943's stored run. The driver now
           asks again from outside the package and has the issue list made from the completed table. With
           every request answered, NA19240's run with long reads has 2,971 issues: the 2,970 of the
           stored run and one high-confidence `BASE_ERROR` more. The count 2,970 in the record of entry s
           was therefore one short. The record was corrected on 8 December, apart from this change, with
           the run made again by the frozen code of the test: the same issue at the same place (entry s,
           note). The seven comparisons and every count of the scored run are of the run without long
           reads and are untouched by it.
           Two counts of one read file are not the same k-mer for k-mer: 143 to 235 of some 680 million
           k-mers differ between the counts of 13 November (6 threads) and of the rehearsal (10), by one
           in their count or by being kept in one database only. No issue changed.
           The long-read check, where the answer is known. Copies: with one measure of one copy it showed
           30 of the 49 copy-number issues of the truth genome's own run. A second measure, the depth of
           the locus, was added; with both it shows none of the 49, and 32 of 40 at planted errors. On
           NA19240 it shows 36 of the 46 issues that both HGSVC3 assemblies confirm and 1 of the 6 that
           neither does. For a collapse "not shown" is frequent and has not gone with a contradicted
           call: 4 of 12 on NA19240, all confirmed by another assembly, and 20 of 36 on HG01943. Missing
           haplotypes: all 30 at planted deletions or overwritten stretches are shown; of 21 on the truth
           genome's own run 3 are shown, 15 are not, and 3 are "cannot say". Missing alleles on the truth
           genome: at 42 of 62 a minority or about half of the long reads hold the allele, so "shown"
           does not say that a release is wrong. Base errors: 60 of 76 are "cannot say" on NA19240, where
           the long reads count 17 per copy, and 9 of 42 on HG01943, where they count 32. Of the control
           windows taken as calls, none of 124 and none of 89 is shown.
           Time: HG01943 took 1.9 hours as a drawn sample, without its downloads; counting a 30x CRAM
           took 12 minutes with nothing else on the drive. From the measured stages, part 1 (five
           samples, 218 GiB of downloads) is put at 15 to 20 hours and part 2 (fifteen samples, 686 GiB)
           at 38 to 49.
Decision:  D6. Twenty samples: HG00733, HG02818 and NA19036, which have HGSVC3 assemblies, and 17 drawn by
           hash (seed 20261207) from the 117 other release-2 samples with both parents in the NYGC 30x set.
           Two parts: the first five of the fixed order, then the other fifteen on the maintainer's word.
           Declared: an estimate per class and haplotype from the drawn samples; the seven comparisons of
           entry p on the three named samples, by the rule of entry p; the label's 694 of 698; the phase
           audit on two Verkko assemblies phased without the parents. The release's own long reads are asked
           at every high-confidence issue by rules fixed beforehand, and a blind review of at most 136
           cards calibrates them. HPRC's own calls of a pilot sample are not opened before its scored run is
           done. The checksums of every declared file are in `prereg.sha256`; the block that counts is
           added at the push, with GitHub's time for it.
Next:      the push, on the maintainer's word of 8 December; then part 1, whose downloads need the
           maintainer's word as well. The follow-ups that the rehearsal left are listed in `PLAN.md`.

### 2026-12-04 (x): a label for missing alleles that part of the cells carry (0.1.1)

Note:      written on the day, with the changes it describes and before they were committed. No run was made
           again: the tabulation makes the calls again from the stored tables of finished runs. HG002, HG01943
           and NA19240 had all been looked at for this question (entries t and u), and the terms of the rule
           come from them. Every count below is in-sample, and none was predicted before it was seen.
           Added on 2026-12-07, after the commit (46849b6) and its runs on GitHub. By GitHub's record the
           commit was pushed at 13:18:31 UTC on 2026-12-05 and merged at 13:25:41 UTC as 425f397, which
           carries the tag `copyproof-0.1.1`. The workflow passed on the pull request and on `main`: 16 engine
           tests and 46 Python tests, none skipped. The landing page and the README of the repository root,
           named below as not changed, were brought up to date on 2026-12-07.
Question:  the second step of the review (`UPDATE_2026-11-16.md`; D6): a rule that labels missing alleles that
           part of the cells carry. Which terms, what the label is in the outputs, which version carries it,
           and what it marks in the finished runs.
Run:       first a proposal, written from the committed tables of the records of entries t and u while the
           data drive was not connected: the rule with each term, the outputs, the version, the tests and
           what the rule cannot label. It was agreed to with one change (under Decision). Then the code, its
           tests, and `experiments/2026-12-04_part_of_cells_label/tables.py DATA OUT`, 2 s. That script makes
           the issues of the missing-k-mer channel again from the stored tables of six finished runs (the
           four of entry t and the two with planted errors), with `issues_from_missing` of this source and
           with the same function of 0.1.0, read from commit c45117e, and sets the label beside the long-read
           groups of entry u's record. `cargo test --release --locked` in `engine/` and `python -m pytest -rs`
           (Rust 1.93.0, Python 3.14.6 on macOS, minimap2 2.30, samtools 1.22.1).
Seen:      16 engine tests and 46 Python tests pass, none skipped: the 40 of `main` and six for the label.
           The calls of 0.1.0 are unchanged. The channel's issues number 8,168 in the six runs. Each is in its
           run's stored issue list with the same call and role, and the eight columns of a call are the same
           under both functions in all of them. Summary and evidence are the same too, except at the missing
           alleles with no k-mer in either parent's reads (86, 40, 732 and 1,185 in the four audited runs),
           where both are longer and begin with what 0.1.0 writes.
           Labelled, of the strong placements in neither parent's reads as entry t counts them: 60 of 71 on
           `hprc_year2`, 32 of 34 on the truth genome, 535 of 545 on HG01943 and 884 of 922 on NA19240; of the
           weak ones 12 of 17, 6 of 8, 191 of 197 and 283 of 298. In a parent's reads: none of 2,972 strong
           and 1,014 weak placements, and none of the 4,677 strong and 547 weak ones that planted errors made.
           Beside the long reads of the two releases: 712 of the 736 events are labelled (441 of 460, 271 of
           276). Of the 712 the long reads hold the allele beside the release's sequence at 694; at 2 nearly
           all hold it, at 2 none does, and 14 have too few reads. Of the 716 events that the long reads
           hold beside the release's sequence, 694 are labelled.
           The 24 events not labelled: 6 have a k-mer in a parent's reads, all on NA19240 (the long reads:
           about half at 4, none at 1, too few at 1); 8 are read at one copy or more (the long reads hold the
           allele beside the release's sequence at all 8); 10 lie inside a missing haplotype.
           The read count by itself separates nothing. Of the strong placements in a parent's reads, 470 of
           925, 39 of 40, 570 of 1,156 and 414 of 851 are read below one copy, and so are 967 of 2,019 and
           1,242 of 2,658 that planted errors made. The term takes out 29 strong placements with no k-mer in
           either parent (11, 2, 4 and 12), read at 1.03 to 1.39 copies. On `hprc_year2` the truth genome
           holds all 11 of them, and 40 of the 60 that are labelled.
           In the issue lists, high-confidence `MISSING_ALLELE` issues with the label: 60 of 734, 32 of 62,
           535 of 1,085 and 884 of 1,258; of all issues of a list 72 of 1,442, 38 of 434, 726 of 2,737 and
           1,167 of 2,438.
Decision:  D6: 0.1.1 adds the label and changes no value and no call. A `MISSING_ALLELE` that is an issue of its
           own is labelled `part_of_cells` when (a) no tracked k-mer of it is in either parent's reads and
           (b) its read count is below the depth of one copy as `summary.json` gives it. The label is a
           last column of `issues.tsv`. Labelled issues stay in the list, in `issues.bed` and in the counts
           of `summary.json`, which counts them once more under `part_of_cells`. Text is added behind the
           summary and the evidence of a missing allele in neither parent's reads, and nothing before it
           changes. Without both parents' reads the rule does not apply.
           What was chosen, and against what. (a) is the test of the freeze's sentence and of one-sided
           sequence, not the "under half in each" of entries t and u: one test for sentence and label, no
           new number, and it errs towards not labelling. It costs 11 strong placements of NA19240. (b) has
           the factor 1, which is the phrase "below one copy", not 0.8, the lower quartile of one-copy
           placements: of the strong placements in neither parent's reads 60, 32, 541 and 910 are read
           below one copy, and 54, 24, 509 and 798 below 0.8 of it. A column, not a class or a role:
           either would change the class or the role of calls that 0.1.0 makes. 0.1.1, not 0.2: no call
           changes, and the review keeps 0.2 for the long-read audit.
           The proposal had a third term: where long reads are given, sort each event as entry u's block
           does, label it when a minority or about half of them hold the allele, and not when nearly all or
           none do. On request this was left out. The label rests on (a) and (b), and what a release's own
           long reads hold at a labelled allele is left to the adjudication of the pilot scan. In the
           samples here the third term would have changed 4 of 712 labelled events.
           The rule cannot label an allele of a sample without both parents' reads, a change in fewer cells
           than the channel places, a change that a release took in, or alleles reported together as a
           missing haplotype. Not changed, as out of this step: the landing page and the README of the
           repository root still say that such changes have no class and that the rule is pending.
Next:      step 3 of the review, the pilot scan with its pre-registration. The pilot is the label's first
           test, so the rule has to be on GitHub before the pilot's first run. What the pilot can declare
           beforehand for the label: of the labelled events that the long reads can sort, the share they hold
           beside the release's sequence (here 694 of 698). After the pilot: whether long reads enter the
           rule, and whether term (b) stays.

### 2026-12-04 (w): 0.1.0 frozen at the values the held-out test ran with; a wording, CI

Note:      written on the day, with the changes it describes and before they were committed. Nothing was run on
           real data. No tag is set by this entry; the tag is the maintainer's decision.
           Added at 19:35 on 2026-12-04, after the commit (53af7af) and its first run on GitHub. The
           workflow ran on the pull request and passed: 16 engine tests and 39 Python tests, none skipped,
           with Rust 1.100.1, Python 3.14.10, minimap2 2.26 and samtools 1.19.2. A test of the sentence was
           then added on request (`tests/test_channels.py`), which makes 40 Python tests; all pass on
           this machine. What stands below about 39 tests and a workflow that had not run was true when
           written.
Question:  the first step of the review (`UPDATE_2026-11-16.md`; D6): does 0.1.0 ship `min_seg_class` 20 and
           `margin` 3, the values the held-out test ran with, or 10 and 2, which looked better on the data they
           were chosen on? And had the code moved since that test?
Run:       `git diff 1465496 -- copyproof/src copyproof/engine` on `main` at 1a9536a. Then, with the changes
           below: `cargo build --release` and `cargo test --release` in `engine/`, and `python -m pytest`
           (Python 3.14.6 on macOS, with minimap2 2.30 and samtools 1.22.1). The wording was checked on two
           synthetic trios by a throw-away script that is in no record: the trio of `tests/test_pipeline.py`,
           and one whose child holds 20 single changed bases in 70% of the cells and 10 inherited alleles that
           the release lacks. Each was run before and after the edit, and the second without the parents too.
Seen:      the diff is empty: nothing under `src/` or `engine/` had changed since 1465496.
           16 engine tests and 39 Python tests pass, none skipped: the 38 of `main` and one for the
           scorer's companion (below).
           The second trio gives 54 `MISSING_ALLELE` issues: 34 with both parents at 0, 20 in the mother's
           reads. With the calls made again on the same counts, the edit changes the summary of those 34 and
           nothing else: every other column of `issues.tsv` and every other file of the run is the same, but
           for the times in `run.json` and `summary.json`. Without the parents no summary changes. The first
           trio has no `MISSING_ALLELE` issue and comes out the same.
           Beside the check: two counts of the same reads do not give the same database. Six of the seven
           databases differ between their two counts, by 1 to 4 of 106,000 to 159,000 k-mers, nearly all at
           a count of 2, which is where a false positive of the Bloom filter shows (`docs/method.md` §1).
           Every table after the count was the same in both runs. Not followed up.
Decision:  D6, as the review recommends and on request: 0.1.0 ships every value of `docs/thresholds.md` as in
           1465496, `min_seg_class` 20 and `margin` 3 among them. They are the only values tested out of
           sample. On NA19240 the alternatives were no worse, which is no reason to switch: 84 high-confidence
           issues where the shipped values give 78, 79 confirmed by the Verkko assembly where they give 72,
           67 of 76 surplus copies found where they give 64 (`alt_settings_na19240.tsv` of the held-out
           record).
           Three things came with the freeze, as the review asks.
           A wording. A `MISSING_ALLELE` none of whose tracked k-mers is in either parent's reads says so in
           its summary, and that this is not by itself an error of the release, since a change carried by
           part of the cells looks the same (`src/copyproof/calls.py`; `docs/outputs.md`, `docs/method.md`).
           No class, role, confidence, score, evidence or count changes, and no rule labels these alleles.
           The test, both parents at 0, is the one already used for one-sided sequence. After this,
           `src/` differs from 1465496 by 13 added lines of `calls.py`, which write that sentence, and
           `engine/` by nothing.
           CI. `.github/workflows/copyproof.yml` builds and tests the engine and runs the Python tests, with
           minimap2 and samtools installed so that the three tests on simulated long reads are not skipped.
           It had not run when this was written.
           The scorer. `scripts/eval_assemblies.py` stays as frozen. For a run with long reads the complete
           counts are given beside its own: on NA19240 76 high-confidence copy-number issues, 42 confirmed
           by both other assemblies and 70 by the Verkko assembly as scored, and 79, 44 and 72 with the
           issues marked S1+S4 (`na19240_long_cn_scores.tsv`, `after_long_reads_score1.tsv`). For later
           runs `scripts/eval_assemblies_all_channels.py` writes the complete counts: the frozen script's
           own code, with the mark S1+S4 read as S1, into tables named PREFIX.all_channels. On the
           synthetic trio with one issue marked by hand, it writes the tables that the frozen script
           writes without the mark (`tests/test_eval_assemblies_all_channels.py`). It was not run on
           NA19240's run: that it gives 79, 44 and 72 there is not checked.
           The three changes to the long-read audit are not in 0.1.0; the review leaves them for 0.2.
Next:      step 2 of the review: a rule that labels the alleles that part of the cells carry. Not started.

### 2026-11-16 (v): work stopped for a review; what is open

Question:  what is left to do, written down before the branch is merged and before anyone goes on.
Run:       nothing was run. The list was put together from the "Next" lines of entries q to u, from what each
           record says it does not show, and from two points that came up after the last commit.
Seen:      both of those points are in the record of entry u. Its remark on what made the changes names one
           published description of the T>G signature of B cells, with A or T before the T. A later paper, found
           after the remark was written and not yet checked for the record, appears to describe the signature
           from the other strand, which puts the A or T after the T, where that record's table has the excess.
           And its count of events that rest on one or two long reads (13 of NA19240's 441) has no table in the
           record's folder. Beside these two the list holds five things to decide, six groups of runs that were
           not made, and two points of housekeeping.
Decision:  on request, checking and new work stop here until a reviewer has looked over what exists, and the
           branch is to be merged into main as it stands. No code, table or threshold changes with this entry.
Next:      the list is in `README.md`, "What is open". Nothing on it is started before the review.

### 2026-11-14 (u): missing alleles in neither parent's reads: the release's own long reads, and the changed bases

Note:      the block "Sorting" was written at 15:45 on 2026-11-14 and is unchanged since. By then the reads and
           k-mers of every placement had been recovered from the runs' `missing/` folders and held against the
           cluster tables, and one position of NA19240's long-read alignment had been fetched to measure time and
           size; no long read had been searched for a k-mer. The times are this machine's: nothing was committed
           or pushed, so the order rests on this log and on `fixed_beforehand.sha256` in the record.
Question:  entry t left open what the strong missing-allele placements in neither parent's reads are. Do the
           long reads each release was built from hold the allele, and which bases are changed?
Sorting:   Long reads: HPRC's alignment of each release's HiFi reads to that release (the `BAM` address in
           `scripts/run_na19240_heldout.sh` and in `scripts/run_hg01943.sh`), fetched at the placements only.
           Secondary and supplementary records and records without sequence are left out.
           A read covers a placement when its alignment covers the placement's interval, from the base before
           `start` to `end`, and 100 bases on either side. Of each such read only the stretch aligned to that
           window is searched.
           The allele is the placement's tracked k-mers, recovered from the run's `missing/` folder. The
           release's sequence there is the tracked k-mers of the release that overlap the interval and that
           none of the placement's short reads holds. A read holds the allele, or the release's sequence, when
           its stretch holds one or more of those k-mers on either strand.
           The share of a placement is the reads that hold the allele over the reads that hold the allele or
           the release's sequence. Reads that hold neither are counted and left out of the share.
           Groups: too few reads to say (fewer than 10 reads that hold either); no long read holds the allele
           (10 or more, none with the allele); a minority do (one or more with the allele, share under 0.25);
           about half do (share from 0.25 to 0.75); nearly all do (share above 0.75). With 10 reads, none with
           the allele is seen with a chance under 5% when the true share is 0.26 or more.
           Events: an event is sorted from every row of the cluster table that carries its `twin_group`, of
           any kind and strength. It takes the highest group among them in the order nearly all, about half,
           a minority. It counts as "no long read holds the allele" only when each of its placements has 10
           reads or more and none holds the allele; otherwise it has too few reads to say.
           Tables: placements and events per group, by sample and by "in a parent's reads" or "in neither";
           the same by read count (under 9, 9 to 12.5, 13 or more); for NA19240 by whether the HGSVC3
           assemblies hold the allele (half or more of the k-mers: both, the Verkko assembly only, the hifiasm
           assembly only, neither). The shares are also given in finer steps, so that the cuts can be judged.
           How the three readings are told apart: "the release's own reads lack the allele" is the group with
           no long read; "they hold both alleles" is a minority or about half, with reads that hold the
           release's sequence beside them; "they hold the allele and the release does not" is nearly all.
           Known beforehand to blur this: where the release holds a stretch once, or its two haplotypes are
           alike over the length of a read, reads of both haplotypes lie at one place, and an inherited allele
           gives about half there. The placements in a parent's reads show how often that happens.
           A second count, not used for sorting: where the change is one base, the base that each covering
           read has at that position by its alignment.
Run:       `fetch_long_reads.py DATA` of the record, 15 and 16 minutes: 23,079 and 39,720 records at 1,744 and
           1,603 stretches of NA19240 and HG01943 (434 and 777 Mb of read sequence), kept without base
           qualities as 104 and 189 MB under DATA/work/missing_alleles_long_reads. Both public addresses
           answered. Then `tables.py DATA OUT`, 3 minutes. The reads and k-mers of every placement were
           collected again with `classify_reads` and the loop of `cluster_reads`: all 10,953 rows of the four
           cluster tables come back the same. The changed bases were derived for HG002's two runs as well;
           no long reads were fetched for HG002. Record: `experiments/2026-11-14_missing_alleles_long_reads`.
Seen:      Events in neither parent's reads, sorted from all their rows. NA19240, of 460: 2 with no long read
           holding the allele, 42 where a minority do, 399 where about half do, 2 where nearly all do, 15 with
           too few reads. HG01943, of 276: 1, 31, 244, 0 and 0. Where about half hold the allele the others
           hold the release's sequence: 3,077 of 7,086 long reads hold the allele on NA19240 and 3,120 of
           7,967 on HG01943.
           The second count agrees: by the aligned base, 816 of 826 and 500 of 506 placements of one changed
           base fall in the same group.
           Events in a parent's reads. NA19240, of 467: 24, 19, 68, 79 and 277 (her placements in a parent's
           reads are covered by a median of 8 long reads, those in neither by 17). HG01943, of 731: 15, 3,
           458, 227 and 28.
           Seen after the counts, in tables not named beforehand: the two places of an event. In neither
           parent's reads about half at one place and none at the other in 357 of 447 and 214 of 262 events
           with two rows; among inherited alleles in 11 of 373 and 11 of 416, where the frequent patterns are
           nearly all at one place (73, 199) and about half at both (29, 110) or at the only place (13, 290).
           Of all long reads of an event a fifth hold the allele (medians 0.206 and 0.190), of an inherited
           allele's a third to a half (0.373 and 0.467).
           Neither the read count nor what the HGSVC3 assemblies hold sorts the events: a minority or about
           half of the long reads hold the allele at 173 of 180 events that both assemblies hold and at 140
           of 149 that neither holds.
           Changed bases. One changed base at 826 of 922, 506 of 545, 70 of 71 and 32 of 34 placements in
           neither parent's reads (NA19240, HG01943, `hprc_year2`, truth genome), and at 425 of 460, 261 of
           276, 38 of 38 and 17 of 18 events when each is counted under its smallest difference. In a
           parent's reads: 354 of 851, 583 of 1,156, 399 of 925 and 23 of 40 placements. The cluster table's
           `size` of 0 covers length changes of up to 30 bases: 39 of 919 and 18 of 543 such placements in
           neither parent's reads have another length, and 256 of 814, 359 of 1,128 and 415 of 911 in a
           parent's reads.
           Kinds, by events: T>G is 91 of 425 and 59 of 261 in neither parent's reads against 14 of 200 and
           38 of 403 in a parent's; C>T or T>C is 202 of 425 and 144 of 261 against 122 of 200 and 259 of 403.
           The T>G changes in neither parent's reads are followed by A or T in 75 of 91 and 52 of 59.
Decision:  none on the method, and no rule. The tables separate the three readings: the release's own reads
           lack the allele at 3 of 736 events, hold both alleles at 716, and hold the allele without the
           release's sequence at 2; 15 have too few reads. That "both alleles" is a change in part of the
           cells rests on tables made after the counts were seen. By its own reads the release is not in
           error at these places: it holds the allele of the larger part of its reads. The README's sentence
           that what these calls are was not measured now gives these counts. Entry t's "same length as the
           release" was a count of `size` 0; the record says what the reads give, and entry t stands as
           written.
Next:      for the review of entry t's question: with long reads such a call can be told from an inherited
           allele; without them the parents' reads and the read count are what is left. A rule needs another
           person. Not looked at: HG002 with long reads, the weak placements, and the mirror image, changes
           of this kind that a release took in.

### 2026-11-14 (t): missing alleles that neither parent's reads carry, tabulated from finished runs

Note:      written within the hour, from the tables of the record
           (`experiments/2026-11-14_missing_alleles_by_parent`). Nothing was run again. No rule was made and no
           code under `src/` or `engine/` changed. Made after the held-out test and from its runs: nothing
           here is held out.
           Added at 16:55 on 2026-11-14, after entry u: "the same length as the release" under Seen is a
           count of `size` 0, which a length difference of up to 30 bases gives as well. The record's
           README and its table column say so now; the text below stands as written.
Question:  entry s saw that 922 of NA19240's 1,773 strong missing-allele calls are in neither parent's reads
           (HG002: 71 of 996) and did not act on it. Is that NA19240 alone, did the parents' reads miss
           inherited sequence, and what do the finished runs say about these calls?
Run:       `tables.py DATA OUT` of the record, 4 s. Six runs with the child's and both parents' reads: HG002's
           `hprc_year2` and the truth genome, HPRC release 2 of HG01943 and of NA19240, and the truth genome
           and NA19240's release with planted errors. The three runs of 13 November were not made again;
           `src/copyproof/missing.py`, which writes the table read here, has one commit, older than every run.
Seen:      strong missing-allele placements in neither parent's reads: 71 of 996 on `hprc_year2`, 34 of 74 on
           the truth genome, 545 of 1,701 on HG01943, 922 of 1,773 on NA19240 (38, 18, 276 and 460 events).
           The split is all or nothing: 1,561 of those 1,572 placements have no k-mer in either parent's
           database.
           The parents' reads did not miss them. Every read database keeps a k-mer from its second sighting.
           The six parents have 108.5 to 141.0 Gb of reads and the three children 107.4 to 110.6 Gb. Planted
           errors made 4,677 strong placements in the two planted runs and all are in a parent's reads (none
           in neither: at most 0.064%, one-sided 95%).
           Read counts: a median of 8 to 8.5 where the placements made by planted errors have 14; 798 of
           NA19240's 922 lie below the lower quartile of those (11). The counts begin at the threshold of 7.
           Shape: the same length as the release at all but 5 of the 1,572; a median of 7 tracked k-mers,
           which is one changed base; both strands; 36 of the 1,572 within 10 kb of another, against 1,474
           of the 2,972 placements in a parent's reads.
           Held elsewhere: by the truth genome at 51 of 71 on `hprc_year2` (in a parent's reads: 906 of 925);
           by one or both HGSVC3 assemblies at 621 of 922 on NA19240 (774 of 851). Those two assemblies,
           built from the same reads, disagree on 259 of the 922 and on 61 of the 851.
           On `hprc_year2` the read count marks the placements that the truth genome does not hold about as
           well as the parents do: of the 39, 30 have fewer than 9 reads and 20 are in neither parent's reads.
           In the issue lists: 906 of NA19240's 1,258 high-confidence `MISSING_ALLELE` issues, 539 of
           HG01943's 1,085, 71 of 734 on `hprc_year2`, 34 of 62 on the truth genome.
Decision:  none on the method. The tables fit sequence changes that are in part of the child's cells and in
           neither parent, as changes arising in a cell line would be; no table shows that they are that.
           Two sentences were made exact: the README's 96% for strong missing alleles now names HG002, and
           `docs/method.md` says that "few in neither parent" counts one-sided events.
Next:      for a review to decide: whether such calls get a wording or a role of their own when parents are
           given, and whether a rule should use the parents, the read count or both. HG002, HG01943 and
           NA19240 have all been looked at for this, so a rule needs another person to test it. What the
           calls are could be read from the changed bases, from the long reads each release was built from,
           or from a second library; none was looked at.

### 2026-11-14 (s): rung 6, the held-out test on NA19240

Note:      written within the hour of the runs, from the tables of the record
           (`experiments/2026-11-14_na19240_heldout`). Entry p fixed the test beforehand; nothing in it was
           changed afterwards except the additions it marks with their times.
           Added on 2026-12-08: the record gave 2,970 issues for the run with long reads. In that run 3 of
           3,082 requests to the alignment file had no answer; with every request answered the run gives
           2,971, one high-confidence `BASE_ERROR` more. The record's README says so now ("Corrected on
           8 December 2026"); its `long_answered.sh` made the run again on a copy with the frozen code. No
           committed table was changed. Of the 51 that `tables.py` and `after.py` write, 46 came out byte
           for byte when made again. The other five differ in 11 counts, all of them of the unread runs and
           the issues they make, and in the times and the date of the run made again
           (`long_answered_record.tsv`, `long_answered_cells.tsv`). This entry gives none of those numbers,
           and its text stands as written.
Question:  with every threshold fixed beforehand, do the results hold on a second person (GUIDE §8; D6)?
Run:       `scripts/run_na19240_heldout.sh`, and `plant.sh`, `alt_settings.py`, `tables.py` and `after.py` of
           the record, with `src/` and `engine/` at commit 1465496. Inputs of
           `scripts/manifests/05_na19240_heldout.tsv`, each assembly and CRAM checked against its published MD5;
           one file of the HGSVC3 hifiasm assembly had arrived with 198 wrong bytes and was repaired. The
           pre-registration was committed (a82fdbe) and pushed at 10:29; the scored run started at 10:30:45 and
           took 1,167 s. The run with long reads, the planted genome, the Verkko assembly and the alternative
           settings followed one at a time until 11:41. Outputs: DATA/work/rung6 (95 GB); k-mer databases under
           DATA/kmerdb (72 GB in 11 files).
Seen:      all seven declared comparisons hold (`verdicts.tsv`). Score 1: 46 of 81 high-confidence copy-number
           issues confirmed by both other assemblies, predicted 74 of 119 (p = 0.27); by the Verkko assembly
           alone 75, by the hifiasm assembly alone 53, by neither 6. Score 2: 64 of 76 surplus copies of 5 kb
           and more found, predicted 117 of 127 (p = 0.066); 2 of 14 collapses, predicted 1 of 3. Score 3: 47
           of 48, 28 of 31, 41 of 43 and 8 of 12, none below HG002's share.
           What "holds" is worth. Against the second HG002 pair, 97 of 119, score 1 is lower (p = 0.0001).
           The difference is the second judge. The HGSVC3 hifiasm assembly holds 7.17 Gb; of the 2,813
           stretches of 5 kb and more where it alone holds more copies than the release and no issue lies, the
           reads side with the release at 2,777, 1.38 Gb. It confirms 44 of 69 surplus copies where the Verkko
           assembly confirms 64.
           Of the 12 surplus copies not found, the classifier saw 7 and did not call them (3 judged a depth
           change, 4 ambiguous). Of the 12 collapses not found, 11 have no segment, and at 10 the reads stand
           at the release's count: this proxy cannot judge collapses.
           Missing alleles: one or both assemblies hold 1,395 of 1,773 strong calls (79%; HG002 92%). Calls
           whose k-mers a parent's reads carry are held at 91% (HG002 93%). 922 calls are in neither parent's
           reads (HG002 71), with a median of 8 reads where one copy gives 13.6.
           With long reads: `scripts/eval_assemblies.py` scores issues of channel S1 only and so leaves out
           the 38 that the audit marked S1+S4. Counted in full: 79 high-confidence copy-number issues, 44
           confirmed by both and 72 by the Verkko assembly. The audit made 3 of the 5 high-confidence surplus
           copies it looked at low-confidence; the Verkko assembly confirms all 3.
           The two candidate values: with `min_seg_class` 10 and `margin` 2, 84 high-confidence issues where
           the shipped values give 78, 79 confirmed by the Verkko assembly where they give 72, and 67 of 76
           surplus copies found where they give 64.
           The added run: on the Strand-seq-phased Verkko assembly the hapmer audit calls 65 switch segments,
           13 of them with 10 sites or more. HPRC's trio-phased haplotypes confirm 7 of the 13 and contradict
           none; of the 52 weaker ones they confirm 16 and contradict 8. Two stretches of 12.4 Mb, each at the
           end of a sequence, make up 24.8 of the 27.2 Mb.
           Costs: the three read counts took 2,721 s, 2,450 s and 758 s for 109, 141 and 109 Gb. The first two
           ran while a CRAM was being downloaded to the same drive; which load cost the time was not measured.
Decision:  D6: the thresholds stay as shipped. Frozen, they held on a second person by every declared
           comparison. The test has no truth genome: its two measures of the share of true issues give 57% and
           93%, as they gave 62% and 85% on HG002 where the truth gave 96%. The two candidate values looked no
           worse on the new sample; changing them is a separate decision and was not made here. No code under
           `src/` or `engine/` changed.
           Seen and not acted on: the scoring script's channel filter on runs with long reads; the long-read
           audit on an assembly made from the same reads; missing-allele calls in neither parent's reads.
Next:      not decided here. The scan of whole releases, the guide's rung 6, was not started. A second person
           with a truth genome would settle what this test could not; the candidate found, I002C, has MGI
           short reads and no parental short reads (`resources.tsv`).

### 2026-11-14 (r): the 69 unconfirmed issues of rung 4, placed in the truth genome and sorted

Note:      written within the hour of the runs, from the tables of the record. Nothing under `src/` or `engine/`
           is changed (the code is frozen at commit 1465496 for the held-out test). No threshold was changed and
           no call was relabelled: the scoreboard of rung 4 stands as it was.
Question:  are the high-confidence copy-number issues that the truth genome does not confirm the tool's errors,
           errors of the truth genome, or differences between the DNA that was read and the genome that was
           assembled (review of 2026-11-14, point 3.2)?
Run:       in `experiments/2026-11-13_hg002_assemblies/`: `place_unconfirmed.py` (`cpk extract` on each of the 13
           assemblies; `cpk locate --query` of the 69 calls, 8.6 Mb, in T2T-HG002 Q100 v1.1, 1 k-mer in 4, up to
           64 occurrences; each call's k-mers from its run's track), `sort_unconfirmed.py`, then `locus_depth.py`
           on six loci (48 stretches: the track of the trio run of entry m, and the public HiFi alignment read by
           region). Record: the section "The 69 unconfirmed issues, sorted" of that folder. Outputs:
           DATA/work/hg002_assemblies/unconfirmed (0.6 GB). The steps that load a genome ran for 25 minutes,
           8 of them in one stall of the drive, and waited 62 minutes behind the held-out test's jobs.
Seen:      All 69 are placed (1,283 placements). Where the benchmark's own alignment covers a call (52), it
           overlaps a principal placement of 50.
           27 of 69 are DNA of which a cell holds another number than a genome lists. 15 are Epstein-Barr virus
           contigs in five assemblies: the truth genome v1.1 holds none of their k-mers, and the reads hold 31 to
           37 copies. 2 are a contig that holds the mitochondrial genome twice (1,113 copies in the reads). 10
           are the pair of calls 57 to 64 kb into chromosome 1 that entries h and o left unexplained: the stretch
           is an insertion of mitochondrial sequence, 56% to 60% of its k-mers also occur in chrM and are read
           at about 1,100 copies, and its own k-mers are read at 1.07 of the truth genome's count in short reads
           and 1.03 in long reads. "Four more copies" was the cap of the window statistics, not a count.
           24 of 69 are real differences from the truth genome: it holds another number of copies of at least
           half of the call's k-mers for 22 (a fifth to a half for 2). The scoring rule, which wants such
           k-mers to be the majority in windows covering half of a call, fell short for three reasons: 13 calls
           lie in sequence repeated more than 8 times, 4 are mostly gap (63% to 86% N), and 5 are wider than
           the difference (it covers 40% to 48% of them).
           18 of 69 have only the reads behind them; all are expansions; 15 lie on acrocentric short arms. 12 are
           two loci on the paternal chromosome 13: an HSat1B block at 7.26 Mb that begins a 345-kb duplication
           (10 calls in ten assemblies) and an 11-kb four-copy stretch at 10.04 Mb (2 calls, and the truth
           genome's own run).
           The test that told the cases apart: count the locus's k-mers in the short reads of HG002 and of both
           parents and in HG002's long reads. At the HSat1B block the long reads hold the truth genome's count
           (0.91 to 1.09 of it) and the short reads of all three people fall short (0.37 to 0.81): short reads
           of this kind under-read the satellite, and the classifier took a shortfall that differs by class for
           a copy. The
           same at chr9 42.4 Mb (60 k-mers at 0.42 to 0.48 in three people, 0.98 in long reads) and, mildly, at
           chr7 58.7 Mb. At chr13 10.04 Mb and at chr22 3.9 Mb the long reads fall short too (0.83 to 0.99; 0.73
           to 0.93). Every copy there has long reads running through it, and over all 29 short-arm stretches the
           long reads' alignment depth is a median 0.89 of that over ordinary sequence.
           None of the 52 nuclear calls has half of a placement on a known issue (the most is 27%); v1.2 changed
           four positions inside placements, by 1 to 14 bases. 6 of 27 loci recur in two or more independent
           assemblies and hold 42 of the 69 calls.
           Three things went wrong on the way. The wait for the held-out test's jobs matched its own command
           line and waited on itself for a minute. A second placement pass for high-copy k-mers wrote 3.7 GB
           and was not needed, because the track already holds each k-mer's count in the truth genome; it is
           removed. And the chromosome 13 calls were first read as one copy missing from the short reads' DNA;
           the parents' reads and the long reads showed otherwise.
Decision:  no change to the method while the code is frozen. Nothing here is an error of the truth genome that
           could be shown; two loci are written up for its curators as open questions, with what is missing.
           For after the held-out test, as suggestions and not as changes: sequences whose k-mers are read at
           tens to thousands of copies (virus, mitochondrion, and nuclear copies of mitochondrial sequence)
           should be named as such and not called collapsed; a count at the cap should be reported as "at
           least"; and with `--long-read-bam`, the long reads' count of a loss's k-mers could lower its
           confidence when it equals the assembly's, which is now done only where no short read holds the
           k-mers at all.
Next:      the two loci need reads of a third kind (ONT, Element) counted the same way. A score that also counts
           k-mers above multiplicity 8 would say how many of the 24 real differences rung 4 undercounts; not
           done.
### 2026-11-14 (q): rung 2 with long reads: what the audit says at planted false joins

Note:      written within the hour of the runs, from the tables of the record. The code under `src/` is
           frozen at commit 1465496 for the held-out test (rung 6) and is unchanged here.
Question:  given real HiFi reads, what does the long-read audit say at the false joins planted in the truth
           genome (entry i, "not done"; review of 2026-11-14, point 3.4; D1)?
Run:       `scripts/run_planted_hifi.sh`. The reads that the public HiFi alignment places within 50 kb of an
           edit or of its homologous stretch (222 stretches, 33.8 Mb; 80,615 reads, 1.30 Gb) were fetched by
           region and aligned again to the planted genome with minimap2 2.30 (`-ax map-hifi`). The pipeline ran
           with `--long-read-bam` on links into DATA/work/plant/run35, once with that alignment and once without
           its secondary records. Scoring: `experiments/2026-11-13_planted_errors/long_read_audit.py`. Record:
           the part "With long reads" of that folder. Outputs: DATA/work/plant/hifi (2 GB), run35_hifi and
           run35_hifi_no_secondary. The fetch and the alignment were first run by hand, with the commands that
           are now in the driver; the driver ran both pipeline runs and the scoring. Fetch 7 minutes, alignment
           4, each pipeline run 3.
Seen:      `FALSE_JOIN`, all of high confidence, at 23 of 24 inversion breakpoints and at 21 of 36 joins left by
           deletions: 16 of 20 from 10 kb, 5 of 8 at 5 kb, 0 of 8 at 2 kb. All 49 `FALSE_JOIN` issues lie at a
           planted adjacency (5 are junctions of tandem duplications), all 86 issues the audit made or changed
           lie within 5 kb of an edit, and the scoring of rung 2 changes in the nine rows of the deletion's join
           and in no other. The 8 runs of N of the inversions rejoined through N have no linking read: 8
           `UNSUPPORTED_JOIN`, of low confidence, because nothing else is wrong within 20 kb of them.
           The misses have two causes. The audit asks only about runs of unread k-mers whose flanks short
           reads cover: that leaves out 1 breakpoint, 7 deletion joins and 32 of 39 duplication junctions. And
           at the 2-kb deletions 405 alignments run through the 8 joins, each with the deleted 2 kb as an
           insertion, 402 of them secondary records and none with a mapping quality of 20 or more; the rule
           counts them as reads through the join (2 `BASE_ERROR`, 3 not reported among the 5 asked about).
           The calls rest on alignment, not on content. No long read holds an unread k-mer at any of the 59
           joins asked about, but "not carried" needs 5 reads with their sequence there and the median is 2,
           because a read that crosses a false join gets its primary record on the other haplotype. Content is
           "unclear" at 51 of 59, and the rule "no alignment through, 3 or more clipped" decides. Of 582
           records clipped at the inversion breakpoints, 534 are secondary, all of reads whose primary record
           is on the other haplotype. Without the secondary records: `FALSE_JOIN` at 8 of 24 breakpoints and 3
           of 36 deletion joins.
           The aligners differ on the same reads: minimap2 wrote 85,778 secondary records where the public
           Winnowmap alignment has 21,697, and put 9,342 primary records on another sequence.
           Away from the edits the audit asked about 4 runs in the fetched stretches; long reads hold their
           k-mers, as in the truth genome's run. Four is too few to call a false-flag rate.
           Beside the experiment: a run's `run.json` does not name the long-read alignment, because the
           pipeline does not record `--long-read-bam`; the address of the public file is in `resources.tsv`
           (`hg002_q100_hifi_bam`). The `run.json` of these two runs does name their alignment: they were made
           with one more line in `pipeline.py` that writes it, and that line is not kept, because the code is
           frozen. It changes nothing else that a run writes. The drive paused three times, for 10 to 15
           minutes each, while other jobs wrote to it (entry o); the steps waited and finished.
Decision:  no threshold or rule changed. D1 is qualified: at a false join whose other haplotype is right, long
           reads adjudicate by alignment, from the aligner's secondary records, and not by k-mer content. The
           documents now say that the alignment file must keep its secondary records.
Next:      not done, in the order they would matter. (1) The same test on a Winnowmap alignment and with ONT
           reads. (2) After rung 6, when the code may change again: write `--long-read-bam` into `run.json`,
           and three changes to the audit that these numbers suggest and that were not tried: take the sequence
           of a read from its primary record wherever that lies, so that content can speak at a false join; do
           not count an alignment as running through a run when it holds a long insertion or deletion there,
           or when its mapping quality is under 20; let the two unlinked joins of one inversion vouch for each
           other. Each of the three needs the truth genome's count of false flags again. (3) A false-flag
           count for the minimap2 alignment on unedited sequence: fetch the reads at the 1,123 runs of rung 3
           and compare the verdicts with those of the public alignment.

### 2026-11-14 (p): rung 6 fixed before the run

Question:  with every threshold fixed beforehand, do the results hold on a second person (GUIDE §8 rung 6; D6)?
Run:       none yet. Written at 07:34 on 2026-11-14, when the downloads had started and before any read of the new
           sample was counted or any program had opened its assemblies. The sample was chosen from two
           candidates; the other was I002C, a second genome with a near-truth assembly, whose public short
           reads are MGI and whose parents' short reads are not public.
Seen:      n/a.
Decision:  D6.
           Sample. NA19240, a trio child of HPRC release 2 on which copyproof has not been run. Release under
           test: `NA19240_pat_hprc_r2_v1.0.1.fa.gz` and `NA19240_mat_hprc_r2_v1.0.1.fa.gz` (hifiasm 0.19.9, trio).
           Reads: the NYGC 30x CRAMs of NA19240, her mother NA19238 and her father NA19239, each counted once.
           Long reads: HPRC's HiFi-to-assembly alignment, read remotely. Manifest:
           `scripts/manifests/05_na19240_heldout.tsv`.
           What is frozen. The code of commit 1465496 with every default it carries (`docs/thresholds.md`). The
           drivers refuse to run when `src/`, `engine/src` or `scripts/run_sample.py` differ from it. Of the two
           values that were not the best on the old data, the shipped ones are tested (`min_seg_class` 20,
           `margin` 3), because every reported number uses them.
           Evidence. No truth genome exists for this person. Two other assemblies of her do: the Verkko and the
           hifiasm assembly of HGSVC3, made at another centre from other reads. Their exact k-mer counts label
           every tracked k-mer of the release as a truth genome's do in rung 4, with one rule added, called
           `both`: a k-mer is contradicted when the two assemblies hold the same number of copies of it and
           that number differs from the release's. All else is rung 4's. Only k-mers that the release holds at
           most 8 times count. A discordance is 2 or more 1-kb windows (joined across one window), each with at
           least 30 such k-mers of which half or more are contradicted in one direction. An issue is confirmed
           when discordances of its direction cover at least half of it. A discordance is found when
           copy-number issues of its direction cover at least half of it, and is assessable when under half of
           it lies in the run's mask. Script: `scripts/eval_assemblies.py`, tested on the synthetic trio
           (`tests/test_eval_assemblies.py`).
           This is a proxy, not truth. Two assemblies can share an error, and the hifiasm one more readily,
           because the release is a hifiasm assembly too. An issue that neither confirms is not thereby false.
           So every count is also given for the Verkko assembly alone, the hifiasm assembly alone, and either.
           The scored run. The child's reads and both parents, no long reads (`short`), because neither the
           calibration below nor rung 4 has long reads. The run with long reads (`long`) is reported beside it.
           Driver: `scripts/run_na19240_heldout.sh`.
           Score 1. Denominator: every high-confidence copy-number issue of the `short` run (channel S1; class
           COLLAPSE, EXPANSION or UNSUPPORTED; any role). Count: those confirmed by `both`.
           Score 2. Denominator: the assessable discordances by `both` of 5 kb and more, separately for the two
           directions. Count: those found.
           Score 3. Errors planted in the release with the design of rung 2: the same kinds, sizes and number
           per cell, seed 20261113, 3 Mb apart. Placed on sequences of at least 12 Mb (the release has no
           chromosome names; the sample is female, so X is not set apart), outside HPRC's satellite annotation,
           outside HPRC's own Flagger and NucFlag calls (in place of a list of known issues) and outside the
           copy-number mask of the `short` run. Duplications come from HPRC's annotation, the homologous
           stretch from an alignment of the two haplotypes (minimap2, asm5). Run with the child's reads and
           both parents, scored by `scripts/eval_planted.py`, unchanged, against the `short` run. Counts, each
           from 5 kb: false duplications (kinds dup and extra, signal EXPANSION); deletions as a collapse on
           the homologue (del, COLLAPSE); deleted or overwritten stretches as a missing haplotype (del and
           swap, MISSING_HAPLOTYPE); and swaps as a phase switch (swap, PHASE_SWITCH, every size).
           Prediction. For scores 1 and 2, the same rule applied to HG002, where the truth is known: the HPRC
           year-2 assembly (`hprc_year2`), run with HG002's reads and parents, judged by `v2_trio` (Verkko) and
           `hprc_year1` (hifiasm, other reads), with the truth genome's verdict beside it
           (`experiments/2026-11-14_na19240_heldout/calibrate_hg002.sh`). It runs after this entry and its
           counts are added below before the first run of NA19240. A second pair (`verkko_asm_thic`,
           `hprc_year2_v2_thic`) shows how far the proxy moves with the assemblies chosen and predicts nothing.
           For score 3, the counts of HG002's planted genome with its parents: 46 of 47, 25 of 28, 34 of 40
           and 7 of 12.
           Verdict. A score holds when NA19240's share is not below the predicted one by a one-sided Fisher
           exact test at 5%. It is reported with its counts either way. Seven comparisons are made (score 1;
           score 2 in two directions; score 3 in four rows), with no correction for their number. HG002's other
           assemblies are not HGSVC3's, so the prediction is an anchor, not a guarantee.
           Reported without a prediction. Issues by class and confidence beside HG01943's. Strong missing-allele
           calls whose k-mers the other assemblies hold. Assembly k-mers that no read holds and the other
           assemblies lack. Misplaced pieces, phase switches and joins. Overlap of the issues with HPRC's
           Flagger and NucFlag calls. Scores 1 and 2 for the `long` run.
           The two candidate values. The segments of the `short` run are classified again with `min_seg_class`
           10, with `margin` 2 and with both, as in the sensitivity record (without the lookup of other copies
           and without support from other channels), and scored by `both`. This is a second, declared result.
           It changes neither the scored run nor the shipped values.
           Breaking the freeze. If code under `src/` or `engine/` has to change after the first output of
           NA19240 is seen, that is a new entry and the test is no longer held out; the record will say so.
           Not committed beforehand: commits to this branch are made on request only. The order rests on the times in
           this entry, on the logs under DATA/logs and DATA/work/rung6, and on the checksums of the scoring
           script and drivers in `experiments/2026-11-14_na19240_heldout/prereg.sha256`.
           Prediction, added at 07:53 on 2026-11-14, after the calibration and before any program had read a
           file of NA19240 other than to download it or check its checksum (`predictions.tsv` and the `hg002_*`
           tables of the record). By the truth genome the calibration run gives rung 4's counts again: 114 of
           119 high-confidence copy-number issues confirmed, 151 of 233 assessable discordances found. By the
           proxy, on the same 119 issues: `both` 74, the Verkko assembly alone 101, the hifiasm assembly alone
           82, either 103. `both` confirms no issue that the truth does not; the Verkko assembly alone confirms
           2 of the 5 that the truth does not. Collapses are where the proxy fails: of 24 high-confidence
           collapse issues the truth confirms 22, the Verkko assembly 9, the hifiasm assembly 2 and `both` none.
           So score 1 will speak for surplus copies almost alone.
           Score 1: 74 of 119. Score 2: 1 of 3 where the other assemblies hold more, and 117 of 127 where they
           hold fewer. With three discordances the first of these can show next to nothing; it stays because it
           was declared. Score 3: 46 of 47, 25 of 28, 34 of 40, 7 of 12.
           The second pair gives `both` 97 of 119. The proxy thus moves by 19 points with the assemblies chosen,
           and the declared prediction is the lower of the two anchors: "holds" will say little by itself, and
           the record will set NA19240's share against both. Strong missing-allele calls on HG002, for the same
           comparison later: the truth holds the k-mers of 957 of 996, both other assemblies of 706, either of
           913.
           Two points from a review of the pull request, added at 08:00 on 2026-11-14, while the first CRAM of
           NA19240 was still downloading and none of her reads had been counted.
           The hapmer channel. The release was phased with the parents' k-mers (hifiasm, trio), so an audit with
           the same parents is not an independent test of its phasing. It can show what went wrong after
           phasing, such as a piece scaffolded into the other haplotype (HG01943), and nothing more: few
           switches there will not mean that the phasing is right. Both HGSVC3 assemblies were phased with
           Strand-seq and without the parents (the README files of their two batches say so), so the same audit
           on one of them would be independent. That run is not part of this test unless it is added.
           Counts, not only shares. Score 1 is reported as the count confirmed and the count not confirmed, with
           the share, and the issues not confirmed are listed one by one. Rung 4's share of 99% rests on one
           assembly with 3,390 of the 4,648 calls; without it the share is 95% (1,199 of 1,258).
           A run added on request, written down at 08:05 on 2026-11-14, still before any read of NA19240 was
           counted: the hapmer audit where it is independent. The HGSVC3 Verkko assembly, every file of it, is
           run with the same reads and parents at the frozen thresholds, without long reads and without the
           missing-sequence channel. It was phased with Strand-seq, so the audit here tests phasing that the
           parents did not help to make. Each call is then held against HPRC's trio-phased haplotypes, whose
           exact k-mers ride along as two label sets. Among the tracked k-mers in a call that only one HPRC
           haplotype holds, those of the parent the call names must number at least 20 and at least three
           times those of the sequence's own parent: then the call is confirmed. The reverse makes it
           contradicted, anything else unclear. The other way round, the assessed sequences are cut into 50-kb
           bins. A bin follows the other parent by the same rule of 20 and three to one, and is flagged when
           calls cover at least half of it; a bin thus speaks only for switches that fill most of 50 kb.
           Reported: the sequences assessed and whether hapmers and HPRC's k-mers name the same parent for
           each; switch segments and misplaced pieces confirmed, contradicted and unclear; the bins that follow
           the other parent and how many of them are flagged. No prediction: nothing like it was measured
           before (on HG002's truth genome, where every switch is false, the audit left 24 segments). HPRC's
           haplotypes were phased with these parents' k-mers from other reads: another assembly, not another
           pedigree. Only the hapmer channel of this run is part of the record. Script:
           `experiments/2026-11-14_na19240_heldout/hapmers_against_hprc.py`, tried on the synthetic trio.
           Committed beforehand after all, added at 10:31 on 2026-11-14, while the scored run was in its first
           minutes and before any output of it had been read. On request, this entry and the 28 other files of
           the pre-registration were committed as a82fdbe at 10:27:36, merged with the branch as 8f5b972 and
           pushed. GitHub's activity record gives the push 16:29:27 UTC, which is 10:29:27 here. The scored
           run was held for it and started at 10:30:45. The files of a82fdbe are those of `prereg.sha256`,
           so the order now rests on GitHub's time for the push as well as on the local times above.
Next:      NA19240.

### 2026-11-13 (o): six more assemblies; the disk measured while a scan waited on it

Question:  does rung 4 hold on more assemblies, among them drafts of the truth genome, where almost nothing is
           wrong? And a second question about the machine: is the data disk slow now?
Run:       `scripts/run_hg002_assemblies.sh` for `hg002v0.9`, `hg002v1.0.1`, `hprc_curated`, `verkko_asm_thic`,
           `v2_trio`, `hifi_q28_trio_hic` and `lc24_nopolish`, one at a time; `scripts/scoreboard.py`, which
           now also writes out the sums the record quotes;
           `experiments/2026-11-13_hg002_assemblies/unconfirmed.py`. For the disk: cores used by the running
           `cpk scan`, growth of its track file and MB moved by the device, every 5 s; a stack sample of the
           process; write tests of random data flushed with F_FULLFSYNC.
Seen:      Assemblies, thirteen now, which is every one that was downloaded: 4,579 of 4,648
           high-confidence copy-number issues confirmed (99%; 1,199 of 1,258 without `verkko_2023`). Surplus
           copies of 5 kb and more: 73% to 79% found. Collapses: 25% to 54%. Under 5 kb: 9% to 18%. The
           unconfirmed ones are 1 to 10 per assembly whether the confirmed ones are 0 or 3,380. The three
           drafts have 3 unconfirmed each beside 4, 3 and 0 confirmed; two of the three
           are the same in every draft: the pair of calls near the start of chromosome 1 that the truth genome's
           own run makes. QV by read k-mers saturates: 51.2, 51.8 and 52.0 for drafts that the truth's k-mers put
           at 56.9, 58.7 and 59.3. `hprc_curated`, which has accession names and no haplotype labels, scores
           like `hprc_year1`.
           One more run, `hifi_q28_trio_hic`, gave the numbers of `verkko_asm_thic` to the last digit. The
           two downloads are one file (same size, same MD5): the benchmark folder holds that assembly under
           two names. It is counted once, and it is an unplanned repeat: the two runs, 43 minutes apart, wrote
           identical issue lists, segments, depth anomalies, models and scores.
           The disk: entry m says the evening's slow scans were not the disk. That was wrong, and it was a
           guess: short write tests had been fast, and memory bandwidth was blamed without being measured.
           Measured now. The track-writing step of six scans that evening took 95 s to 1,218 s for
           9 to 12 GB (95 MB/s down to 10). At 22:06 a 4-GB test wrote 690 MB/s for 2.3 GB, then 270 to 300. At
           22:10 the next scan began its track. For six and a half minutes it used 0.0 cores, all 1,766 stack
           samples of its main thread were inside `write`, the file grew by about 2 MB/s and the device moved 1
           to 3 MB/s; a new file of random data took 32 MB in 43 s. The same stalls are in the earlier logs:
           200 s to load a FASTA that otherwise loads in 28 to 48 s, and 288 s to write a table of hits.
           Then a second wrong turn. That scan was paused for five minutes, and when it continued it wrote
           the other 10.8 GB in 55 s (170 to 235 MB/s, 3.3 to 3.9 cores busy). The pause was taken for the
           cure and a watchdog was set to repeat it. On the next scan the track stalled after 5.7 GB; the
           watchdog paused it twice for five minutes, and both times the drive was still at 1 to 2 MB/s
           afterwards. Left alone, the stall ended by itself, 15 minutes after it began, and the other 6 GB
           went out at 215 MB/s. The pause did nothing that waiting would not have done.
           What the numbers support: this drive takes writes at 200 to 700 MB/s for a while, then nearly stops
           for 10 to 20 minutes, reads included, and resumes by itself. Between the end of one stall and the
           start of the next, 17 to 18 GB were written. A scan writes 12 GB, so nearly every run meets one
           stall, and an assembly with its scoring took 16 to 26 minutes, most of it the stall. A short
           write test shows none of this, and what the drive does during a stall was not established.
Decision:  no change to the method. The costs in the README hold when the disk keeps up, and it now says that
           a scan ends by writing a 10- to 13-GB file in one stream. Entry m and D9 are corrected.
Next:      none for rung 4 on this sample. Rung 5 is other samples.

### 2026-11-13 (n): a review pass over the day's claims

Question:  can a reviewer follow the findings and the reasons for the decisions from what is in the repository?
Run:       every headline number was traced to a table and the table to a script; see `experiments/README.md`.
Seen:      Six gaps. (1) Several numbers came from analyses typed once and not saved. They are scripts now and
           were run again: the known-issue and v1.2 comparison (`annotate_runs.py`), the planted breakpoints (in
           `eval_planted.py`), the counts behind the long-and-deep and short-call rules (`analyse.py`), the missed
           collapses and cluster precision (`details.py`), the HG01943 tables (`tables.py`), the jellyfish
           comparison (`compare_jellyfish.py`). All reproduced; two corrections: 46 events in neither parent, not
           "about 45", and the jellyfish table moves by a few k-mers between runs.
           (2) The classifier's history was prose. The classifier before its revision is kept in `scripts/dev/`
           and both are run on the same cached segments (`experiments/2026-11-13_threshold_sensitivity/`).
           (3) Entries h, i and l quoted counts from before later changes; each now says so.
           (4) Most thresholds had no stated origin. `docs/thresholds.md` lists every one as fitted, set from a
           count, or chosen. The sensitivity check found most on a plateau, and two chosen values that are not
           the best on these data (`min_seg_class` 20 against 10; `margin` 3 against 2). They were left alone:
           another change on the same data would be one more, and they are the first candidates for rung 6.
           (5) Findings were coordinates without evidence. For the 119 runs of Q100 that no read holds, the
           reads' own version was extracted (`reads_allele.py`): in 110 runs reads can be compared, at most one
           read agrees with the assembly in each, and 106 differ in length (28 in a homopolymer). The four on no
           list are a homopolymer, a 1-base insertion and two GA-repeat lengths. For HG01943 the "seven more
           joins like the known four" did not hold up: at the known joins the surplus copy repeats sequence from
           beside another join of the same scaffold; at none of the seven does it, and five are at gaps of 19 to
           795 kb. The record says so now.
           (6) There was no map from claim to table to script, and this log did not say how it was kept.
Decision:  no threshold changed in this pass. The records are regenerated from the run directories and are the
           reference where they and this log differ.
Next:      rung 6 with `min_seg_class` and `margin` decided beforehand.

### 2026-11-13 (m): the hapmer channel on the truth genome; the disk was not slow

Note:      the sentence below that later slowdowns "were not the disk either" is wrong, and so is the time
           given for one scan; entry o has the measurement. The drive was fast in the short test at 20:30 and
           stalled under the scans' 10-GB writes.
Question:  what does S3 flag on a genome whose phasing is right, and does it find planted haplotype swaps (D7)?
           Taken up after a doubt that the disk was still slow.
Run:       `scripts/run_hg002_trio.sh` (parents HG004 and HG003, counted in 5 minutes each), then
           `experiments/2026-11-13_hg002_trio/tables.py`. Outputs: DATA/work/hg002_v1.1/run35_trio and
           DATA/work/plant/run35_trio.
Seen:      The disk first: it had been reported slow from a test at 18:47 (2 MB/s), and that was repeated an
           hour and a half later without testing again. At 20:30 it wrote 545 MB/s. The cancelled runs were
           restarted.
           Later slowdowns that evening were not the disk either (still 400 to 650 MB/s): three scans at once
           compete for memory bandwidth and each ran ten times slower. One scan at a time takes 2 to 5 minutes.
           S3 on the truth genome: all 46 chromosomes on the right parent, no misplaced piece among 18, but 143
           phase-switch segments (28 with 10 sites or more, 10.9 Mb) where there should be none. The largest are
           the immunoglobulin loci on the maternal haplotype (up to 151 sites against 7): the mother's sample is a
           B-cell line that has deleted part of the haplotype she passed on. Of the 143, 111 lie where a parent's
           depth on two-copy k-mers is outside 0.7 to 1.5 of its usual depth. Seven are a handful of sites (5 to
           14) spread over 0.7 to 1.4 Mb each.
           Planted swaps: S3 finds 1 of 4 at 10 kb, 2 of 4 at 50 kb, 4 of 4 at 200 kb; the missing-haplotype call
           of S2 finds 11 of the 12 without parents.
           S2 with parents: a rule written without data made strong one-sided missing sequence
           high-confidence when a parent's reads held the k-mers. On the truth genome a parent holds the k-mers of
           208 of 211 strong clusters. Missing k-mers in neither parent: 5 events.
Decision:  D7. Hapmer sites count only where both parents are readable, and a switch needs sites at a tenth of
           the usual density (0.1 to 0.2 give the same result on the truth genome; 0.2 loses one planted swap):
           143 segments become 24 (0.4 Mb; 8 with 10 sites or more, 4 of them still the heavy-chain locus), and
           the planted swaps are found as before. The inheritance rule for missing sequence is removed.
           HG01943 with these changes: phase switches 156 to 32, the misplaced piece still called (148 sites
           against 0), the locus score unchanged at 5 of 5.
Next:      a phase switch at an immunoglobulin locus of a cell-line trio could be labelled as such, if the loci
           were given.

### 2026-11-13 (l): rung 1, HG01943 in HPRC release 2

Note:      entry m changed the hapmer channel and one missing-sequence rule after this was written. The final
           counts are in `experiments/2026-11-13_hg01943_trio/` (2,737 issue rows, 32 phase-switch segments).
           The "7 more joins" below turned out weaker candidates than this entry suggests: see that record.
Question:  on the published assembly with public reads, are the five defects of the HG01943 locus flagged without
           flooding it (GUIDE §8 rung 1; regression test R2), and what is reported genome-wide?
Run:       `scripts/run_hg01943.sh`: NYGC 30x CRAMs of the trio, HPRC's HiFi-to-assembly BAM read remotely.
           Record: `experiments/2026-11-13_hg01943_trio/`. Outputs: DATA/work/hprc_r2/HG01943.
Seen:      First run: 3 of 5 targets (the four joins, the misplaced piece, both collapsed stretches; one false
           duplication; no junction), 1 off-target call. The junction's reads had been placed within 1 bp, but as
           a weak one-sided cluster of 4 reads, because its far side is a high-copy repeat where reads are not
           recruited; the second false duplication was an ambiguous "3 of 4 copies" right at an unlinked join.
           After two general rules (weak missing sequence is reported when its k-mers are in neither parent;
           an ambiguous copy-number segment within 5 kb of an unlinked join is reported): 5 of 5, 2 off-target,
           pass. The published QC of this assembly scores 0 to 2 of 5.
           Genome-wide: 2,867 issue rows. One misplaced piece in the whole genome, the known one (281 maternal
           hapmer sites against 0 in a paternal scaffold). 34 of 42 scaffold joins have no linking long read, so
           an unlinked join alone is uninformative; 11 lie next to another issue, the 4 known and 7 more with a
           copy too many beside them. 156 phase-switch segments (19 high-confidence), 12.7 Mb. Of 2,184 runs of
           assembly k-mers that no short read holds, HiFi reads carry 1,072 and not 659.
Decision:  an unlinked join is high-confidence only next to another issue. The two rules above. R2 passes, but it is
           not an independent test of those two rules. Their cost in this genome is 2 segments and 46 events; the
           second rule's cost on a truth genome is not measured, because that needs HG002's parents.
Next:      the 7 other joins with a neighbouring expansion are candidates of the same error class; not examined.
           HG002's parents (HG003, HG004) are downloaded and `scripts/run_hg002_trio.sh` is ready: it gives the
           false-flag rate of the hapmer channel on the truth genome and its sensitivity on the planted swaps.
           It was started and stopped: after about 450 GB of writes in a day the USB SSD dropped to 2 MB/s.
           (Run two hours later: entry m.)

### 2026-11-13 (k): long reads settle what short reads cannot

Question:  when no short read holds an assembly k-mer, is the assembly wrong or did short reads fail (D1)?
Run:       the truth genome again with `--long-read-bam` pointing at the public HiFi-to-Q100 alignment (read by
           region, nothing downloaded but slices). Outputs: DATA/work/hg002_v1.1/run35_hifi; tables
           `unsupported_runs_hifi.tsv` and `hifi_at_short_losses.tsv` in
           `experiments/2026-11-13_hg002_q100_false_flags/`.
Seen:      First by hand at the 13 stretches of 1 to 3 kb where one haplotype's own k-mers have no short reads:
           HiFi reads carry all of those k-mers at 10 (the sequence is real), few or none at 2 (chr5 paternal
           188.49 Mb, chr18 maternal 23.78 Mb, both known Q100 issues), and one has too few reads to say.
           Then for all 1,123 runs of unsupported assembly k-mers with covered flanks: HiFi reads carry the k-mers
           of 957, do not carry those of 119, and 47 are unclear. Of the 119, 115 lie on a known Q100 issue
           interval and 27 were changed in v1.2; of the 957, 74 and 22. Four not-carried runs are on no list
           (chr13 paternal 28,112,400; chr15 maternal 46,844,785; chr17 maternal 9,027,454; chr22 paternal
           35,690,655), each with 23 to 62 HiFi reads running through and none holding the 4 or 5 tracked k-mers.
           An alignment running through a place does not show that the read holds the assembly's sequence
           there; counting the k-mers in the reads does. At a wrong join the opposite problem appears: the
           reads' primary alignments go to the other haplotype, secondary records carry no sequence, and only
           alignment (no read through, several clipped) can speak.
           Along the way the test with simulated long reads found a crash on releases without any run of N, and
           the first full run stalled because it read a whole chromosome's track once per place.
Decision:  D1 settled: short reads detect, long reads adjudicate by k-mer content. With `--long-read-bam`, a run
           that long reads do not carry is a BASE_ERROR (reads run through) or a FALSE_JOIN (none does); a run
           they carry is no issue; a short copy-number loss on carried k-mers is dropped. Without long reads,
           whole-copy calls under 5 windows are low confidence.
Next:      the four unlisted places deserve a look by someone with the ONT and Element data.

### 2026-11-13 (j): rung 4, real assemblies; the classifier revised

Question:  on assemblies with real errors, are the copy-number issues real and how many discordances are found
           (GUIDE §8 rung 4; D4, D6)?
Run:       `scripts/run_hg002_assemblies.sh` on seven HG002 assemblies with the 36x read database, each scanned
           with the truth genome's k-mers as a second read set; `scripts/eval_truth.py`, `scripts/scoreboard.py`.
           Record: `experiments/2026-11-13_hg002_assemblies/`. Outputs: DATA/work/hg002_assemblies.
Seen:      With the classifier of entries h and i: high-confidence calls about 85% confirmed, losses found
           123 of 169 in `hprc_year2`, but collapses 8 of 64. The missed collapses were long stretches of
           duplicated sequence with a clean whole-copy pattern (4- and 6-copy k-mers at 4.9 and 7.3, 1- and 2-copy
           k-mers concordant), called ambiguous because each k-mer class was allowed the full regional wander of
           depth by itself. Three changes, each checked on the truth and planted genomes before the next:
           (1) one regional depth factor shared by all classes of a segment, each class within 4% of it:
           collapses found 17 of 64, truth genome 15 whole-copy segments; but four large planted events were
           lost, because (2) minor classes are mixtures and vetoed the fit: classes holding under 10% of the
           k-mers no longer veto; (3) the regional factor is bounded at two standard deviations, after a +1 call
           on the truth genome that needed a factor of 0.79.
           Then, in the scores by size: 18 high-confidence surplus-copy calls under 5 kb, 1 confirmed; the same
           family as 13 on the truth genome (entry k). Calls on fewer than 5 windows are now low confidence.
           And with the reads on `hprc_year2`: missing alleles 96% true when strong; one-sided missing sequence
           46% when strong, 9% when weak (planted genome: 51% and 10%). Weak one-sided clusters are no longer
           issues, which also took the truth genome's issue list from 1,297 rows to 404.
           Final, seven assemblies: 4,117 of 4,160 high-confidence copy-number issues confirmed (99%; 737 of 770
           without `verkko_2023`, which holds 150 Mb of surplus sequence). Surplus copies of 5 kb and more: 72%
           to 80% of assessable discordances found. Collapses: 26% to 50%. Under 5 kb: 10% to 20%.
           Depth anomalies: 19,446, 6% confirmed. Short-read k-mer QV sits 2 to 6 below the QV by truth k-mers.
           The numbers in entries h and i are those of the classifier before this entry; the final ones are in
           the experiment folders: truth genome 2,792 segments (2,630 depth anomalies, 20 whole-copy, 142
           ambiguous), 404 issue rows, 49 high-confidence at their locus, litmus 23 of 20,237 (18 high);
           planted genome 147 signals found (119 high), 13 of 656 issues unexplained.
Decision:  D4 and D6 as in `docs/method.md` §3. Thresholds were changed on rungs 2 to 4 together, so none of
           these rungs is a held-out test any more; rung 6 (a second sample, frozen thresholds) is the open one.
           (That test was run the next day, on NA19240: entries p and s.)
Next:      seven more assemblies are downloaded and listed; they wait for a disk that writes. (Six were run
           later the same evening, entry o; the numbers above are those of the first seven, and the scoreboard
           in the experiment folder holds all thirteen.)

### 2026-11-13 (i): rung 2, errors planted in the truth genome

Note:      the counts below are those of the classifier and reporting rules at that hour. Entry j changed both.
           The final counts are in `experiments/2026-11-13_planted_errors/` (147 signals found, 656 issues).
Question:  is each planted error found as the right class, and does anything else change (GUIDE §8 rung 2; D1, D4, D6)?
Run:       `scripts/plant_errors.py` (111 edits in hg002v1.1: 39 tandem duplications, 8 extra sequences, 36 deletions,
           12 swaps, 12 inversions, 4 inversions through N), `scripts/run_sample.py`, `scripts/eval_planted.py`.
           Record: `experiments/2026-11-13_planted_errors/`. Outputs: DATA/work/plant.
Seen:      Copy-number changes are found from 5 kb in unique sequence (duplication 4/4, deletion 4/4) and from 10 kb
           in duplications (4/4); below 5 kb mostly not (2 kb: 3/16). Identical extra sequences: 8/8 at 10 and 50 kb,
           partners 4/4. Missing haplotype after a deletion or a swap: 34/40 from 5 kb, 5/8 at 2 kb. Inversions:
           0/32 breakpoints as MISSING_JUNCTION (the homologue still holds the true adjacency); the 24 joined
           without N are all runs of unsupported assembly k-mers, the 8 joined through N have no k-mers to show.
           119 of 146 found signals are high-confidence. Of 1,582 issues, 276 belong
           to an edit, 1,269 are those of the unedited genome, 10 are at a homologous stretch, 27 are new (21
           MISSING_SEQUENCE, mostly 3 to 5 reads).
           Two defects showed up and were fixed here. (1) An HMM state that involves only k-mers of multiplicity 3 or
           more costs nothing in windows without such k-mers, so segments ran on (to the end of a simulated
           sequence) and were then labelled irregular; segments now use only windows that test their state. (2) An
           identical extra copy has no k-mers of its own, so "one copy too many" and "two thirds of the depth" could
           not be told apart (1/8 found at 10 kb).
Decision:  D4, D6. Added a step to S1: locate each candidate segment's k-mers in the release (`cpk locate
           --regions`), list the other copies, and test the k-mers unique to those copies at one copy against the
           segment's depth ratio (`copyproof/copies.py`). Ambiguous segments at least 8 windows long whose
           whole-copy reading changes depth 1.5-fold or more are reported at low confidence: the unedited genome has
           one such segment in 5.3 Gb, against 97 short dips to half depth. An unsupported run alone stays
           unreported (see h); inversions need the long-read audit.
Next:      rung 4. A planted genome with long reads simulated or re-aligned would test FALSE_JOIN; not done.
           (Done a day later with real reads aligned again: entry q.)

### 2026-11-13 (h): rung 3, the truth genome itself

Note:      the counts below are those of the classifier and reporting rules at that hour. Entries j and k
           changed both. The final counts are in `experiments/2026-11-13_hg002_q100_false_flags/` (2,792
           segments, 404 issue rows, 49 high-confidence at their locus; the litmus is unchanged at 0.11%).
Question:  what does copyproof flag on T2T-HG002 Q100 v1.1 with HG002's own reads (GUIDE §8 rung 3; D1, D5, D10)?
Run:       `scripts/run_hg002_truth.sh`, `experiments/2026-11-13_hg002_q100_false_flags/analyse.py`,
           `scripts/sd_boundary_litmus.py`. 711.6 million 151-bp reads (107.5 Gb). Record in that folder.
Seen:      Depth per copy 13.39. Assessable 88.7% (679 Mb masked: 94.8% of centromere and HSat annotation, 38.5% of
           segmental duplications). The HMM finds 2,791 departing segments; 2,597 are depth anomalies (one factor
           for all k-mer classes, or no regular pattern), 14 are whole-copy changes, 180 are ambiguous (27 of
           those reported). Litmus (denominator of entry g): 23 of 20,237 anchored duplication boundaries have an
           issue within 5 kb (0.11%; 19 high-confidence, 0.09%); target was 2%.
           Issues: 1,287, of which 94 high-confidence at their locus (47 per haplotype genome) and 646
           low-confidence, 558 of those MISSING_SEQUENCE with 3 to 5 reads. Read k-mers absent from the assembly:
           9.4 million solid ones, nearly all artefacts in four groups (adapter read-through; slippage at short
           tandem repeats; errors of k-mers read thousands of times, the mitochondrion alone giving 135,000;
           one-strand miscalls, mostly T to G, 13,102 loci). Assembly k-mers with no read: 13,044 runs, 1,123 with
           covered flanks; of 160 sampled, HiFi reads run through 157 and the other 3 sit at rDNA gap edges.
           Short-read k-mer QV of this genome: 52.4, a floor of the chemistry, not the assembly's quality.
           High-confidence copy-number calls include the first 60 kb of chr1 on both haplotypes (3 to 4 copies more
           in the reads), eight 1 to 2 kb stretches whose haplotype-specific k-mers have no reads (two on known
           Q100 issues), and immunoglobulin loci (V(D)J deletion in the B-cell line: source discordance).
Decision:  D5 result 0.11%. D10: no change of course. D1: short reads detect; long reads are needed to say whether an
           unsupported run is a false join, and help for single-class half-depth segments. D6: a depth factor is
           not an issue; ambiguous segments need support; unsupported runs need a second witness.
Next:      rung 2.

### 2026-11-13 (g): D5 fixed before the 35x truth run

Question:  what is the denominator of the false-flag litmus (GUIDE §8 rung 3, decision D5)?
Run:       none; written down at 14:20, before the 35x database existed.
Seen:      n/a.
Decision:  D5. Denominator: every boundary of an interval of `hg002v1.1.SDs.013025.merged.bed` whose flank outside the
           duplication is at least 5 kb long (to the next duplication or the sequence end) and free of centromere and
           HSat annotation within 5 kb. A boundary is flagged when a copyproof issue of class COLLAPSE, EXPANSION,
           UNSUPPORTED, MISSING_JUNCTION, MISSING_HAPLOTYPE or FALSE_JOIN lies within 5 kb. Report the rate for all
           issues and for high-confidence issues, next to issues per haplotype genome outside the mask.
           Script: `scripts/sd_boundary_litmus.py`.
Next:      run rung 3 at 35x.


### 2026-11-13 (f): S2, read k-mers the release lacks

Question:  can solid read k-mers absent from the release be localised and classified (GUIDE §3 S2)?
Run:       `copyproof/missing.py` on the 18x and 36x truth runs; `cpk recruit`, `cpk locate`.
Seen:      At 18x the first version recruited 2 million reads (its cap) for a genome that should lack nothing.
           Filters were added one at a time, each after looking at what the reads were: adapter trimming at
           counting (TruSeq read-through makes solid k-mers found in no genome); a low-complexity filter (tandem
           units of 1 to 6 bases); a ceiling of 3.5 copies; a set of high-copy k-mers by multiplicity and by read
           depth, applied per read and per hit; a strand-balance filter. Clustering by shared k-mers made one giant
           cluster; clustering by anchored locus does not. Recruiting took 708 s until untracked k-mers were
           skipped; classifying 622,000 reads took over 10 minutes until chaining was vectorised (33 s).
           A junction is placed within 12 bp on simulated data.
Decision:  S2 as in `docs/method.md` §4. MISSING_HAPLOTYPE (three or more missing alleles within 10 kb) is the most
           useful class: it finds a missing or overwritten haplotype with no parents.
Next:      rung 3 at 36x.

### 2026-11-13 (e): S1, how to tell a copy change from a depth change

Question:  what model of read counts along the assembly separates copy-number errors from uneven depth (D4)?
Run:       truth genome at 18x (one read file), then 36x; `copyproof/cn.py`.
Seen:      A first HMM with whole-copy states only called about 1,000, then 2,400 segments on the truth genome:
           every dip in depth became a lost copy. Changes, in order: a mask (too few usable k-mers, more than half
           above the multiplicity cap, GC factor below 0.5, short islands); multiplicative states for depth
           factors next to the additive ones; a classifier on the summed evidence of each segment with a test of
           adequacy, not only a likelihood ratio; the commonest class must itself follow a whole-copy change;
           "absent" only for 20 windows or more (263 short dropouts otherwise, 1 true); which classes follow a
           change is part of the hidden state (drawn per window, it taxed every window and hid collapses among
           high-copy k-mers). A local depth baseline from low-copy k-mers was tried and switched off: the copies of
           a multi-copy k-mer lie elsewhere, so local depth does not predict them (truth-genome calls 17 to 40).
Decision:  D4: an HMM over 1-kb windows with a concordant state, additive states (+1, -1, +2, each for k-mers of
           multiplicity at least 1, 2, 3 or 5) and depth factors (0, 0.25, 0.5, 0.75, 1.25, 1.5, 2), Student-t
           noise, then classification per segment into CN, CN_OR_DEPTH, DEPTH, ABSENT, IRREGULAR. Emissions are not
           negative binomial as the guide leaned: the variance is derived (entry d).
Next:      S2.

### 2026-11-13 (d): the count model

Question:  what is the variance of a window's summed k-mer counts (GUIDE §3 S1)?
Run:       truth genome, 18x and 36x; `copyproof/model.py`, `copyproof/windows.py`.
Seen:      Fitting one overdispersion per class gave 118: neighbouring k-mers share reads, so their counts are far
           from independent, and heterozygous k-mers come in runs of up to 31. The covariance of two k-mers d bases
           apart is depth x (1 - d / R), R being the k-mer starts per read; summing it over all pairs of a class in
           a window gives a weight V, and Var(S) = omega x mu x V + (psi x E)^2 fits with omega between 1.0 and 4.4
           and psi = 0.077 at 36x. Checked against brute force. Copies per class come out within 2.5% of the
           multiplicity for classes 1 to 8.
           Depth per copy needs no peak fitting: it is half the median count of k-mers found once in each
           haplotype (13.39 at 36x). X and Y in a male need no special case.
Decision:  the model of `docs/method.md` §2.
Next:      segmentation.

### 2026-11-13 (c): rung 0, a synthetic trio

Question:  does each channel find a planted error of its class in simulated data (GUIDE §8 rung 0)?
Run:       `copyproof/sim.py`, `tests/` (30 tests, about a minute).
Seen:      A 600-kb diploid genome with a collapsed duplication, a false duplication, a dropped stretch, a
           haplotype switch and 10 kb of foreign sequence: each is found once, on the right haplotype, as the right
           class; the homologous stretch is a `partner`; the de novo junction is placed within 12 bp and is absent
           from both parents; nothing else is flagged. A second case holds an identical extra sequence.
Decision:  the tests are the regression suite; every later change ran against them.
Next:      real data.

### 2026-11-13 (b): what it costs

Question:  wall time and memory on whole genomes (D9).
Run:       Apple M1 Max, 10 cores, 64 GB. `experiments/2026-11-13_engine_validation/`.
Seen:      Counting 107.5 Gb of gzipped FASTQ: 304 s, 20.4 GB. Counting a 30x CRAM through samtools: 29 minutes
           (decoding, with the machine busy). Scanning a 6-Gb diploid release: 93 s, 17.3 GB. Windows: 71 s with 6
           processes. Copy number with the copy lookup: about 3.5 minutes. Missing k-mers: one more pass over the
           reads. A k-mer database is 6.5 to 7 GB and serves every assembly of the sample.
Decision:  D9: counting dominates, as expected, and is cheap enough that region-mode scans are not needed.
Next:      none.

### 2026-11-13 (a): one k-mer engine instead of existing counters

Question:  reuse meryl, KMC or jellyfish, or build (D8)?
Run:       `engine/` (Rust), `tests/test_engine.py`, `experiments/2026-11-13_engine_validation/`.
Seen:      Every channel needs the same two products: read counts of the assembly's k-mers laid out along the
           assembly, and the read k-mers the assembly lacks. A counter of all k-mers needs hundreds of GB of
           temporary space per read set. Tracking the k-mers whose hash is a multiple of 4 and counting those
           exactly gives the same information (neighbouring k-mers share reads) in one pass and 20 GB. Against
           jellyfish 2.3.1 on 4 million reads: 13,534,076 of 13,534,369 tracked k-mers identical, 292 higher by one
           (Bloom filter), one saturated; none missing, none lower.
Decision:  D8: build (`cpk count | scan | recruit | locate`). D2: k = 31 throughout; other sizes were not tried.
Next:      the count model.

### 2026-11-13: guide written, resources checked

Question: what public data can drive each rung of the validation ladder (GUIDE §8)?

Run: listings of the HPRC data tables, the HGSVC3 release and working folders, and the HG002 Q100 folders. Every entry in resources.tsv was checked on this date.

Seen:

1. HPRC publishes, for every R2 haplotype, gap BEDs, segdup and censat annotation, chains to GRCh38 and CHM13, Flagger's read-to-assembly BAMs and high-clip bigWigs. S3–S5 can therefore start on HPRC R2 without realignment.
2. A known-issue BED exists for hg002v1.1 (3,172 intervals, 38.8 Mb). Rung 3 can separate known truth issues from new flags.
3. hg002v1.2 is public, with a chain to v1.1. Loci fixed between the versions are natural positives.
4. 24 HG002 assemblies have GQC outputs against v1.1, giving real, labelled errors for rung 4.
5. HGSVC3 ships unassigned and disconnected sequence in separate files. S1 needs to count it, or it will report false collapses.

Decision: none yet; these are inputs for M0–M2.

Next: M0. Re-run both case drivers and checksum the HG002 inputs.
