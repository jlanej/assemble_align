# A label for missing alleles that part of the cells carry: what it marks in finished runs

**Question.** Two records found that a third to a half of the strong missing-allele calls on two
HPRC releases are alleles in neither parent's reads, and that the long reads those releases were
built from hold nearly all of them beside the release's sequence, as a change in part of the cells
gives (`../2026-11-14_missing_alleles_by_parent/README.md`,
`../2026-11-14_missing_alleles_long_reads/README.md`). The review asked for a rule that labels such
alleles before any release is scanned (`../../UPDATE_2026-11-16.md`, step 2). The rule is now in
`src/copyproof/calls.py`. What does it label in the finished runs, beside what the long reads and
the truth genome say of the same alleles? And does it change any call of 0.1.0?

**This is not a test of the rule.** HG002, HG01943 and NA19240 were all looked at for this question
before the rule was written, and its terms come from them. Every number below is in-sample. The
pilot scan is the rule's first test.

Nothing was run again. The calls were made again from the stored tables of finished runs, by the
function the pipeline uses.

**The rule.** A missing allele that is an issue of its own gets the label `part_of_cells` when two
terms hold:

- *a.* no tracked k-mer of the placement is in either parent's read database;
- *b.* its read count is below the depth of one copy, as the run's `summary.json` gives it.

The label is a column of `issues.tsv`. Class, role, confidence and score are untouched. Long reads
are not used: what a release's own long reads hold at a labelled allele is left to the adjudication
of the pilot scan. How each term was arrived at, and what was decided against, is in
[`../../docs/thresholds.md`](../../docs/thresholds.md) and NOTEBOOK entry x.

**Inputs** (`runs.tsv`). The six runs of the record on the parents' reads, each with the child's
short reads and both parents':

| Run | Genome audited | Depth of one copy | Strong missing-allele placements |
|---|---|---|---|
| `HG002_hprc_year2` | HG002, the assembly `hprc_year2` | 13.392 | 996 |
| `HG002_truth_genome` | HG002, T2T Q100 v1.1 | 13.391 | 74 |
| `HG01943_release` | HG01943, HPRC release 2 | 14.225 | 1,701 |
| `NA19240_release` | NA19240, HPRC release 2 | 13.638 | 1,773 |
| `HG002_truth_genome_planted` | the truth genome with 111 planted errors | 13.391 | 2,093 |
| `NA19240_release_planted` | NA19240's release with 115 planted errors | 13.638 | 4,431 |

Also read: the two row-by-row tables that the long-read record wrote beside its fetched reads
(`placements.tsv`, `other_rows_of_the_events.tsv`), which hold the long-read group of every strong
placement of the two releases; and `calls.py` as it stands in commit `c45117e`, which carries the
tag `copyproof-0.1.0`.

**Run.**

    .venv/bin/python experiments/2026-12-04_part_of_cells_label/tables.py DATA experiments/2026-12-04_part_of_cells_label

It needs the repository's git history for the commit named above, reads small tables only, writes
nothing under `DATA`, and takes 2 seconds.

**Terms.** As in the two records: a *placement* is one row of a run's `missing_clusters.tsv`, an
*event* is the placements that hold mostly the same reads (`twin_group`; usually the two
haplotypes' places of one allele), *strong* is 6 reads or more and 5 tracked k-mers or more, *in a
parent's reads* means half or more of the placement's tracked k-mers are in the mother's or in the
father's read database, and the *read count* is the median count of those k-mers in the child's
reads. Term a is stricter than "in neither parent's reads" as the records count it, which is under
half in each. *Labelled* is what `issues_from_missing` labels when the calls are made again from the
stored cluster table with the hints the pipeline gives it. A placement that lies in a run of three
or more alleles is reported with them as a `MISSING_HAPLOTYPE`; it is not an issue of its own and
cannot be labelled.

## Result

**The calls of 0.1.0 are unchanged** (`against_0.1.0.tsv`, `runs.tsv`). The issues of the
missing-k-mer channel were made again from each run's stored tables, 8,168 in the six runs, and
every one is in the run's stored issue list with the same sequence, start, end, class, role,
confidence, score and channel. Made by the function of 0.1.0 and by the one here, the eight columns
are the same in all 8,168. The summary and the evidence are the same too, except at the missing
alleles with no k-mer in either parent's reads (86, 40, 732 and 1,185 issues in the four audited
runs): there both are longer and begin with what 0.1.0 writes. No other issue has text added.

**What is labelled** (`labelled_placements.tsv`). Strong missing-allele placements in neither
parent's reads, as the records count them:

| Run | Placements | No k-mer in either parent (a) | And below one copy (a and b) | Labelled | Events: all, with a labelled placement |
|---|---|---|---|---|---|
| HG002, `hprc_year2` | 71 | 71 | 60 | 60 (85%) | 38, 32 |
| HG002, truth genome | 34 | 34 | 32 | 32 (94%) | 18, 17 |
| HG01943, release | 545 | 545 | 541 | 535 (98%) | 276, 271 |
| NA19240, release | 922 | 911 | 899 | 884 (96%) | 460, 441 |

The step from the third column to the fourth is the placements inside a missing haplotype: 6 on
HG01943 and 15 on NA19240. Of the weak placements in neither parent's reads (17, 8, 197 and 298),
12, 6, 191 and 283 are labelled.

**Nothing in a parent's reads is labelled** (`labelled_placements.tsv`, `planted_control.tsv`,
`checks.tsv`). Of the 2,972 strong and 1,014 weak placements in a parent's reads in the four runs,
none is labelled. Errors planted in two genomes made 4,677 strong and 547 weak placements, all in a
parent's reads; none is labelled. No issue of another class carries the label, and on every
missing-allele issue the label is exactly the two terms.

**Beside the long reads of the two releases** (`events_by_long_reads.tsv`). The 736 events in
neither parent's reads, by the group the long-read record sorted them into from the long reads each
release was built from:

| Long reads at the event | Events | Labelled | Not labelled |
|---|---|---|---|
| a minority hold the allele | 73 | 72 | 1 |
| about half hold it | 643 | 622 | 21 |
| nearly all hold it | 2 | 2 | 0 |
| no long read holds it | 3 | 2 | 1 |
| too few reads to say | 15 | 14 | 1 |
| all | 736 | 712 | 24 |

- The rule labels 712 of the 736 events: 441 of 460 on NA19240 and 271 of 276 on HG01943. All but
  one of the 712 are labelled at every strong placement.
- Of the 716 events where the long reads hold the allele beside the release's sequence, 694 are
  labelled.
- Of the 712 labelled events, the long reads sort 694 that way. They sort 18 another way: 14 have
  too few reads, at 2 nearly all long reads hold the allele, and at 2 none does. So where the long
  reads can say, they speak against the label at 4 of 698 events. The 2 where nearly all hold the
  allele are what an error of the assembly gives, and the rule labels both.
- Of the 1,198 events in a parent's reads, none is labelled.

**What is not labelled, and why** (`not_labelled.tsv`, one row per placement;
`events_by_long_reads.tsv`). The 24 events left out on the two releases:

| Reason | Events | Their long reads |
|---|---|---|
| a k-mer in a parent's reads (term a) | 6 | about half 4, none 1, too few 1 |
| read count at one copy or more (term b) | 8 | about half 7, a minority 1 |
| inside a missing haplotype | 10 | about half 10 |

All 6 of the first row are on NA19240: its 11 strong placements that the records count as in
neither parent's reads and that have a k-mer in one. In the four audited runs 61 strong placements
in neither parent's reads are not labelled: 11 for term a, 29 for term b and 21 inside a missing
haplotype.

**Term b is weak, and on the two releases it only costs labels** (`labelled_placements.tsv`,
`planted_control.tsv`, `not_labelled.tsv`).

- A read count below one copy does not show an allele of part of the cells. Of the strong
  placements in a parent's reads, 470 of 925, 39 of 40, 570 of 1,156 and 414 of 851 have one. So
  have 967 of 2,019 and 1,242 of 2,658 placements made by planted errors, which are alleles of
  every cell. What keeps those from the label is term a.
- The term takes out 29 strong placements with no k-mer in either parent: 11, 2, 4 and 12. Their
  read counts are 1.03 to 1.39 of the depth of one copy.
- On the two releases those are 8 events, and the long reads hold the allele beside the release's
  sequence at all 8.
- On `hprc_year2` the truth genome holds all 11 (`truth_genome_holds.tsv`), against 40 of the 60
  that are labelled. That is the one place where the term separates anything.

**HG002 and its truth genome** (`truth_genome_holds.tsv`). On `hprc_year2` the truth genome holds
the allele at 40 of the 60 labelled strong placements. The scoring of rung 4 counts those 40 as true
calls: the reads carry an allele that the truth genome holds and `hprc_year2` lacks. The label does
not say they are false. If the allele is in part of the cells, an assembly that holds it and one
that holds the other allele are both right for the DNA they were built from. No long reads were
looked at for HG002, so whether these 60 are of that kind is not known. On the truth genome itself
32 of 34 strong placements are labelled.

**In the issue lists** (`issues_with_and_without.tsv`). High-confidence `MISSING_ALLELE` issues, and
what is left of them without the labelled ones:

| Run | Issues | Labelled | Left | The whole list: issues, labelled |
|---|---|---|---|---|
| HG002, `hprc_year2` | 734 | 60 | 674 | 1,442, 72 (5%) |
| HG002, truth genome | 62 | 32 | 30 | 434, 38 (9%) |
| HG01943, release | 1,085 | 535 | 550 | 2,737, 726 (27%) |
| NA19240, release | 1,258 | 884 | 374 | 2,438, 1,167 (48%) |

The last column counts labelled issues of either confidence. The labelled issues stay in the list
and in its counts; the label lets a reader count with them or without.

## What was learned

1. **0.1.1 makes the calls of 0.1.0.** In six runs no column of a call differs, and text is added
   only at missing alleles with no k-mer in either parent's reads.
2. **On the two releases the label takes in nearly all of the kind it was made for**: 712 of 736
   events, and 694 of the 716 that the long reads show beside the release's sequence.
3. **Without long reads it also takes in the few that are something else.** Of 698 labelled
   events that the long reads can sort, 4 are sorted against the label, 2 of them as an error of
   the assembly would be. The label rests on the parents' reads and the read count; it does not
   replace a look at the release's own long reads.
4. **The parents' reads carry the rule.** Nothing in a parent's reads is labelled, by
   construction and by count. The read count alone would label half of all inherited alleles that
   a release lacks.
5. **The stricter test for the parents costs 6 events on NA19240**, 4 of which the long reads
   show beside the release's sequence.
6. **A label changes what the count of true calls on HG002 means.** Of the 60 labelled strong
   placements on `hprc_year2`, the truth genome holds 40.
7. **On a cell line with many such changes the label covers about half of the issue list**: 1,167
   of NA19240's 2,438 issues.

## What this does not show

- That the rule holds on another person. Nothing here is held out, and no number here was
  predicted before it was seen.
- That a labelled allele is in part of the cells. At 4 labelled events the release's own long
  reads say otherwise, 14 have too few long reads, and for HG002 and for events with only weak
  placements no long reads were looked at.
- A run of 0.1.1 on real data. The six runs are those of November, and none was made again. The
  calls were made again from their stored tables by the pipeline's own function, which gives back
  every stored issue of the channel; the rest of the pipeline was run with the label on synthetic
  data only (`tests/test_pipeline.py`).
- Whether term b should stay as it is. It separates on HG002 and only costs labels on the two
  releases; three samples of two kinds cannot say which is the rule and which the exception.
- What a parent's reads miss. Where a parent's reads do not cover a place, an inherited allele has
  no k-mer in them. The planted errors, all in a parent's reads, lie at about a hundred places of
  each genome and do not probe this.
- Alleles of a sample without both parents' reads, changes in fewer cells than the channel places
  (7 reads, half a copy), changes that a release took in, and the 21 placements here that lie
  inside a missing haplotype. The rule cannot label any of these.

## Elsewhere in the repository

- `src/copyproof/calls.py`, `pipeline.py` and `cli.py` hold the label; the version is 0.1.1.
- `../../docs/method.md` (section 4), `../../docs/outputs.md` and `../../docs/thresholds.md`
  describe it; `../../README.md`, "What is open", moves the rule from "to decide" to what was
  settled, and NOTEBOOK entry x records the decision.
- `tests/test_channels.py` and `tests/test_pipeline.py` test the rule on synthetic data.

## Files

- `tables.py`: writes every table below from the run directories.
- `runs.tsv`: the six runs, and how many issues of each stored list are made again.
- `against_0.1.0.tsv`: the issues by the function of 0.1.0 and by this one, column by column.
- `labelled_placements.tsv`: missing-allele placements by strength and the parents' reads: how many
  pass each term, how many are issues of their own, how many are labelled.
- `issues_with_and_without.tsv`: missing-allele issues by role and confidence, with the labelled
  ones counted and taken off.
- `events_by_long_reads.tsv`: the events of the long-read record by long-read group, labelled or
  not, per release and summed.
- `not_labelled.tsv`: the 61 strong placements in neither parent's reads that are not labelled,
  with the reason, the long-read group of the event and, for `hprc_year2`, whether the truth genome
  holds the allele.
- `truth_genome_holds.tsv`: `hprc_year2`, labelled or not, by whether the truth genome holds the
  allele.
- `planted_control.tsv`: the placements that planted errors made.
- `checks.tsv`: the label against the two terms applied to the cluster rows; the events counted as
  the long-read record counts them.
