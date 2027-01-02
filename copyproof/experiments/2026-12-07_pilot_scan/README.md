# Pilot scan of HPRC release-2 samples, part 1: five samples

Run on 2026-12-21 and 2026-12-22 with copyproof 0.1.1 (tag `copyproof-0.1.1`, [`FROZEN_TAG`](FROZEN_TAG)).
This is the record of part 1 of the pilot that [`PREREGISTRATION.md`](PREREGISTRATION.md) declares
and [`PLAN.md`](PLAN.md) plans. Part 2, the seventeen drawn samples, has not run; whether it runs
is the maintainer's decision.

On 2026-12-24 the rows for missing alleles were made anew from the tables of part 1, an allele a
row (section 1, "The rows for missing alleles, an allele a row"). What was written before that day
stands as it was, and its numbers are of the first lists, which are unchanged.

The record has four parts, kept apart:

1. **What the five releases hold that their own reads do not support**: the list of places of each
   sample, with the evidence for each place. The list was fixed before the first sample ran; some
   of its columns and tables were added after results had been seen, and are marked.
2. **The declared comparisons**: every number that section 3 of the pre-registration declares, with
   its verdict, those that do not hold among them.
3. **Reported without a prediction**, as section 6 lists it.
4. **Looked at afterwards**: what was made after results had been seen. None of it is a declared
   number.

Every number below is in a table of [`part1/declared/`](part1/declared/) (written by the declared
script, `tables.py pilot`) or of [`part1/afterwards/`](part1/afterwards/) (copied from the samples'
folders by `record_tables.py`; [`part1/afterwards/FILES.tsv`](part1/afterwards/FILES.tsv) names the
script that made each).

## In short

What part 1 found, with the section that has each number.

- **The lists are examples, not a count.** They name 3,561 places on the five releases at which a
  release's own reads do not support it (section 1). A place is listed only where the method's
  rules are met. The lists do not say how many errors a release has, and the pilot has not
  measured what share of them the method names.
- **The best-supported kind is the wrong base.** 480 listed wrong bases pass every step of support
  that their sample has a witness for: no short read holds the release's bases, nearly all long
  reads hold one other version, and neither the parents' reads nor another assembly of the person
  holds the release's (section 1). The release's nanopore reads, a second kind of long read, do
  not carry the release's bases at 433 of them (section 4).
- **HPRC's own calls name few of the places where a release is one base too long or too short.**
  Set beside seven runs of Flagger and NucFlag from HPRC's bucket, 557 of the 853 listed wrong
  bases of that kind lie at no call, and 39 at a call of 1,000 bases or fewer. Of the 969 with an
  exchanged base or a length off by two bases or more, 37 lie at no call and 825 at a call of
  1,000 bases or fewer. Among the 480 best supported, 211 of 285 lie at no call against 1 of 195
  (section 4). This was looked at after the results.
- **The rows for missing alleles have known faults**, which are counted (section 1, "Known faults
  of the lists"). They were made anew on 2026-12-24 (the next point). The 1,522 rows stand for 959
  alleles. At 648 rows more long reads hold the release's sequence than the allele. 240 alleles
  have the pattern of a change that part of the cells carry, or of reads from another copy of the
  sequence; 114 of them are of NA19036, which has no parents and so no label for such a change,
  and the pattern proves no cause. At 222 of 584 exchanged bases the row lies on the base beside
  the base in question. 158 alleles have a place at which nearly all long reads hold the allele
  and none the release's sequence.
- **With an allele a row, the lists name 2,747 places** (added on 2026-12-24; section 1, "The rows
  for missing alleles, an allele a row"). Of the 959 alleles, 708 are in the new lists, each once,
  and 690 of them with their position from the long reads' alignment; 240 with the pattern are in
  a table of their own, 114 of them of NA19036; 11 are no longer listed, because only a minority
  of the long reads hold them. Of the 396 listed alleles at which a release is one base too long
  or too short, 373 lie at no call of any of the seven runs of HPRC's tools, by the list's own
  rule. Every one of the 266 with an exchanged base lies at a call, at 193 of them a label of a
  possibly heterozygous site alone.
- **Of the declared comparisons**, 17 of the 20 verdicts of the held-out test hold on the three
  named samples. The three that do not are one comparison, the surplus copies found: 172 of 248
  against 117 of 127 predicted. The label for a change in part of the cells does not hold, 351 of
  421 against 694 of 698. The four verdicts of the phase audit hold (section 2).
- **Not made**: the blind review, the two overlap tables with HPRC's calls, and part 2.

## What was fixed, and when

Times of a push are GitHub's, from the repository's activity record; [`prereg.sha256`](prereg.sha256)
has each with the checksums of the files and a line on what stood then.

| What | Reached GitHub | What had been seen by then |
|---|---|---|
| The pre-registration, the plan, the driver, the declared scripts and tables (commit `e5e5ac8`) | 2026-12-08T17:58:45Z | No pilot sample had been downloaded or opened |
| Part 1 as it is run, the list and its evidence, what followed from a review of the method (`6f97af7`; section 7, the entries of 2026-12-21) | 2026-12-22T02:08:50Z | Written by 17:37 CST on 2026-12-21, while the first sample's scored run was under way and had written no result, but for three scripts written after that. When it reached GitHub, HG00733 had finished and its results had been read |
| What was added after the first results (`2727c15`, `3a76687`, `cdc326e`; section 7, the entries of 2026-12-21 and 2026-12-22) | 2026-12-22T21:44:51Z | Four samples had finished and their results had been read; HG02615 had been fetched and had no result |

So the declared numbers were fixed thirteen days before the first download. The list and its
evidence were fixed before a result existed, but reached GitHub after the first sample's results:
for that there is the local clock and no outside witness. What section 7 dates after the first
sample's results, from 19:24 CST on 2026-12-21, was written on results and is reported as looked
at afterwards. What section 7 dates from 16:28 CST on 2026-12-22 on (the words of one table, a
script that copies tables, a corrected count, and the entry on the review of the method) was
written after the push of 21:44:51Z and reaches GitHub with this record.

Nothing under `src/`, `engine/` or `scripts/` changed during the pilot; the driver checks this
at the start of every call, and the engine's binary has the checksum of the tag
(`feeca50c37efa52efcc9491a582a11e9355277a11292a81cf3562eea7cfa835b`).

## The samples, and what was run

| Sample | In part 1 as | Population | Parents' reads | Release | QV of the release by its reads | Issues, scored run | Places asked of the long reads |
|---|---|---|---|---|---|---|---|
| HG00733 | named | PUR | yes | hifiasm, trio | 51.43 | 1,750 | 3,000; 5,019 in the second pass |
| HG02818 | named | GWD | yes | hifiasm, trio | 50.09 | 2,157 | 3,000; 4,569 in the second pass |
| NA19036 | named | LWK | no | hifiasm, Hi-C | 49.33 | 1,342 | 1,982 |
| HG01258 | chosen | CLM | yes | hifiasm, trio | 51.24 | 1,669 | 2,178 |
| HG02615 | chosen | GWD | yes | hifiasm, trio | 52.29 | 548 | 1,474 |

(`part1/declared/runs.tsv`, `samples_run.tsv`; `part1/afterwards/SAMPLE.checks_after_the_scored_run.tsv`.)

The three named samples are those of the pre-registration. The fourth and fifth were to be the
first two of the draw. On 2026-12-21, before any file of a pilot sample was fetched, the maintainer
put HG01258 and HG02615 in their place, because other assemblies of them exist from other reads
(section 7, "the fourth and fifth samples of part 1"; [`judges.tsv`](judges.tsv)). They are no
random sample, and part 1 therefore holds no drawn sample.

Each sample went through the driver, one at a time, with every stage but the last, which removes
files: fetch, check of every published MD5, count, the scored run with short reads, the run with
long reads, the long-read check, the review's candidates, and for a named sample the scoring
against its two HGSVC3 assemblies, the planted errors, and for HG00733 and HG02818 the phase audit
of their Verkko assemblies. Per sample that took 152 to 285 minutes, of which 14 to 110 were the
fetch (`part1/declared/timings.tsv`). Every file with a published MD5 matched it when its sample's
stages began (`part1/afterwards/SAMPLE.inputs.md5.tsv`); NA19036 needed three fetches for that
(see "What went differently").

The run with long reads asks the release's own HiFi reads about every run of the release's k-mers
that no short read holds, up to 3,000 places. HG00733 and HG02818 have more, and a second pass
asked at all of them; their lists below are of the second pass, the declared numbers of the
declared run.

## 1. Places that a release's own reads do not support

`the_list.py` names every finding of a sample once, at the place its own reads point to, with what
the short and the long reads hold there, where the place lies by HPRC's annotation of the release,
and the calls of HPRC's own quality control there (section 7, "the list of places, and a sheet of
the long reads at a place"). A sheet is drawn of the long reads at each place. The lists are
`part1/afterwards/SAMPLE.not_supported_by_its_reads.tsv` and `.bed`.

**A list holds examples, not a count.** A place is listed where the method's rules are met. For a
wrong base that is a run of the release's k-mers that no short read holds and that the long reads
do not hold either, by the package's bounds. For an allele it is k-mers of the reads that no
sequence of the release holds, at high confidence, with a long read that holds the allele at the
place. What does not meet a rule is not listed, whether it is an error or not. A list therefore
does not say how many errors a release has, and the pilot has not measured what share of them the
method names. A review of the method on 2026-12-22 expects it to name 1 to 4 of every 100 wrong
bases of a release; that figure is the review's and was not checked for this record.

**The calls of HPRC in a list are of two runs.** The list's two columns hold the calls of the two
files that HPRC's index of release 2 names for a sample: the conservative track of Flagger v1.2.0
and NucFlag v0.3.3, both run on the HiFi reads. HPRC's bucket holds five more runs of the two tools
on the same releases, of Flagger v1.2.0 and v1.2.1 and of NucFlag v1.0.0-a2. Where this record says
"the two runs that the list compared", it means these two files, and where it says "the seven
runs", these seven; section 4 sets the lists beside all of them.

| Kind | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Alleles in the reads that the release lacks | 591 | 224 | 234 | 353 | 120 |
| Bases in the release that its reads do not hold ("wrong bases") | 473 | 498 | 305 | 309 | 237 |
| Stretches of one haplotype that the release lacks | 14 | 37 | 4 | 37 | 4 |
| A copy more in the release than its reads hold | 16 | 22 | 11 | 17 | 10 |
| A copy fewer | 2 | 5 | 1 | 2 | 1 |
| Junctions in the reads that the release lacks | 0 | 1 | 0 | 9 | 0 |
| Sequence in the release that its reads do not hold | 0 | 0 | 4 | 1 | 1 |
| Joins that its reads do not make, most of them unread bases near a sequence end | 10 | 1 | 1 | 3 | 3 |
| **All listed places** | 1,106 | 788 | 560 | 731 | 376 |
| Findings, when one at two places is counted once | 858 | 702 | 503 | 580 | 323 |
| Beside the list: alleles labelled as carried by part of the cells | 14 | 236 | 0 | 147 | 6 |

(`SAMPLE.counts.tsv`; the rows of the list with `listed` "yes" and `a_change_in_part_of_the_cells` "no".)

That is 3,561 places in 2,966 findings on five releases. (With an allele a row, as the lists were
made anew on 2026-12-24, 2,747 places in 2,715 findings: the last part of this section.) How many
of them lie at no call of the two runs that the list compared, by the list's own rule, a call that
overlaps the row:

| At a call of neither of the two runs | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Alleles that the release lacks, by row | 573 of 591 | 193 of 224 | 224 of 234 | 320 of 353 | 115 of 120 |
| Wrong bases | 268 of 473 | 225 of 498 | 151 of 305 | 179 of 309 | 156 of 237 |
| Stretches of one haplotype that the release lacks | 1 of 14 | 0 of 37 | 0 of 4 | 2 of 37 | 0 of 4 |
| A copy more than its reads hold | 4 of 16 | 2 of 22 | 4 of 11 | 2 of 17 | 2 of 10 |

(`SAMPLE.counts.tsv`.) Beside the seven runs from HPRC's bucket, and with a call counted up to 30
bases from a row, fewer are left (section 4, "The lists beside every run of HPRC's own calls"):

| At a call of none of the seven runs | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Alleles that the release lacks, each counted once | 143 of 346 | 63 of 149 | 36 of 180 | 117 of 216 | 43 of 68 |
| Wrong bases | 149 of 473 | 132 of 498 | 87 of 305 | 129 of 309 | 97 of 237 |
| Stretches of one haplotype that the release lacks | 0 of 14 | 0 of 37 | 0 of 4 | 2 of 37 | 0 of 4 |
| A copy more than its reads hold | 2 of 16 | 1 of 22 | 4 of 11 | 1 of 17 | 1 of 10 |

(`SAMPLE.listed_places_by_hprcs_calls.counts.tsv`, the rule "within 30 bases".)

The calls of the two runs were fetched by the stage that plants errors for the three named
samples, after each sample's scored run, and for the two chosen samples on 2026-12-22 at 16:52
CST, when the last scored run of part 1 was done (section 5; `SAMPLE.published_calls.fetch.tsv`).
The calls of the other runs were fetched on 2026-12-22 at 21:22 CST
(`SAMPLE.other_call_sets.fetch.tsv`).

### Wrong bases, and how many witnesses each has

A wrong base is listed where no short read of the sample holds the release's k-mers and the
release's own long reads do not hold them either, by the package's rule: a k-mer counts as held
from two long reads on. So one long read, and now and then more, can hold the release's sequence
at a listed wrong base. None does at 1,039 of the 1,822, one at 746 and two or more at 37 (the
list's `the_long_reads_here`; "Known faults of the lists" below). Each such place has further
witnesses, and `wrong_bases_by_their_support.py` counts the places step by step as each is added
(added after the first sample's results; the steps were fixed on HG00733's tables):

| Step | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Listed wrong bases | 473 | 498 | 305 | 309 | 237 |
| ... in ordinary sequence: no satellite, rDNA, segmental duplication or telomere repeats | 274 | 217 | 181 | 194 | 147 |
| ... on a sequence of 10 Mb or more | 258 | 178 | 163 | 182 | 146 |
| ... neither parent's short reads hold the release's bases | 252 | 173 | no parents | 178 | 142 |
| ... no other assembly of the person holds them | 177 | 138 | 149 | 176 | no such assembly |
| ... nearly all long reads hold one other version at a position there | **134** | **70** | **107** | **104** | **65** |
| Of these: at a call of neither of the two runs that the list compared | 97 | 40 | 62 | 68 | 47 |
| ... at a call of NucFlag v0.3.3 only | 37 | 30 | 38 | 36 | 18 |
| ... at a call of Flagger v1.2.0, the conservative track | 0 | 0 | 7 | 0 | 0 |
| ... at a call of none of the seven runs in HPRC's bucket (section 4) | 51 | 30 | 45 | 50 | 36 |
| ... no long read holds the release's sequence | 85 | 62 | 63 | 85 | 46 |
| ... one long read does | 45 | 8 | 39 | 18 | 12 |
| ... two or more do | 4 | 0 | 5 | 1 | 7 |

(`SAMPLE.wrong_bases_by_their_support.counts.tsv`; a row a place with every witness in
`SAMPLE.wrong_bases_by_their_support.tsv`; the row on the seven runs from
`SAMPLE.listed_places_by_hprcs_calls.counts.tsv`.)

So 480 wrong bases on the five releases pass every step that their sample has a witness for. Of
them 314 lie at no call of the two runs that the list compared, and 212 at no call of any of the
seven runs. The last rows are not alike across samples: NA19036 has no
parents, and HG02615 no other assembly that can judge bases, so their numbers rest on one witness
fewer. For HG01258 the other assembly is one, made of other HiFi reads; for a named sample it is
the two HGSVC3 assemblies. The other version that the long reads hold at each such place is in
`SAMPLE.corrections.tsv`.

Where the wrong bases lie, by HPRC's annotation of each release (`SAMPLE.where.tsv`):

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| None of the kinds below | 274 | 217 | 181 | 194 | 147 |
| Satellites, and between the satellites of a centromere | 29 | 192 | 32 | 28 | 26 |
| rDNA | 58 | 23 | 48 | 42 | 22 |
| Segmental duplications | 46 | 40 | 43 | 42 | 30 |
| Telomere repeats | 66 | 26 | 1 | 3 | 12 |

### Alleles that the release lacks

An allele is listed where the sample's reads hold k-mers of an allele that no sequence of the
release holds, the long-read check shows it, and the long reads hold it at the place.

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Listed places | 591 | 224 | 234 | 353 | 120 |
| ... of them the two labelled alleles listed after all (see section 4) | 0 | 2 | 0 | 0 | 0 |
| Events | 346 | 147 | 180 | 216 | 68 |
| Places at which nearly all long reads hold the allele | 196 | 62 | 126 | 90 | 38 |
| ... about half do | 258 | 113 | 69 | 179 | 52 |
| ... a minority do | 137 | 47 | 39 | 84 | 30 |

(`SAMPLE.counts.tsv`, the first row; its counts of events and of the long reads are without the two
places of the second row.) Where nearly all long reads hold the allele and none the release's
sequence, the release's own long reads do not bear the release out. Where about half do, the reads
at the place hold two versions and the release one of them. That fits an allele that the release
lacks on one haplotype. It fits as well a change that part of the cells carry, and reads of
another copy of the sequence that are placed here. "Known faults of the lists" below counts how
often the rows show which, and why a count of these rows is no count of alleles.

### Copies, and stretches of a haplotype

The lists name 76 places with a copy more than the reads hold, 11 with a copy fewer and 96
stretches of one haplotype that the release lacks (the table at the head of this section). Most
lie at a call of HPRC: of the 76 surplus copies, 14 lie at no call of the two runs that the list
compared, and 9 at no call of any of the seven runs. A
surplus copy is listed once an event, at the copy that the reads point to; the other rows of the
event are in the list's table with the reason they are not listed.

What the release's own long reads say of the copy-number issues is in section 2 (the long-read
check). One kind is weak there: of the missing stretches of a haplotype that the long reads can
judge at their own place, they show under two thirds, so a listed one is a candidate and not more.

### Known faults of the lists

A review of the method on 2026-12-22, after the five samples' results, found the faults below in
the lists and in what a first version of this record said of them. They are counted here. The
lists are not changed for them, but for one column (the first fault); the rows for missing alleles
are to be made anew ([`PLAN.md`](PLAN.md), follow-ups). They were, on 2026-12-24, into lists of
their own: the part after this one. The numbers here are of the first lists.

**The package's sentence at a wrong base says more than was counted.** Every wrong base of the run
with long reads carries the package's sentence that the release's k-mers are "in no short read and
in no long read": 1,754 of the 1,822 listed. That is the package's rule and no count of reads. Its
engine keeps a k-mer that it met in one long read as absent, and a place counts as not held where
up to a fifth of its k-mers are in two long reads or more. The sheets count the long reads at
each place:

| Long reads that hold the release's sequence at a listed wrong base | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 | All |
|---|---|---|---|---|---|---|
| None | 252 | 218 | 179 | 225 | 165 | 1,039 |
| One | 212 | 276 | 117 | 78 | 63 | 746 |
| Two or more | 9 | 4 | 9 | 6 | 9 | 37 |

The list now says that count at each wrong base, in `the_long_reads_here` (`the_list.py
--evidence`, from the sheets' table). The package's sentence stays in `what_was_found` as the
package wrote it. Nothing else of a list changed by this.

**A row for a missing allele is a place, and many rows point where the reads agree with the
release.** An allele is named at up to two places, one on each haplotype, and is listed at each
place where a long read holds it (`SAMPLE.missing_alleles_by_their_places.counts.tsv`; an allele a
row in `SAMPLE.missing_alleles_by_their_places.tsv`):

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 | All |
|---|---|---|---|---|---|---|
| Rows listed for a missing allele | 591 | 224 | 234 | 353 | 120 | 1,522 |
| Alleles that they stand for | 346 | 149 | 180 | 216 | 68 | 959 |
| ... listed at two places | 245 | 75 | 54 | 137 | 52 | 563 |
| Rows at which more long reads hold the release's sequence than the allele | 263 | 105 | 60 | 163 | 57 | 648 |
| Alleles for which that is so at every listed place | 40 | 33 | 10 | 32 | 9 | 124 |
| Alleles listed only where a minority of the long reads hold them | 7 | 7 | 0 | 4 | 2 | 20 |
| Alleles that long reads hold at one place only, where two or more hold the allele and two or more the release's sequence | 33 | 41 | 114 | 47 | 5 | 240 |
| ... with nearly all long reads at that place for the allele | 11 | 3 | 77 | 7 | 4 | 102 |
| ... with about half | 17 | 36 | 37 | 38 | 1 | 129 |
| ... with a minority | 5 | 2 | 0 | 2 | 0 | 9 |
| Rows at which nearly all long reads hold the allele: those of such alleles | 11 of 196 | 3 of 64 | 77 of 126 | 7 of 90 | 4 of 38 | 102 of 514 |
| Alleles with a listed place at which nearly all long reads hold the allele and none the release's sequence | 71 | 29 | 14 | 29 | 15 | 158 |

So a count of rows is no count of alleles. At 648 rows the release holds what most of the long
reads at that place hold: if such an allele is missing from the release, it is missing at its
other place.

**Many listed alleles have the pattern of a change in part of the cells.** At 240 alleles the long
reads hold the allele at one place only, and there they are split: two or more for the allele and
two or more for the release's sequence. Reads of one haplotype that are split in two fit a change
that part of the cells carry, and they fit reads of another copy of the sequence that are placed
here. An error of the release at that place does not fit where about half or a minority of the
long reads hold the allele, 138 of the 240: it would leave no long read for the release's
sequence there. Where nearly all hold it, 102 of the 240, it fits as well, if the few reads with
the release's sequence belong to the other haplotype. The pattern proves no cause. The package
labels a change in part of the cells from the parents' reads, and NA19036 has none: 114 of its
180 listed alleles have the pattern, 77 of them with nearly all long reads for the allele and 37
with about half, and the 77 are most of its 126 rows at which nearly all long reads hold the
allele. The table of corrections holds these alleles like any other: applied as it stands, it
could write changes of part of the cells into the release.

The strongest alleles of the lists are the 158 with a listed place at which nearly all long reads
hold the allele and none the release's sequence.

**A row for a missing allele can lie one base beside its base.** The row is the gap between the two
flanks of the reads that hold the allele, as the package computes it. The table of corrections has
the base itself, from the long reads' alignment. Of the 584 exchanged bases written for listed
places of missing alleles, 350 lie inside their row, 130 on the base before its start, 92 on the
base at its end and 12 further away. A position is to be taken from `SAMPLE.corrections.tsv`, not
from the row. NucFlag v1.0.0-a2 makes calls of one base, and the list's own rule for a call at a
row misses such a call where the row lies beside the base (section 4).

**"At no call of HPRC" was said of two files.** A first version of this record called a place at
no call of the two runs that the list compared a place at no call of HPRC. Section 4 has the count
against all seven runs.

### The rows for missing alleles, an allele a row

Added on 2026-12-24, after this record had been committed. The rule is in section 7 of the
pre-registration, in the entry of that day, and was written before a row was made by it. It is
written on the results of these five samples and is held out for none of them. What stands above
is as it was written, and its numbers are of the first lists. The first lists are unchanged, byte
for byte, and the new ones lie beside them
(`part1/afterwards/SAMPLE.not_supported_by_its_reads.an_allele_a_row.tsv` and `.bed`).

`an_allele_a_row.py` makes a list again from the first list and the sheets' table of corrections,
and reads no read. In it a missing allele is one row:

- **Its place** is the one at which the long reads hold it most strongly, by the group of the
  declared check and then by the number of long reads that hold the allele. Its other places are
  named in the row, each with what the long reads hold there.
- **Its position** is the one that the sheet of that place wrote in the first list's row or on the
  base before or after it. Where the sheet wrote none there, the first list's row stands.
- **An allele with the pattern** of the part above goes to a table of its own
  (`SAMPLE.missing_alleles.set_apart.tsv`), out of the list and out of the table of corrections.
- **An allele that was listed only where a minority of the long reads hold it** is not listed.
- **An allele that carries the label `part_of_cells`** stays beside the list, now once.

Every row of another kind is the first list's row; only the number of its group is counted anew,
over the places of the new list.

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 | All |
|---|---|---|---|---|---|---|
| Rows of the first list for a missing allele | 591 | 224 | 234 | 353 | 120 | 1,522 |
| Alleles that they stand for | 346 | 149 | 180 | 216 | 68 | 959 |
| ... in the new list, a row each | 311 | 103 | 66 | 167 | 61 | 708 |
| ... in a table of their own, for the pattern | 33 | 41 | 114 | 47 | 5 | 240 |
| ... no longer listed: a minority of the long reads hold them wherever they were listed | 2 | 5 | 0 | 2 | 2 | 11 |
| Labelled alleles beside the list, a row each | 13 | 213 | 0 | 139 | 6 | 371 |
| ... which were this many rows beside the first list | 14 | 236 | 0 | 147 | 6 | 403 |
| **All places of the new list** | 826 | 667 | 392 | 545 | 317 | 2,747 |
| Findings, when one at two places is counted once | 823 | 656 | 389 | 531 | 316 | 2,715 |

(`SAMPLE.missing_alleles.counts.tsv` and `SAMPLE.counts.an_allele_a_row.tsv`; an allele a row,
with where it goes, its position and every place it is named at, in
`SAMPLE.missing_alleles.tsv`.) The new lists hold 2,747 places where the first held 3,561, and
2,715 findings where the first held 2,966. Of NA19036's 180 alleles, 66 are in its list and 114 in
the table of their own.

**How strongly the long reads hold a listed allele.**

| Alleles in the new list | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 | All |
|---|---|---|---|---|---|---|
| Long reads hold the allele at one place | 63 | 24 | 11 | 27 | 10 | 135 |
| ... at two places or more | 248 | 79 | 55 | 140 | 51 | 573 |
| At its row nearly all long reads hold the allele | 180 | 59 | 46 | 81 | 31 | 397 |
| ... and none holds the release's sequence | 70 | 28 | 14 | 29 | 14 | 155 |
| ... and one long read holds the release's sequence | 24 | 13 | 5 | 23 | 3 | 68 |
| At its row about half of the long reads hold the allele | 131 | 44 | 20 | 86 | 30 | 311 |
| At its row more long reads hold the release's sequence than the allele | 26 | 16 | 5 | 21 | 10 | 78 |

(`SAMPLE.missing_alleles.counts.tsv`.) The strongest are the 155 at whose row nearly all long
reads hold the allele and none the release's sequence; 3 more have such a place beside their row,
the 158 of the part above. Where about half of the long reads hold the allele, 311 rows, the
reads there hold two versions and the release one of them. That fits an allele that the release
lacks on one haplotype. It fits as well a change that part of the cells carry and reads of another
copy of the sequence: the pattern is counted only where long reads hold the allele at one place,
and 573 of the 708 are held at two places or more. At 78 rows more long reads hold the release's
sequence than the allele. A row in the new list is still a place where the reads and the release
differ, and no proof of an error.

**The position.** For 690 of the 708 alleles the position is the sheet's: an exchanged base at
264, more bases than the release has at 341, bases of the release that the reads lack at 79, and
several positions at 6. For 17 the sheet wrote positions only further from the row, and for 1
none: there the first list's row stands. Of the 690 new rows, 55 are the first list's row, 465 lie
inside it, 108 begin before it and 62 end after it. So 635 of the 708 rows are not the first
list's row, which was the gap between the flanks of the reads.

**The table of corrections anew** (`SAMPLE.corrections.an_allele_a_row.tsv`) holds 6,096 of the
6,328 positions of the first. The 232 that only places of alleles with the pattern named are left
out: 28, 39, 114, 46 and 5. A position at a place of an allele says which allele it belongs to,
whether that allele's row is at this place, and whether it is taken as the allele's position. A
position at another place of a listed allele does not count as listed: the allele is missing at
one of its places, and the reads do not always say at which.

**Beside HPRC's calls.** Of the 708 alleles in the new lists, 657 lie at a call of neither of the
two runs that the list compares, and so do 135 of the 155 strongest
(`SAMPLE.missing_alleles.counts.tsv`). Beside the seven runs of section 4, with
`hprcs_call_sets.py count` run on the new lists as it was run on the first:

| A call is counted at a row when | First lists: alleles at no call, of 959 | New lists, of 708 |
|---|---|---|
| it overlaps the row, the list's own rule | 576 | 391 |
| ... or lies up to one base away | 413 | 386 |
| ... or lies up to 30 bases away | 402 | 379 |

(`SAMPLE.listed_places_by_hprcs_calls.counts.tsv` and `...counts.an_allele_a_row.tsv`.) With the
row on its base the three rules nearly agree. The 576 of the first lists by their own rule came
from rows that lay beside a call of one base. By sample, 135 of 311, 58 of 103, 35 of 66, 109 of
167 and 42 of 61 alleles lie at no call of any run within 30 bases. By what the long reads hold in
place of the release's bases, with the list's own rule:

| What the long reads hold in place of the release's bases | Alleles in the new list | At a call of the two runs that the list compares | Of other runs only | Of no run |
|---|---|---|---|---|
| One base more, or one base fewer | 396 | 20 | 3 | 373 |
| Two bases or more, more or fewer | 45 | 7 | 21 | 17 |
| An exchanged base | 266 | 24 | 242 | 0 |
| No position written | 1 | 0 | 0 | 1 |

(`SAMPLE.listed_places_by_hprcs_calls.by_kind_of_change.an_allele_a_row.tsv`; a row is sorted by
all the positions written for its place.) This is what section 4 shows for the wrong bases. Where
a release is one base too long or too short the seven runs say least: 373 of the 396 alleles lie
at no call, and it is so on each sample (128 of 131, 58 of 64, 35 of 39, 110 of 119 and 42 of 43).
Every one of the 266 alleles with an exchanged base lies at a call. At 193 of them the only label
is that of a possibly heterozygous site, and at 73 a run gives a label that its tool counts as an
error.

**What the new rows do not change.** No declared number, no wrong base and no place of another
kind. No sheet was drawn anew, and no person has looked at a row. The pattern is counted as it was
on 2026-12-22, with its bound of two reads. Of the 240 alleles set apart, 102 have nearly all long
reads at their one place for the allele, 129 about half and 9 a minority; at the 102 an error of
the release fits as well as the other causes, and they are in their table and not in the list.

## 2. The declared comparisons

The rule for "holds" is that of the pre-registration: a count holds unless its share is below the
predicted one by a one-sided Fisher exact test at 5%, with no correction for the number of
comparisons.
The headings below carry the numbers of the pre-registration's sections.

### 3.1 The frequent classes, per haplotype: no estimate in part 1

The estimate is declared over the drawn samples, and part 1 as it was run holds none (section 7).
It is made when part 2 has run. `per_haplotype_estimates.tsv` and `rare_classes.tsv` are therefore
empty. The five samples' values are listed beside the expectation, as declared for samples that
are not drawn; they are no test of it.

| High-confidence issues per haplotype | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 | Expected median of the drawn samples |
|---|---|---|---|---|---|---|
| `MISSING_ALLELE` | 439 | 440 | 214.5 | 386 | 85 | 271 to 1,258 |
| ... labelled `part_of_cells` | 62 | 213 | 0 | 138 | 6 | 134 to 884 |
| ... without the labelled | 377 | 227 | 214.5 | 248 | 79 | 94 to 550 |
| `MISSING_HAPLOTYPE` | 26.5 | 65.5 | 15 | 40.5 | 6.5 | 11 to 76 |
| `EXPANSION` | 22.5 | 35.5 | 13.5 | 30.5 | 17.5 | 17 to 87 |
| `BASE_ERROR` | 26.5 | 74 | 18.5 | 15.5 | 6 | 10.5 to 76 |
| `COLLAPSE` | 7 | 7.5 | 4 | 6 | 4 | 3 to 36 |
| `PHASE_SWITCH` | 4.5 | 11.5 | 0 | 1.5 | 3 | 1.75 to 18 |
| `UNSUPPORTED_JOIN`, with long reads | 3 | 6.5 | 2 | 1.5 | 2.5 | 1.75 to 11 |
| `FALSE_JOIN`, with long reads | 4.5 | 0.5 | 0.5 | 1.5 | 1.5 | 0.75 to 5 |
| `UNSUPPORTED` | 0 | 0.5 | 7.5 | 0.5 | 0.5 | rare |
| `MISSING_JUNCTION` | 0.5 | 1.5 | 0 | 7.5 | 0 | rare |
| `MISPLACED_PIECE` | 0 | 0 | 0 | 0 | 0 | rare |

(`part1/declared/per_haplotype.tsv`. NA19036 has no parents: no label and no phase switch can be
called on it.) No value lies above its range. HG02615 lies below it for the alleles, the missing
stretches and the wrong bases, and NA19036 for the alleles and the surplus copies. What the median
of the drawn samples is, part 2 would say.

### 3.2 The seven comparisons of the held-out test, on the three named samples

| | Comparison | Predicted | HG00733 | HG02818 | NA19036 | The three together |
|---|---|---|---|---|---|---|
| 1 | High-confidence copy-number issues confirmed by both other assemblies | 74 of 119 | 32 of 59, holds | 66 of 87, holds | 36 of 50, holds | 134 of 196, holds |
| 2 gain | Assessable discordances of 5 kb and more found: the other assemblies hold more (a collapse) | 1 of 3 | 5 of 17, holds | 9 of 33, holds | 2 of 7, holds | 16 of 57, holds |
| 2 loss | ... the other assemblies hold fewer (a surplus copy) | 117 of 127 | **42 of 52, does not hold** (p = 0.030) | **87 of 114, does not hold** (p = 0.0006) | **43 of 82, does not hold** (p < 0.0001) | **172 of 248, does not hold** |
| 3a | Planted false duplications found, from 5 kb | 46 of 47 | 45 of 48, holds | 44 of 45, holds | 44 of 45, holds | 133 of 138, holds |
| 3b | Planted deletions found as a collapse on the homologue, from 5 kb | 25 of 28 | 27 of 29, holds | 28 of 28, holds | 26 of 28, holds | 81 of 85, holds |
| 3c | Planted deleted or overwritten stretches found as a missing haplotype, from 5 kb | 34 of 40 | 37 of 41, holds | 35 of 40, holds | 38 of 40, holds | 110 of 121, holds |
| 3d | Planted swaps found as a phase switch | 7 of 12 | 9 of 12, holds | 10 of 12, holds | no count: no parents | 19 of 24, holds |

(`part1/declared/rung5_verdicts.tsv`, with every p-value; `cn_scores_SAMPLE.tsv`,
`planted_sensitivity_SAMPLE.tsv`.)

Seventeen of the twenty verdicts hold. The three that do not are one comparison, on each sample:
of the stretches of 5 kb and more at which both other assemblies hold fewer copies than the
release, copyproof finds about seven in ten where nine in ten were predicted. The held-out test on
NA19240 had found 64 of 76, which held narrowly, and its record said that a real drop of some
points could not be excluded. Three more samples say that there is one. What the missed stretches
are is in section 4.

### 3.3 The label `part_of_cells`

| Sample | Labelled events | Sorted by the long reads | Held beside the release's sequence | No long read holds the allele | A minority do | About half do | Nearly all do |
|---|---|---|---|---|---|---|---|
| HG00733 | 61 | 61 | 13 | 48 | 13 | 0 | 0 |
| HG02818 | 216 | 215 | 207 | 0 | 29 | 178 | 8 |
| HG01258 | 140 | 139 | 125 | 0 | 9 | 116 | 14 |
| HG02615 | 6 | 6 | 6 | 0 | 6 | 0 | 0 |
| The four samples with parents' reads | 423 | 421 | **351** | 48 | 57 | 294 | 22 |

(`part1/declared/label_by_sample.tsv`, `label_verdict.tsv`, `label_terms.tsv`,
`events_by_long_reads.tsv`.)

**351 of 421 against the 694 of 698 predicted: does not hold** (p < 0.0001; 95% interval of the
share 0.795 to 0.868; the lowest sample 0.213). This is the verdict at the end of part 1, over the
four samples with parents that part 1 holds as it was run.

The two ways in which it fails differ. On HG00733 no long read holds the allele at 48 of its 61
labelled events: the long reads do not show those alleles at all, beside the release's sequence
or otherwise. On HG02818 and HG01258 nearly all long reads hold the allele at 8 and at 14 labelled
events, which the declared comparison counts against the label. Section 4 has what was seen of
HG02818's eight.

The pilot decides nothing about the rule.

### 3.4 The phase audit where it is independent

| | Predicted, from NA19240 | HG00733 | HG02818 |
|---|---|---|---|
| Switch calls with 10 sites or more on the Verkko assembly that the trio-phased haplotypes confirm, of those they confirm or contradict | 7 of 7 | 4 of 4, holds | 37 of 42, holds (p = 0.45) |
| Assessed sequences for which hapmers and the trio-phased haplotypes name the same parent, of those the haplotypes can name | 103 of 103 | 69 of 69, holds | 147 of 147, holds |

(`part1/declared/phase_audit.tsv`, `verkko_hapmers_summary_SAMPLE.tsv`.) All four verdicts hold.
On HG02818 the trio-phased haplotypes contradict 5 of the 42 switch calls with 10 sites or more;
the prediction of 7 of 7 leaves room for that by the test. Reported with it, without a verdict: 48 switch calls on HG00733's Verkko assembly and 141
on HG02818's, 9 and 47 of them with 10 sites or more; no misplaced piece on either.

### 4.1 The long-read check, and its controls

What the release's own long reads say of the high-confidence issues of the scored runs, over the
five samples:

| Class | High-confidence issues | The long reads show it | Do not show it | Cannot say | Share shown, of those answered (95% interval) |
|---|---|---|---|---|---|
| `MISSING_ALLELE` | 3,129 | 2,632 | 256 | 241 | 0.911 (0.900 to 0.921) |
| `EXPANSION` | 239 | 145 | 10 | 84 | 0.935 (0.885 to 0.969) |
| `BASE_ERROR` | 281 | 68 | 15 | 198 | 0.819 (0.720 to 0.895) |
| `COLLAPSE` | 57 | 23 | 9 | 25 | 0.719 (0.533 to 0.863) |
| `MISSING_HAPLOTYPE` | 308 | 97 | 86 | 125 | 0.530 (0.455 to 0.604) |
| `MISSING_JUNCTION` | 19 | 10 | 7 | 2 | 0.588 (0.329 to 0.816) |
| `UNSUPPORTED` | 18 | 6 | 0 | 12 | 1.000 (0.541 to 1.000) |
| `PHASE_SWITCH` | 41 | not checked | | | |

(`part1/declared/adjudication.tsv`, every role; by role and by sample in `adjudication_by_sample.tsv`.
The interval treats the issues as independent, which those of one sample are not.)

The control: windows of ordinary sequence put to the copy check as if they were a call. The long
reads show a copy fewer or a copy more at none of them.

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Control windows | 102 | 129 | 119 | 95 | 125 |
| Taken as one copy fewer: shown | 0 | 0 | 0 | 0 | 0 |
| Taken as one copy more: shown | 0 | 0 | 0 | 0 | 0 |
| Long reads over one copy | 30 | 22 | 32 | 21 | 32.5 |

(`part1/declared/controls_as_calls.tsv`.)

### 4.2 The blind review has not been made

The review is to be drawn when part 1 has ended, from its five samples, and who reviews is the
maintainer's decision, taken before the first card is shown. Each sample's candidates are made
(the driver's stage `review`); the cards have not been drawn and no one has looked at one. The
record gets the review's sheet beside its key when it is made.

## 3. Reported without a prediction

- **Issues by class, role and confidence**, for both runs of every sample:
  `part1/afterwards/SAMPLE.issues_by_class.tsv`.
- **The run with long reads beside the scored run.** It adds the joins and the wrong bases that
  only long reads can ask about: 1,750 issues become 2,277 on HG00733, 2,157 become 2,686 on
  HG02818, 1,342 become 1,811 on NA19036, 1,669 become 2,218 on HG01258 and 548 become 950 on
  HG02615 (`part1/declared/runs.tsv`). The places it asked the long reads about, and what they
  answered, are in the same table.
- **For the named samples, the strong missing-allele calls that the other assemblies hold**
  (`SAMPLE.short.eval.missing_clusters.tsv`): on HG00733, 1,290 of 1,527 strong clusters are held
  by one of the two HGSVC3 assemblies or both, and 701 by both; on HG02818, 3,250 and 2,315 of
  3,520. NA19036's table is empty; its scored run has no parents' reads, and why the scorer
  writes nothing there was not looked into.
- **The release's k-mers that no read holds, and whether the other assemblies lack them**
  (`SAMPLE.short.eval.unread_kmers.tsv`): of the tracked k-mers of the release that no short read
  holds, both other assemblies lack 22% on HG00733 (39,105 of 181,390), 32% on HG02818 (80,939 of
  253,120) and 44% on NA19036 (131,825 of 301,689).
- **The scores of the run with long reads, and with every channel counted**
  (`SAMPLE.long.eval.cn_scores.tsv`, `SAMPLE.long.eval.all_channels.cn_scores.tsv`): of the
  assessable surplus copies of 5 kb and more, the run with long reads finds 38 of 52, 80 of 114
  and 33 of 82, and with every channel counted 42, 87 and 43, the scored run's numbers.
- **The overlap of the issues with HPRC's Flagger and NucFlag calls.** The two tables of the
  held-out record are made by that record's own script and by no script of the pilot. What part 1
  has instead is the calls of two runs at every row of the lists (section 1) and the listed places
  beside all seven runs (section 4), which are of the listed places and not of all issues. The two
  tables are owed.

## 4. Looked at afterwards

Everything in this section was made after results had been seen. Section 7 of the
pre-registration dates each addition and names the sample on whose tables a rule was fixed. None of
it is a declared number, and none of it changes a call.

### The lists beside every run of HPRC's own calls

The lists hold the calls of two files of HPRC (section 1). HPRC's bucket holds seven runs of
Flagger v1.2.0 and v1.2.1 and of NucFlag v0.3.3 and v1.0.0-a2 on each of the five releases, and
`hprcs_call_sets.py` sets every listed place beside all of them. For four of the releases the
bucket also holds runs of Flagger v1.1.0, an earlier version, which were not read. The script was
written on 2026-12-22, after the results of all five samples and after
a review of the method had counted the three named samples against four further files (section 7,
the entry on the review).

| Run | Reads | Calls on the five releases | ... of 1,000 bases or fewer | In the list |
|---|---|---|---|---|
| Flagger v1.2.0, the conservative track | HiFi | 1,197 | 21 | yes |
| NucFlag v0.3.3 | HiFi | 15,400 | 4,926 | yes |
| Flagger v1.2.0, every call | HiFi | 2,071 | 8 | no |
| Flagger v1.2.0, every call | nanopore | 2,893 | 20 | no |
| Flagger v1.2.1, every call | HiFi | 2,491 | 8 | no |
| Flagger v1.2.1, every call | nanopore | 1,281 | 14 | no |
| NucFlag v1.0.0-a2 | HiFi | 73,518 | 66,816 | no |
| NucFlag v1.0.0-a2 | nanopore | 6,923 | 5,367 | no |

(`SAMPLE.listed_places_by_hprcs_calls.runs.tsv`. A run of N in a file of Flagger, and what NucFlag
v1.0.0-a2 labels `correct` or `scaffold`, are no calls.) A call of Flagger marks a region: its
median is 15,976 bases or more in every track and sample. Nine in ten calls of NucFlag v1.0.0-a2
on the HiFi reads are of 1,000 bases or fewer, and their median is one or two bases. The files of
the six tracks that the list did not compare, and the re-issued files named below, were fetched
from HPRC's bucket on 2026-12-22 from 21:22:38 to 21:23:04 CST: 50 files, 17,485,027 bytes, each
with the size and the MD5 that the bucket lists (`SAMPLE.other_call_sets.fetch.tsv`).

**The rule.** A call is counted at a place when it overlaps the row or lies up to 30 bases before
or after it. The row of a wrong base ends 30 bases before the last base that its k-mers cover, and
the row of a missing allele can lie beside its base (section 1), so the list's own rule, overlap
with the row, misses calls of one base. The wider rule is the harder one on the lists. By the
list's own rule 1,651 of the 3,561 places lie at no call of any run; with a call counted up to one
base away 1,449; up to 30 bases away 1,434. The wrong bases hardly move by it (595, 595 and 594).
The alleles do: 576, 413 and 402 of the 959, each counted once.

| Kind | Listed places | At a call of the two runs that the list compared | Of other runs only | Of no run | At a call of 1,000 bases or fewer |
|---|---|---|---|---|---|
| Wrong bases | 1,822 | 845 | 383 | 594 | 864 |
| ... of them the best supported | 480 | 168 | 100 | 212 | 188 |
| Alleles that the release lacks, by row | 1,522 | 105 | 590 | 827 | 569 |
| Stretches of one haplotype that the release lacks | 96 | 93 | 1 | 2 | 77 |
| A copy more than the reads hold | 76 | 62 | 5 | 9 | 51 |
| A copy fewer | 11 | 6 | 3 | 2 | 6 |
| Joins that the reads do not make | 18 | 14 | 4 | 0 | 15 |
| Junctions that the release lacks | 10 | 10 | 0 | 0 | 0 |
| Sequence that the reads do not hold | 6 | 6 | 0 | 0 | 5 |
| **All listed places** | 3,561 | 1,141 | 986 | 1,434 | 1,587 |

(`SAMPLE.listed_places_by_hprcs_calls.counts.tsv`, the rule "within 30 bases"; a row a place, with
the calls of every run, in `SAMPLE.listed_places_by_hprcs_calls.tsv`.) Of the 959 alleles, each
counted once, 95 lie at a call of the two runs, 462 at a call of other runs only and 402 at none.
For the lists with an allele a row, made on 2026-12-24, the same count is in section 1: of their
708 alleles, 60, 269 and 379.

**What no run marks is, among the wrong bases, a length that is off by one base.** The corrections
say what the long reads hold at a wrong base in place of the release's bases:

| What the long reads hold in place of the release's bases | Listed wrong bases | At no call of any run | At a call of 1,000 bases or fewer | Of the best supported | At no call | At a call of 1,000 bases or fewer |
|---|---|---|---|---|---|---|
| One base more, or one base fewer | 853 | 557 | 39 | 285 | 211 | 5 |
| Two bases or more, more or fewer | 615 | 36 | 504 | 131 | 1 | 128 |
| An exchanged base | 354 | 1 | 321 | 64 | 0 | 55 |

(`SAMPLE.listed_places_by_hprcs_calls.by_kind_of_change.tsv`; a place is sorted by all the
corrections written for it.) It is so on each sample. Of the wrong bases that are one base too
long or too short, 143 of 216, 121 of 200, 87 of 144, 115 of 163 and 91 of 130 lie at no call; of
the others, 6 of 257, 11 of 298, 0 of 161, 14 of 146 and 6 of 107. Where a release is one base too
long or too short the seven runs say least: 39 of the 853 lie at a call of 1,000 bases or fewer,
against 825 of the 969 others. The settings file in NucFlag's repository, as read on 2026-12-22,
gives 2 bases as the smallest insertion and the smallest deletion that the tool detects, which
would explain it for NucFlag. HPRC ran an earlier version, and with which settings its files do not
say. Flagger works by the depth of the reads over a region.

**At a missing allele the newer NucFlag says that the site may be heterozygous.** Of the 585 rows
at which the long reads hold an exchanged base, 584 lie within 30 bases of a call. At 478 of them
the only label of any run is that of a possibly heterozygous site: `het_mismap` of NucFlag
v1.0.0-a2, which its documentation describes as a heterozygous site or mismapped reads and leaves
out of the tool's quality value, or `HET` of v0.3.3. At 106 a run gives a label that its tool
counts as an error. Of the 959 alleles, each counted once, 387 lie at such a label and no other,
170 at a label that its tool counts as an error, and 402 at no call. So at most listed alleles
with an exchanged base a tool that shares no code with copyproof sees the second version in the
HiFi reads at the same base, and does not call it an error. That fits an allele that the release
lacks, and it fits the pattern of a change in part of the cells (section 1). Of the 528 rows at
which the allele is one base longer or shorter, 494 lie at no call.

**Many marks are of a region.** The same places, moved along their sequence:

| | Places on their sequence | At a call of any run | Of the two runs that the list compared | At a call of 1,000 bases or fewer |
|---|---|---|---|---|
| Wrong bases, as they lie | 1,822 | 1,228 | 845 | 864 |
| ... moved 1,000 bases down | 1,807 | 951 | 737 | 212 |
| ... moved 1,000 bases up | 1,813 | 945 | 744 | 218 |
| ... moved 10,000 bases down | 1,673 | 667 | 506 | 21 |
| ... moved 10,000 bases up | 1,696 | 718 | 553 | 16 |
| Alleles that the release lacks, by row, as they lie | 1,522 | 695 | 105 | 569 |
| ... moved 1,000 bases down | 1,522 | 145 | 88 | 9 |
| ... moved 1,000 bases up | 1,522 | 124 | 87 | 3 |
| ... moved 10,000 bases down | 1,521 | 73 | 60 | 1 |
| ... moved 10,000 bases up | 1,520 | 74 | 64 | 0 |

(`SAMPLE.listed_places_by_hprcs_calls.moved.tsv`.) The two runs that the list compared mark nearly
as many wrong bases 1,000 bases away as where they lie, 737 and 744 against 845. Their calls at a
wrong base are mostly long ones, which say that a region is doubtful and not which base. A call
of 1,000 bases or fewer lies at 864 of the wrong bases, at 212 and 218 of them when moved by
1,000 bases and at 21 and 16 when moved by 10,000. At the alleles the marks are of the place: 569
rows at a call of 1,000 bases or fewer, and 9 and 3 when moved by 1,000 bases.

| Run | Wrong bases at a call of it, of 1,822 | Alleles, by row, of 1,522 | All listed places, of 3,561 |
|---|---|---|---|
| Flagger v1.2.0, the conservative track, HiFi | 110 | 18 | 200 |
| NucFlag v0.3.3, HiFi | 818 | 103 | 1,106 |
| Flagger v1.2.0, every call, HiFi | 177 | 22 | 294 |
| Flagger v1.2.0, every call, nanopore | 332 | 23 | 459 |
| Flagger v1.2.1, every call, HiFi | 170 | 21 | 287 |
| Flagger v1.2.1, every call, nanopore | 337 | 18 | 422 |
| NucFlag v1.0.0-a2, HiFi | 964 | 653 | 1,789 |
| NucFlag v1.0.0-a2, nanopore | 217 | 13 | 318 |

(`SAMPLE.listed_places_by_hprcs_calls.by_run.tsv`, any label, within 30 bases; the labels of each
run are in the same table.)

**The files of NucFlag v0.3.3 that the list read were issued again.** HPRC's bucket holds a second
issue of them, of 2025-11-12, named for release v1.0.2. It holds the same calls, each one base
lower: all 2,083, 4,509, 2,424, 4,661 and 1,723 calls of the five samples. Read from the second
issue, the labels of 7 of the 3,561 listed places would differ
(`SAMPLE.nucflag_v0.3.3_as_reissued.tsv`).

That no run marks a place does not make it an error, and a mark does not make it one that HPRC
knew of: the count says where the lists and HPRC's calls meet. Not set beside the seven runs: the
positions that only part of the long reads hold (below), and the issues that are not listed.

### What the missed surplus copies are

`discordances_by_the_reads.py` sets beside every assessable discordance of 5 kb and more what the
sample's own short reads hold there: the reads' depth over the release's copies, where 1 means
that the reads hold what the release holds. It follows the look that the record of the held-out
test took at NA19240's twelve missed ones, and gives that record's tables when run on her.

For the three named samples, where the comparison "2 loss" did not hold
(`SAMPLE.discordances_by_the_reads.tsv` and `.counts.tsv`):

- **The other assemblies are right nearly everywhere.** At 209 of the 248 stretches the reads hold
  the other assemblies' number of copies or fewer, at 36 they lie between, and at 3 they hold the
  release's number.
- **The missed ones are mostly real, and the package saw them.** Of the 76 missed, the reads hold
  the other assemblies' number or fewer at 59, lie between at 14 and hold the release's number at
  3. At 62 of the 76 the package holds a segment of its own of a kind that it keeps as an anomaly
  of depth and makes no issue of (a change of depth 40, irregular 22); at 7 it holds a segment of
  a kind that can become an issue (ambiguous 5, a change of copies 2), and at 7 none.
- **NA19036 falls further short because of its immunoglobulin loci.** The samples are B-cell
  lines, and a B cell removes DNA from these loci when it rearranges them. Of NA19036's 82
  stretches, 43 lie in the IGK, IGH or IGL locus by an alignment to GRCh38, and the package found 9
  of those. Outside the loci it found 34 of 39. None of HG00733's or HG02818's stretches lies in
  a locus. The loci explain what NA19036 falls short by beyond the other two, not the shortfall:
  outside them the three samples together are 163 of 205. Put to the declared test against the
  117 of 127 predicted (`tables.py`, `holds`), 34 of 39 would hold (p = 0.26) and 163 of 205 would
  not (p = 0.0013).

A discordance is no finding by itself. The scorer marks every stretch whose k-mers the other
assemblies hold at another number, the surplus copy and the copies that are not surplus alike, so
neither their number nor their bases is that of errors. The findings are the surplus copies of
the lists, once an event.

For the two chosen samples the other assemblies are of other kinds, and the reads show how far
each can be taken as a judge:

| Sample and other assemblies | Assessable stretches at which they hold fewer copies | Found by copyproof | Where the reads hold their number or fewer: found | Where the reads hold the release's number: found |
|---|---|---|---|---|
| HG00733, the two HGSVC3 assemblies | 52 | 42 | 35 of 43 | 0 of 0 |
| HG02818, the two HGSVC3 assemblies | 114 | 87 | 77 of 92 | 0 of 1 |
| NA19036, the two HGSVC3 assemblies | 82 | 43 | 38 of 74 | 0 of 2 |
| HG01258, the HiFi assembly and the nanopore hifiasm assembly | 113 | 72 | 67 of 78 | 0 of 27 |
| HG01258, the HiFi assembly and the nanopore Shasta draft | 91 | 62 | 60 of 62 | 0 of 27 |
| HG01258, the two nanopore assemblies | 124 | 61 | 58 of 59 | 1 of 61 |
| HG01258, the HiFi assembly alone | 251 | 70 | 63 of 92 | 0 of 126 |
| HG02615, the nanopore Shasta draft alone | 1,287 | 59 | 40 of 56 | 2 of 1,159 |

(The stretches at which the reads lie between the two numbers are in the tables.) HG02615's draft
lacks copies at 1,159 stretches at which the sample's reads hold what the release holds, so its
59 of 1,287 says nothing of copyproof. Where reads and other assemblies agree against the release,
copyproof finds from about half (NA19036, with its immunoglobulin loci) to nearly all. Where the
reads side with the release, it made an issue at 3 stretches of all those in the last column.

Without a prediction, as the entry on the two chosen samples has it
(`SAMPLE.second_judge.tsv`): of HG01258's 74 high-confidence copy-number issues the HiFi assembly
confirms 65 and the nanopore hifiasm assembly 66, both 56 and at least one 67; of HG02615's 44 the
draft confirms 35.

### The long reads read by read, and what only part of them hold

The run with long reads calls a run of the release's k-mers carried when most of them are each
found in two long reads or more. Two reads are enough, so "carried" does not say what share of the
long reads hold the release's sequence. `reads_at_every_place_asked.py` reads them one by one
(`SAMPLE.reads_at_every_place_asked.by_group.tsv`):

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Places that the run calls carried | 3,524 | 1,089 | 615 | 1,005 | 758 |
| ... three quarters or more of the long reads hold the release's sequence | 189 | 241 | 140 | 312 | 80 |
| ... between a quarter and three quarters do | 2,992 | 721 | 339 | 574 | 476 |
| ... a quarter or fewer do | 343 | 127 | 136 | 119 | 202 |
| Median share of the long reads that hold it | 0.51 | 0.54 | 0.44 | 0.58 | 0.40 |

So at most carried places about half of the long reads hold the release's sequence, as one
haplotype's sequence would be held in a diploid sample. The positions at which a quarter or more
of the long reads hold something else than the release, by what each is taken for
(`SAMPLE.held_by_part_of_its_long_reads.tsv` and `.counts.tsv`; positions at places):

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| A base that part of the cells behind the long reads carry | 954 at 925 | 17 at 17 | 32 at 25 | 19 at 19 | 16 at 11 |
| A length that part of the long reads hold | 1,665 at 1,415 | 266 at 208 | 349 at 286 | 216 at 160 | 272 at 220 |
| A version that a few long reads hold against nearly all the others | 93 at 91 | 28 at 28 | 72 at 71 | 24 at 24 | 89 at 88 |
| In a parent's reads too | 742 at 602 | 372 at 305 | no parents | 350 at 276 | 313 at 235 |
| Too few long reads there to say | 86 at 56 | 119 at 88 | 45 at 24 | 62 at 45 | 42 at 14 |

HG00733 stands apart in the first row: 954 positions at which the release holds a base that its
short reads lack and about half of its long reads hold, where the other four releases have 16 to
32. The share is alike in each of its five sequencing runs, 0.53 to 0.55
(`HG00733.held_by_part_of_its_long_reads.by_sequencing_run.tsv`), and 929 of the 954 lie at no
call of the two runs that the list compared; they were not set beside the other runs. The
release's nanopore reads, of the older chemistry, carry the release's k-mers at
230 of the 925 places and do not at 533. For the 230, a second kind of read of other DNA holds the
base, which a fault of the HiFi reads alone would not give. For the others the pilot cannot tell a
change in part of the cells of the line from a fault of that DNA or of its reads. Either way the
release has taken up, at these positions, a base that the sample's short reads do not hold. On
HG02818, NA19036 and HG01258 the nanopore reads carry the release's k-mers at most such places (16
of 17, 22 of 25 and 14 of 19), and on HG02615 at 4 of 11.

A version that a few long reads hold against nearly all the others is, but for those few reads, a
wrong base of the list: the rule of the run with long reads lets two reads carry a place.

### The nanopore reads as a second witness

HPRC publishes an alignment of each release's nanopore reads. `nanopore_trial.py` asks them what
the HiFi reads were asked, by the package's own rule, and `nanopore_as_a_second_witness.py` counts
the answers (`SAMPLE.nanopore_beside_hifi.tsv`, `SAMPLE.nanopore_as_a_second_witness.tsv`). The
answer is a second witness where the HiFi reads answer and none where they cannot: at places whose
sequence is real by a parent's reads or by the other assemblies and at which the HiFi reads are
too few to say, the nanopore reads fail by the rule at most (section 7, the entries of 2026-12-21
and 2026-12-22). Nothing that the nanopore reads give enters a list.

| | HG00733 | HG02818 | NA19036 | HG01258 | HG02615 |
|---|---|---|---|---|---|
| Chemistry of the nanopore reads | R9.4.1 | R10.4.1 | R10.4.1 | R9.4.1 | R9.4.1 |
| Where both kinds of long read answer: the same answer | 2,423 of 3,613 | 1,595 of 1,740 | 935 of 1,026 | 1,151 of 1,348 | 792 of 999 |
| The best-supported wrong bases at which the nanopore reads do not carry the release's bases | 119 of 134 | 68 of 70 | 102 of 107 | 94 of 104 | 50 of 65 |
| ... carry them | 8 | 2 | 4 | 6 | 11 |
| ... cannot say | 7 | 0 | 1 | 4 | 4 |
| Every listed wrong base: do not carry, carry, cannot say | 346, 29, 98 | 464, 21, 13 | 289, 6, 10 | 271, 24, 14 | 195, 24, 18 |
| Sequence taken as real, in neither a repeat nor a run of one base: carried, of the places answered | 111 of 119 | 137 of 138 | 21 of 21 | 176 of 179 | 71 of 75 |
| ... at a run of 8 or more of one base | 281 of 354 | 323 of 329 | 99 of 100 | 214 of 258 | 126 of 156 |

(Sequence is taken as real where the HiFi reads carry it and a parent's reads hold it; for
NA19036, which has no parents, where its two other assemblies hold it.) Of the 480 best-supported
wrong bases the nanopore reads do not carry the release's bases at 433, carry them at 31 and
cannot say at 16.

The two chemistries differ. With the newer one (HG02818, NA19036) the nanopore reads carry
sequence that is real nearly always, at runs of one base as well. With the older one (HG00733,
HG01258, HG02615) they fail at about a fifth of the real places that hold a run of 8 or more of
one base (73 of 354, 44 of 258 and 30 of 156), so that there a "not carried" of theirs is no
witness. Outside such runs and outside repeats they carry what is real at nearly every place, as
the table has it.

### Smaller additions

- **Telomere repeats are named** in the list's column of where a place lies, from the release's own
  sequence: HPRC's annotation, as the list reads it, names none. They are not counted as ordinary
  sequence in the table of witnesses.
- **A labelled allele is listed after all where long reads hold it and none holds the release's
  sequence**: 2 places of HG02818 and none of the other four. The rule was wider for half an hour,
  taking every labelled allele that nearly all long reads hold; at six of HG02818's eight such
  alleles the release's sequence is in 3 to 12 of its own long reads, and those stay beside the
  list ([`PLAN.md`](PLAN.md), follow-ups).
- **The corrections** (`SAMPLE.corrections.tsv`): at the places of the lists, the positions at
  which nearly all long reads hold one other version than the release: 754, 816, 482, 424 and 241
  on the five samples. The table holds the alleles with the pattern of a change in part of the
  cells like any other (section 1, "Known faults of the lists"), so it is no list of changes to
  make to a release as it stands.
- **Stretches of excess depth**, apart from the list (`SAMPLE.collapse_candidates.tsv`): 20, 17,
  18, 50 and 15 rows, each with whether it passes the bound of `collapse_candidates.py` (section
  7, "two outputs more").
- **The sequence of mitochondrial length** in each release, on which the lists name no place: 92%
  to 95% of its 31-mers are in the reference's mitochondrial genome
  (`SAMPLE.mitochondrial_sequence.tsv`).
- **A chosen sample's other assembly as a witness**: HG01258's HiFi assembly, read from the second
  judge's scan, stands in the table of witnesses where a named sample's two HGSVC3 assemblies do.

## What went differently from the plan

- **The fourth and fifth samples.** HG01258 and HG02615 took the place of the first two of the
  draw, by the maintainer's decision of 2026-12-21, before any download (section 7). Part 1
  therefore gives no value toward the estimates of 3.1.
- **A sleep.** On 2026-12-21 the machine ran out of battery and slept from 20:24 to 20:28 CST. One
  read of HPRC's alignment did not move again after the wake; it was stopped by hand and its step
  asked again. `stalled_remote_reads.py` has watched such reads since.
- **NA19036 needed three fetches.** The driver stopped at its check stage twice on 2026-12-22
  (01:34 and 01:50 CST): two files of the HGSVC3 collection did not match their published MD5. By
  section 6 the pilot stopped and the maintainer was told. Each file of the second fetch holds,
  once, 199 bytes of the server's own error text in the place of the file's bytes; every other
  block checks. On the maintainer's word the two files were moved aside, copies with the published
  MD5 were put in their place, and the driver's check found all twelve files to match (08:27)
  before anything of the sample was counted. The two files of the first fetch had been removed to
  make the second, without the maintainer's word, and could not be examined afterwards. The time
  of the fetch in `timings.tsv`, 14 minutes, is that of the second fetch alone.
- **Indexes beside older data.** On 2026-12-21, trials of the sheets let `samtools` write a block
  index beside three release files of the two rehearsal samples and write their `.fai` again. The
  three `.fai` were fetched again and are the published ones byte for byte; the three block
  indexes remain. The sheets have since been told where to keep their own indexes
  (`evidence_sheet.py`), and a test holds them to it.
- **Additions after the first results.** The table of witnesses, the long reads read by read, the
  nanopore readings, the look at the missed surplus copies, and three changes to the list (section
  4). Some first versions said too much and were corrected when a second session checked each
  report against the files: a rule for labelled alleles was narrowed, a
  claim that the nanopore reads find errors where the HiFi reads are thin was withdrawn after a
  control, telomere repeats had been counted as ordinary sequence, and several counts were put
  right. Section 7 keeps each with its time.
- **A review of the method after the five samples' results** (2026-12-22, made in another session
  at the maintainer's word). Five of its findings were on the lists and on the words of this
  record, which was not yet committed: the rows for missing alleles, the pattern of a change in
  part of the cells on NA19036, the package's sentence at a wrong base, that a list is no count,
  and that "at no call of HPRC" was said of two files. The record was changed for them before its
  commit: the faults are counted (section 1), every listed place is set beside all seven runs of
  HPRC's calls (section 4), and a wrong base of the list says what the long reads of its sheet
  hold. The rows for missing alleles are not made anew. (They were made anew on 2026-12-24, into
  lists of their own: section 1, the last part.)
- **Files fetched beside the driver for that count**: the calls of the runs that the list did not
  compare, 50 files of the five samples from HPRC's bucket, on the maintainer's word of
  2026-12-22 (section 4; `SAMPLE.other_call_sets.fetch.tsv`).
- **The second judge's scan of HG01258 was kept** by writing that script's own marker for its last
  step, so that the scan could be read as a witness. It lies on the drive, 16 GB, to be removed.
- **Nothing was cleaned.** The driver's last stage, which removes a sample's large files, was left
  out for every sample, because the steps after a sample read them. What goes before part 2 is
  the maintainer's decision.
- **The review of 4.2 is not made** (above), and **the two overlap tables with HPRC's calls are
  not made** (section 3).
- **The machine ran on battery** from shortly after 17:00 CST on 2026-12-22, during the last
  sample's steps after its declared stages.

## What this record does not show

- **No estimate for the release as a whole.** Five samples, of which none was drawn at random.
  The rates per haplotype of 3.1 need part 2.
- **No count of a release's errors, and no measure of what the method misses.** A list holds the
  places that met the method's rules (section 1). On no sample of the pilot is the truth known
  base by base.
- **A listed place is not a proven error.** The list says where a release's own reads do not
  support it, and how many witnesses agree. The best-supported wrong bases have up to five
  witnesses that share no read with one another; a listed missing stretch of a haplotype has one
  that the long reads often do not bear out; a listed allele may be a change that part of the
  cells carry (section 1, "Known faults of the lists"), in the lists with an allele a row as well.
- **What HPRC knows of a place.** The count against HPRC's calls is of seven runs of Flagger and
  NucFlag that lay in its bucket on 2026-12-22. A call of thousands of bases at a place does not show
  that the place was known, and no call does not show that it is an error. What HPRC's polishing
  changed in a release was not compared.
- **The witnesses are not the same for every sample.** NA19036 has no parents, HG02615 no other
  assembly fit for bases, and three samples' nanopore reads are of the older chemistry. Counts of
  "best-supported" places are not to be compared across samples as if they were.
- **The other assemblies are a stand-in for the truth.** For the named samples the sample's own
  reads agree with them at nearly every stretch looked at; for HG02615's draft they do not.
- **The short reads, the long reads and the other assemblies are of DNA taken at different
  times** from cell lines. A base that part of the cells carry, and a rearranged immunoglobulin
  locus, differ between such DNA without any error of assembly.
- **What was added after results is not held out.** The steps of the table of witnesses and the
  rules of section 4 were fixed on the first samples' tables and applied to the later ones as they
  stood; for the first samples they describe what was seen.
- **Nothing was reviewed by a person.** The sheets are drawn for every listed place, and the blind
  review is not made.

## Files

| File | What |
|---|---|
| [`PREREGISTRATION.md`](PREREGISTRATION.md), [`prereg.sha256`](prereg.sha256) | what was declared, what was changed after it (section 7), and what stood at each commit and push |
| [`PLAN.md`](PLAN.md) | the plan, the rehearsal, part 1 as it is run, every file of this folder, and the follow-ups |
| [`samples_as_run.tsv`](samples_as_run.tsv), [`downloads_as_run.tsv`](downloads_as_run.tsv), [`judges.tsv`](judges.tsv) | the samples, every file fetched with its address and size, and the two chosen samples' other assemblies |
| [`part1/declared/`](part1/declared/) | the declared tables of part 1, written by `tables.py pilot` |
| [`part1/afterwards/`](part1/afterwards/) | per sample: the list and its counts, the table of witnesses, the corrections, the missing alleles by their places, the list with an allele a row and what belongs to it (`...an_allele_a_row...`, `SAMPLE.missing_alleles...`), the listed places beside every run of HPRC's calls, the long reads read by read, the nanopore tables, the discordances, the second judge's table, the scorer's small tables, the checks and the logs of what was fetched beside the driver; [`FILES.tsv`](part1/afterwards/FILES.tsv) names the script behind each and its checksum |
| [`rehearsal/`](rehearsal/) | the same scripts on NA19240 and HG01943, before the pilot |

The sheets of the long reads at the places of the lists and the cards of every high-confidence
issue are pictures on the data drive and are not in the repository.
