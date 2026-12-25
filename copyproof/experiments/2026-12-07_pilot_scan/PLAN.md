# Pilot scan of 20 HPRC release-2 samples: the plan

Written on 2026-12-07, with [`PREREGISTRATION.md`](PREREGISTRATION.md), and committed with it on
2026-12-08. That file says what is declared; this one says how the pilot is run: the order of
work, the downloads, the disk, the time, the driver, where outputs go, and what is still to
decide. When the two were committed, nothing of a pilot sample had been downloaded or opened.

The pilot is step 3 of [`../../UPDATE_2026-11-16.md`](../../UPDATE_2026-11-16.md). The full scan of
the releases is not part of it.

## The order of work

| | What | Needs |
|---|---|---|
| 0 | **Rehearsal** on the two people already run, NA19240 and HG01943, and on the truth genome. The driver and every script of this folder run end to end with 0.1.1; no pilot sample is touched. | done on 2026-12-07 ("What the rehearsal found") |
| 1 | The pre-registration is **committed and pushed**, with the anchors of the rehearsal in it. Its time is read from GitHub's activity record and logged in `prereg.sha256` with the checksum of every declared file. | the maintainer's word, given on 2026-12-08 |
| 2 | **Part 1:** the driver runs the first five samples, one after the other, and stops. | permission for 218.3 GiB of downloads; 15 to 20 hours |
| 3 | Part 1 is scored as declared, the review is drawn and made, and the record of part 1 is written. | the maintainer's word before any commit |
| 4 | **Part 2:** the other fifteen samples. | the maintainer's word, and permission for 686.3 GiB of downloads; 38 to 49 hours |
| 5 | The record is completed with part 2; a notebook entry; "What is open". | the maintainer's word before any commit |

The pilot was planned as one run of 20. On 2026-12-07 the maintainer asked to start with five. The
five are the first of the order that was already fixed: the three named samples, which hold all of
rung 5 and the phase audit, and the first two of the draw. The pre-registration says what follows
from seeing part 1 before part 2 runs (its section 1, "Two parts").

### Step 0: the rehearsal

No run of 0.1.1 on real data exists, and the driver, `adjudicate.py`, `review.py` and `tables.py`
are new. Before anything is pushed they are run where the outcome is known:

- **NA19240, through every stage of a named sample** (`scripts/run_pilot.py DATA --rehearsal
  --samples rehearsal_samples.tsv --downloads rehearsal_downloads.tsv --work pilot_rehearsal`).
  Her files are on the drive. Expected: the issue list and the seven numbers of the held-out
  record (46 of 81, 2 of 14, 64 of 76, 47 of 48, 28 of 31, 41 of 43, 8 of 12), the label's counts
  of its record (884 labelled high-confidence missing alleles; 424 of 427 sorted labelled events
  beside the release's sequence), and the Verkko audit's 13 calls with 7 confirmed. A difference is
  a fault of 0.1.1 or of the driver, and stops the work before the push.
- **HG01943, through every stage of a drawn sample**, with its reads counted again: the first run
  of the stages `check` and `count` as the pilot will use them.
- **The copy check where calls are false**: `adjudicate.py` on the truth genome's own run, with
  the public HiFi alignment of HG002 read by region.

What the rehearsal gives the pre-registration, before the push: the counts per haplotype of 3.1
with 0.1.1 and without long reads; the answers of the long-read check on two releases, for every
class; and how often the copy check shows a call on a genome where the calls are false. These are
in-sample numbers and are named so. Where a script of this folder needed a repair, it was repaired
before the push, and "What the rehearsal found" says what changed.

It ran on 2026-12-07, in a folder of its own (`DATA/work/pilot_rehearsal`). The driver's stages
took 4.5 hours over the two samples, and at its fullest the rehearsal held about 100 GiB
("Time and disk, as measured"). Every large file it needed was on the drive
(`rehearsal_downloads.tsv`). It fetched two tables of HPRC's Flagger calls for NA19240, 15 kB
together, which are on the drive under other names, and it read regions of three public
alignments (NA19240, HG01943, HG002).

The driver's stage `clean` then removed the eight large files that the driver had made, 89.5 GiB
(`rehearsal/removed_by_the_clean.tsv`), and nothing else: the CRAMs and every database of the
earlier records were kept as not its own. The two Flagger tables were removed by hand. 11.5 GiB
of run directories, fetched long reads, cards and tables stay in the rehearsal's folder until
part 1 starts.

### Steps 2 and 4: the pilot

    scripts/run_pilot.py DATA --first 5        # part 1
    scripts/run_pilot.py DATA                  # part 2, on the maintainer's word

`DATA` is the data root. The driver takes the samples of `samples.tsv` in order and runs, for
each, the stages of the table below. It can be stopped at any time and started again with the same
command. The second command goes through the first five again, finds them done, and runs on.

| Stage | What | Samples |
|---|---|---|
| `fetch` | the release, the CRAMs, and for a named sample its HGSVC3 assemblies | all |
| `check` | every FASTA and CRAM against its published MD5 | all |
| `count` | the reads' k-mers, each person once; a parent's CRAM is removed when its database is written | all |
| `labels` | exact k-mer counts of the two HGSVC3 assemblies | named |
| `short` | the scored run | all |
| `labelscan` | the release scanned once more with the two label sets | NA19036 |
| `score` | `scripts/eval_assemblies.py` | named |
| `long` | the run with the release's own long reads; places at which a request to the alignment failed are asked again (`complete_fetches.py`), and the issue list is made from the completed table | all |
| `score_long` | the same scores for that run, as scored and with every channel counted | named |
| `adjudicate` | `adjudicate.py`: what the long reads hold at every high-confidence issue | all |
| `review` | `review.py candidates`, and the cards of those issues | all |
| `plant` | HPRC's annotation and calls are fetched; errors are planted, run and scored | named |
| `verkko` | the hapmer audit on the HGSVC3 Verkko assembly | HG00733, HG02818 |
| `tables` | `tables.py sample`: the sample's small tables | all |
| `clean` | the sample's large files are removed, when the sample after it has finished | all |

**Progress is reported** to the maintainer after the rehearsal, after each named sample, at the
end of part 1, in part 2 after every fourth sample, and at once when a stage fails, a checksum does
not match or the drive falls under its floor.

## What was tried before the plan was written

On finished runs only, with reads already on the drive; nothing was fetched and nothing was
written to the data drive.

| Tried | Result |
|---|---|
| `draw.py`, twice | the same 17 samples and the same two tables, byte for byte |
| `downloads.py` on NA19240 and HG01943 | 33 of its files are on the drive under the same path, all of the size it lists; the 12 MD5 sums that the held-out record also lists are the same |
| The engine built from the tag (`cargo build --release --locked`) | the same binary, by SHA-256, as the one every earlier run used |
| `adjudicate.py`, alleles, on NA19240's scored run with the long reads of the record of 2026-11-14 | all 3,812 rows of the cluster table recovered the same; the 927 events fall in the groups of that record's table, cell by cell (2, 42, 399, 2, 15 in neither parent's reads; 24, 19, 68, 79, 277 in a parent's) |
| `adjudicate.py`, copies as first written (one measure of one copy), on the truth genome with planted errors and real HiFi reads | the count of one copy is 34; of 40 high-confidence copy-number issues at planted errors whose k-mers all lie where reads had been fetched, the long reads show 36, 4 are "cannot say", none is "not shown"; of 39 control windows taken as calls of one copy fewer or more, none is shown |
| `review.py candidates` on NA19240 | 94 issues named for the review, by class and answer |
| `scripts/run_pilot.py --dry-run` | every command of a drawn sample and of NA19036 printed |

Not tried when the plan was written: the driver on real data; `adjudicate.py` on a remote
alignment; its rules for missing haplotypes, base errors, junctions and pieces where the answer is
known; the copy check on false calls and at lower long-read depth; `tables.py`; `review.py select`.

## What the rehearsal found

Everything in this section happened before the push, on people that had been run before; no pilot
sample was touched. The tables are in `rehearsal/` (`rehearsal.py DATA --trials --databases` wrote
them, while the rehearsal's large files were on the drive).

### NA19240 gives back the earlier records

| Compared with the stored runs and tables | Result |
|---|---|
| The scored run's issue list | 2,438 issues, each the same call: sequence, place, class, role, confidence, score and channel |
| The seven numbers of the held-out record | the same: 46 of 81, 2 of 14, 64 of 76, 47 of 48, 28 of 31, 41 of 43, 8 of 12; the scorer's table and the table of planted errors are the stored ones, cell by cell |
| The label | the same: 1,258 high-confidence missing alleles, 884 of them labelled; 1,167 labelled issues in the list |
| The events by what the long reads hold, read remotely this time | the published table, cell by cell (927 events) |
| The hapmer audit on the Verkko assembly | every row of its summary: 65 calls, 13 with 10 sites or more, 7 of them confirmed, none contradicted |
| The run with long reads | every one of the stored run's 2,970 calls, and one more (next section); with every channel counted 79 high-confidence copy-number issues, 44 confirmed by both assemblies, 72 by the Verkko assembly, as the record has it |

`rehearsal/checks.tsv` holds every number, `rehearsal/issues_made_again.tsv` the issue lists call
by call.

### HG01943 gives back its stored run

HG01943 went through every stage of a drawn sample, with its three read sets checked and counted
again. Its stored run of 13 November is of 0.1.0 and was made with long reads. So the issue lists
are compared call by call without the label, and the label with its own record.

| Compared with the stored run and tables | Result |
|---|---|
| The files | all five match their published MD5 |
| The three counts | as many reads as the NYGC index lists, and as on 13 November: 737,107,244, 775,489,180 and 794,657,308 |
| The run with long reads | 2,737 issues, each the same call as in the stored run |
| The missing-sequence channel of the scored run | 1,783 issues, each the same call |
| The label | the same: 1,085 high-confidence missing alleles, 535 of them labelled; 726 labelled issues in the list |
| The events by what the long reads hold | the label record's table, cell by cell (1,007 events) |
| The places asked of the long reads | 2,235, and no request failed |

All 95 numbers that an earlier record gives for the two people come out the same
(`rehearsal/checks.tsv`).

### Requests that fail, and what the driver does about them

In a run with long reads copyproof asks the alignment file about every run of assembly k-mers that
no short read holds and about every copy-number loss: 3,082 places on NA19240, one request each. A
request that fails marks its place `fetch_failed`, and the run goes on without asking again
(`copyproof.joins.audit_points`). At such a place no wrong base and no false join is reported, and
a copy-number issue stays as the short reads left it.

- In the rehearsal 10 places failed, 9 of them copy-number losses
  (`rehearsal/places_asked_again.tsv`). In the stored run of 14 November 3 other places had
  failed. The other 3,069 rows of the two tables are the same, cell by cell
  (`rehearsal/places_asked_of_the_long_reads.tsv`).
- Between the two runs the 13 places changed five issues
  (`rehearsal/issues_that_failed_requests_changed.tsv`): a base error in each run that the other
  did not have; a surplus copy of high confidence that the stored run had lowered to low; one of
  low confidence that only the stored run had marked as carried by the long reads; and one that
  only the stored run had dropped. That is why the first pass counted 80, 45 and 73 where the
  record has 79, 44 and 72. (Its issue list is kept; its score files were replaced by those of the
  second pass.)
- The driver now asks failed places again (`complete_fetches.py`) and lets the pipeline make the
  issue list from the completed table. It uses the package's own function and the k-mers the
  package asks about; before it replaces a row it makes those k-mers again for every place on the
  same sequences and compares their number with the table's (177 of 177 the same on NA19240).
  Nothing under `src/` changes.
- All 10 places were answered at the first asking. Wherever the stored run had an answer (3,079
  places), the completed table has the same row, cell by cell. The issue list made from it holds
  the stored run's 2,970 calls and one high-confidence `BASE_ERROR` more, at a place where the
  stored run's own request had failed.
- On HG01943 no request failed in the rehearsal. Its stored run of 13 November had one failed
  place, a run of unread k-mers. Asked now, the long reads carry its k-mers, which makes no issue;
  the other 2,234 rows are the same, cell by cell, and so are the two issue lists.

What this means for the earlier records, none of which is changed here:

- The seven declared comparisons of the held-out record, and every count of its scored run, stand.
  They are of the run without long reads.
- The copy-number counts of its run with long reads (79, 44 and 72) stand as well: its three
  failed places were runs of unread k-mers, which do not enter them.
- **The count of that run's issues was one short:** the record gave 2,970, and with every request
  answered the run gives 2,971, one high-confidence wrong base more. The record was corrected on
  2026-12-08, in a change of its own ("Follow-ups" below).
- HG01943's run of 13 November had one failed place. Answered, it changes no issue.
- A retry inside the package is a change to the package, and is listed there too.

The stages that read a remote file (`fetch`, `long`, `adjudicate`) are now tried three times
before their failure stops the driver.

### Two counts of one read file are not the same, k-mer for k-mer

HG01943's three read sets were counted again with the command of 13 November, from the same
files. Each count holds as many reads as before. The databases differ
(`rehearsal/read_databases_compared.tsv`; `rehearsal/read_databases_kmers_that_differ.tsv` lists
the k-mers; `rehearsal.py --databases` reads both databases whole and walks them side by side):

| | HG01943 | HG01942 | HG01941 |
|---|---|---|---|
| k-mers in the database of the rehearsal | 672,343,851 | 677,244,091 | 685,375,920 |
| k-mers in the database of 13 November | 672,343,851 | 677,244,127 | 685,375,913 |
| in both, with the same count | 672,343,750 | 677,243,940 | 685,375,774 |
| in both, with counts one apart | 59 | 103 | 79 |
| only in the rehearsal's, each with a count of 2 | 42 | 48 | 67 |
| only in that of 13 November, each with a count of 2 | 42 | 84 | 60 |

So 143 to 235 k-mers of some 680 million differ between two counts of one file: by one in their
count, or kept in one database only at the lowest count a database keeps.

`cpk count` keeps a k-mer from its second sighting and remembers first sightings in a filter that
its threads share (`../../docs/method.md`, section 1; `engine/src/count.rs`). What the filter
answers for a k-mer can therefore depend on the order in which the threads reach the reads. The
count of 13 November ran with 6 threads and the rehearsal's with 10. Whether two counts with the
same number of threads differ was not tried.

- Nothing in the issue lists moved: HG01943's 2,737 issues are the same calls with either set of
  databases.
- In the pilot every read set is counted once, and every run of a sample reads that one count. A
  drawn sample whose databases have gone and that has to be run again gets a new count.
- `docs/method.md` says that counts are exact but for the filter's false positives. It does not say
  that two counts can differ; that is listed under "Follow-ups".

### The copy check has a second measure

The first step of the rehearsal was the copy check on the truth genome's own run, where every call
is on a genome taken as right (`rehearsal/copy_check_trials.tsv`). As first written, the check
showed 30 of its 49 copy-number issues, all 4 of high confidence among them. At those places the
long reads are thin on every copy of the stretch, as the short reads are; the truth genome is not
wrong there. A measure that sets an issue's k-mers against ordinary sequence of the whole release
cannot tell that from a copy too many.

The check now has a second measure: the k-mers that the release holds once inside the same
stretches give the depth of the locus itself, and a call is shown only when the two measures do not
speak against each other (pre-registration, section 4.1). With it, none of the 49 is shown, 18 are
not shown and 31 are "cannot say". At the planted errors it shows 32 of 40 where the first measure
alone showed 36, and still none is "not shown". The rule was changed on these two sets of calls, so
neither tests it.

NA19240 is the first data the changed rule was not changed on. Her 81 high-confidence copy-number
issues, by what the two HGSVC3 assemblies hold (`rehearsal/copy_check_beside_the_other_assemblies.tsv`):

| The two HGSVC3 assemblies | Issues | Shown | Not shown | Cannot say | Shown by the first measure alone |
|---|---|---|---|---|---|
| both confirm it | 46 | 36 | 2 | 8 | 39 |
| one confirms it | 29 | 15 | 2 | 12 | 23 |
| neither confirms it | 6 | 1 | 1 | 4 | 3 |

The first measure alone shows 65 of the 81 and the two together 52. The difference is 3 among the
issues that both assemblies confirm and 10 among the others.

By class the check is uneven. Of the 68 surplus copies it shows 47, and 46 of those are confirmed
by one assembly or both. Of the 12 collapses it shows 4 and does not show 4, and all 8 are
confirmed by one assembly or both: for a collapse, "not shown" has not gone with a call that the
other assemblies contradict. The pre-registration says so (section 4.1).

HG01943 has no other assemblies. Of its 36 high-confidence collapses the check shows 9 and does
not show 20. At 15 of those 20 the first measure is below zero: the long reads hold the stretch's
k-mers at fewer copies than the release does, where the short reads count more (3 of the 4 not
shown on NA19240; `rehearsal/collapses_by_the_two_measures.tsv`). The check cannot say which kind
of read is right there. Collapses are among the cards of the review.

One case had no rule: an issue at whose locus the release holds 20 k-mers or more once, half or
more of which are in no long read. No depth can be taken there, and the first measure is not to
be trusted there either. It is now "cannot say" (one issue of NA19240, which was "cannot say"
before as well; no answer of the two trials changed).

### The check of missing haplotypes, where the answer is known

The truth genome with planted errors has long reads aligned to it within 50 kb of every planted
error (record of 2026-11-13). `adjudicate.py` was put to the 65 high-confidence
`MISSING_HAPLOTYPE` issues of its run (`rehearsal/haplotype_check_at_planted_errors.tsv`,
`rehearsal/allele_check_trials.tsv`):

| High-confidence missing haplotypes of the planted genome | Issues | Shown | Not shown | Cannot say |
|---|---|---|---|---|
| at a planted deletion or overwritten stretch | 30 | 30 | 0 | 0 |
| at the homologous place of an overwritten stretch | 11 | 10 | 1 | 0 |
| elsewhere, where no long read was fetched: the truth genome's own calls | 24 | 0 | 0 | 24 |

The one that is not shown lies at the homologous place of a 10-kb overwritten stretch. The
pipeline names both places, because both now hold the same sequence; the long reads there are
longer than the stretch, lie on the right haplotype by their flanks, and hold the release's
sequence. The answer is right for that place.

The same rules were put to the truth genome's own run, whose calls are on a genome taken as
right. The public alignment of its HiFi reads was read at 219 places, in 131 seconds
(`rehearsal/remote_fetches.tsv`; the answers in `rehearsal/allele_check_trials.tsv` and
`rehearsal/haplotype_check_on_the_truth_genome.tsv`):

| High-confidence calls of the truth genome's own run | Issues | Shown | Not shown | Cannot say |
|---|---|---|---|---|
| `MISSING_HAPLOTYPE` | 21 | 3 | 15 | 3 |
| `MISSING_ALLELE` | 62 | 42 | 20 | 0 |
| `BASE_ERROR` | 2 | 2 | 0 | 0 |

- **Missing haplotypes.** 15 of the 18 that get an answer are not shown. Of the 3 that are shown,
  2 lie inside an interval of the truth genome's own list of known issues
  (`DATA/hg002/annot/hg002v1.1_issues.v4.bed`) and the third 14 kb from one; none of the other 18
  lies inside one. With the planted errors, this is the first trial of that rule on both sides:
  true calls shown, calls on a genome taken as right mostly not.
- **Missing alleles.** At 42 of the 62 the long reads hold the allele: a minority or about half of
  them, never nearly all. Part of the reads of both kinds hold sequence that the truth genome
  lacks. For a missing allele "shown" therefore does not say that the release is wrong, which the
  pre-registration states for this class.
- **Base errors.** At both, nearly all long reads hold the reads' allele.

### The two releases, class by class

The answers of the long-read check on NA19240 and HG01943, for every class, are in the
pre-registration (section 4.1) and in `rehearsal/adjudication.tsv`. Two things in them were not
known before:

- **Base errors depend on the depth of the long reads.** On NA19240, at a count of 17 per copy,
  60 of 76 lie where fewer than 10 long reads can be sorted. On HG01943, at 32, it is 9 of 42, and
  the other 33 are all shown.
- **The declared check and the package's own rule differ at 8 of those 33**
  (`rehearsal/base_errors_by_two_checks.tsv`). There 26 to 33 long reads hold the reads' allele
  and 2 to 8 the release's sequence. The declared check goes by the share and answers "shown"; the
  package's rule finds the release's k-mers in long reads and calls them carried. Both are
  reported side by side in the pilot, as declared.

In ordinary sequence taken as a call, the copy check shows none of 124 windows on NA19240 and
none of 89 on HG01943, in either direction (`rehearsal/controls_as_calls.tsv`).

### What was changed in the scripts of this folder

All of it before the push, and none of it under `src/` or `engine/`:

- `adjudicate.py`: the second measure of the copy check, and "cannot say" where the locus gives no
  depth (above).
- `scripts/run_pilot.py` and `complete_fetches.py`: failed places are asked again, and a stage that
  reads a remote file is tried three times (above).
- `tables.py`: the answers on missing alleles and haplotypes are also counted place by place
  (`locus`, `twin`), and each run with long reads lists how many places were asked again.
- `budget.py`: the sizes measured in the rehearsal (below).

`tables.py pilot` and `review.py select` were run on the two samples as if they were a pilot of
two: every table of the record was written, and 115 cards were drawn.

### Time and disk, as measured

The driver's own list of the stages it finished is `rehearsal/stages_as_they_ran.tsv`, with the
seconds of each and the free space after it; `rehearsal/remote_fetches.tsv` has the fetches of
long reads.

| Stage | NA19240, as a named trio | HG01943, as a drawn sample |
|---|---|---|
| `check` | 139 s | 123 s |
| `count` | on the drive | 2,175 s: 722, 720 and 731 s for the three people |
| `labels` | on the drive | |
| `short` | 973 s | 912 s |
| `score` | 133 s | |
| `long` | 1,712 s for 3,082 places; 567 s more to ask 10 of them again and to make the issue list again | 724 s for 2,235 places |
| `score_long` | 250 s | |
| `adjudicate` | 2,570 s, of which 1,998 s are its two remote fetches | 2,799 s, of which 2,078 s |
| `review`, `tables` | 19 s | 18 s |
| `plant` | 1,741 s | |
| `verkko` | 353 s, with the exact counts of the release's two haplotypes on the drive | |

Sizes, from the free space after each stage and from the driver's log of what its `clean` removed
(`rehearsal/removed_by_the_clean.tsv`):

- the scored run: 20.8 GiB with five read sets (NA19240), of which the track is 18.4, and 15.1 GiB
  with three (HG01943), of which the track is 12.5;
- three read databases: 19.1 GiB;
- the planted genome and its run: 22.7 GiB, of which the FASTA is 5.6 and the track 14.1;
- the audit on the Verkko assembly: 22.0 GiB, of which the track is 19.9;
- on HG01943, the run with long reads 0.4 GiB and the adjudication 0.5 GiB.

The `clean` removed 58.0 GiB of NA19240's files and 31.5 GiB of HG01943's. `budget.py` now uses
these sizes.

Between 14:33 and 15:01 the free space on the drive rose by 127 GiB. That was not the rehearsal:
something outside this project's folder was removed. The free space named under "Disk" is what
was measured at the time, and it may not stay.

## Downloads

Every file is in `downloads.tsv` with its address, its size and, where a table publishes one, its
MD5 (`downloads.py` made it from public file lists and header-only requests;
`downloads_by_sample.tsv` sums it).

| What | Source | Files | Size |
|---|---|---|---|
| NYGC 30x CRAMs: 20 samples, 19 mothers, 19 fathers | `1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/` | 58 | 862.2 GiB |
| HPRC release 2: two haplotype files per sample, with `.fai` and `.md5` | `s3-us-west-2.amazonaws.com/human-pangenomics/` | 120 | 33.4 GiB |
| HGSVC3 Verkko and hifiasm assemblies of the three named samples | `ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/` | 27 | 8.9 GiB |
| HPRC's segmental-duplication and satellite annotation of the three named samples; its Flagger and NucFlag calls of all 20 | `human-pangenomics`, as above | 92 | 0.1 GiB |
| **To the drive, over the whole pilot** | | 297 | **904.6 GiB** |
| ... of that in part 1 (five samples) | | 102 | 218.3 GiB |
| ... and in part 2 (fifteen samples) | | 195 | 686.3 GiB |
| HPRC's HiFi-to-release alignments, read by region and never stored whole (82 to 164 GiB each) | `human-pangenomics`, as above | 20, with their indexes | under 1 GiB kept per sample (0.9 GiB on HG01943, with the files of the run with long reads) |

A trio is 43 to 52 GiB, NA19036 28 GiB. The total is what is fetched over the pilot, not what is
on the drive at one time. The CRAMs are there only while they are needed: both parents' go when
their reads are counted, the child's when the sample is cleaned, so the reads of two samples at
most are on the drive together. The CRAMs'
indexes are not fetched: no stage reads them, and the server lists two of them (HG00619 and
HG00620, the parents of HG00621) with a size of zero.

## Disk

848 GiB were free on the data drive on 2026-12-07 at 19:00, after the rehearsal was cleaned.
`disk_budget.tsv` walks through the driver's stages sample by sample (`budget.py 848`), with the
sizes measured in the held-out test and in the rehearsal.

| | Part 1 | Both parts |
|---|---|---|
| Free before the pilot | 848 | 848 |
| Fetched | 218 | 905 |
| The fullest moment, above the start | 272 | 325 |
| Free at the fullest moment | 576 | 523 |
| On the drive at the pause after part 1, the fifth sample not yet cleaned | 199 | |
| Kept when the last sample is cleaned | | 228 |
| Free then | 649 | 620 |
| Kept when the record is accepted and the named samples' databases go | | about 120 |

(GiB.) The named samples are the large ones: they keep their databases, so part 1 leaves more on
the drive than five drawn samples would.

The free space is not the pilot's to count on. In the morning 733 GiB were free; the 115 GiB more
come from a removal outside this project's folder and from nothing the pilot did. What the pilot
needs does not depend on the start: 272 GiB above it at the fullest moment of part 1, and 325 GiB
over both parts. With the 733 GiB of the morning that would leave 461 and 408 GiB free.

**What goes, and when.**

- A parent's CRAM: when its reads are counted and the count holds as many reads as the index lists.
- When the sample after it has finished its stages: the child's CRAM, every track
  (`scan.track.bin`: the scored run's, the label scan's, the planted run's, the Verkko run's), the
  planted genome and, for a drawn sample, the three read databases. Everything that reads a track
  has run by then: the scorers, `adjudicate.py` and the cards.
- The one-sample delay keeps a sample's inputs for as long as its tables can be looked over.
- A named sample keeps its read databases and its exact databases until the record is accepted.
- **Kept per sample:** the release, the run directories without their tracks, the long reads
  fetched for the adjudication, the cards and the tables. About 5 GiB for a drawn sample.

A drawn sample that has to be run again needs its CRAMs again: about two hours. Keeping all read
databases instead would hold 330 GiB more at the end and about 290 GiB more at the fullest moment
(19.5 GiB for each of 15 drawn samples already cleaned). About 230 GiB would be free then with
today's free space, and about 115 GiB with the morning's, which is under the driver's floor.

The driver stops when less than 150 GiB are free. It removes only files that it fetched or made
itself; each sample's list is `DATA/work/pilot/SAMPLE/owned.tsv`. If the pilot should need more
room than this budget, no older data is removed for it: the session that started this one is asked.

## Time

Per stage, as the rehearsal measured it on this machine ("Time and disk, as measured"). What the
rehearsal did not run comes from the fetch logs of the two earlier trios and from the held-out
record (`../2026-11-14_na19240_heldout/README.md`, "Run"). The drive's stalls are in these numbers
only as far as they were in the measurements.

| Stage | A drawn sample | Where the number comes from |
|---|---|---|
| `fetch`, 43 to 49 GiB | 41 to 71 min | not run in the rehearsal: 12.3 MB/s for HG01943's trio, 18.8 MB/s for one file of HG004, each fetched alone |
| `check` | 2 min | 123 and 139 s |
| `count`, three people | 36 min | 2,175 s |
| `short` | 15 to 16 min | 912 and 973 s |
| `long` | 12 to 29 min | 724 s for 2,235 places, 1,712 s for 3,082 |
| `adjudicate` | 43 to 47 min | 2,570 and 2,799 s |
| `review`, `tables` | under 1 min | 18 and 19 s |
| **A drawn sample** | **2.5 to 3.4 hours** | |

When places of the run with long reads have to be asked again, `long` takes about 10 minutes more
(567 s on NA19240), and up to 38 minutes of waiting if they keep failing.

A named trio adds about 1.2 hours: `labels` 22 min and the two exact counts of `verkko` about 11
min, neither of which ran in the rehearsal (the held-out record's 22 min for two assemblies);
`score` and `score_long` 6 to 7 min; `plant` 29 min; `verkko` 6 min. NA19036 takes 2.8 to 3.5
hours. So **part 1 takes 15 to 20 hours** (15.5 to 19.3) and **part 2 38 to 49 hours** of machine
time, with the machine awake, on the network and the drive connected throughout. Of that, 3.5 to
5.3 hours of part 1 and 11 to 17 hours of part 2 are downloads, which run alone because the drive
takes one heavy job at a time. The review's estimate was about 40 hours for all 20; the difference
is the downloads and the adjudication.

## The driver

`scripts/run_pilot.py` (its header lists the options).

- **One heavy job at a time.** Samples and stages run one after the other; a lock keeps a second
  driver out; before each stage the driver waits while another copyproof job runs on the machine.
- **Stop and resume.** A finished stage leaves a marker (`DATA/work/pilot/SAMPLE/done/STAGE`).
  Killing the driver loses the running stage only; `touch DATA/work/pilot/STOP` stops it after the
  running stage. The same command starts it again.
- **It refuses to run** when the code differs from the tag in `FROZEN_TAG`, and a pilot sample when
  `DATA/work/pilot/prereg_pushed` is not there. That note is written by hand once GitHub's
  activity record shows the push.
- **Exit status:** 0 done, 2 a stage failed, 3 the drive is short of space, 4 stopped on request,
  5 refused.
- **It never removes** a file it did not fetch or make.
- **A stage that reads a remote file** (`fetch`, `long`, `adjudicate`) is tried three times, two
  minutes apart, before its failure stops the driver. Each takes up where it stopped.
- **In the run with long reads** it asks again at the places where a request failed, up to six
  times over 38 minutes, and keeps the first issue list beside the one made from the completed
  table (`issues.before_asking_again.tsv`), so that the record can say what the asking changed.
  A place that stays without an answer stops the sample's stage.

## Where outputs go

| What | Where |
|---|---|
| Downloads | `DATA/nygc`, `DATA/hprc_r2/SAMPLE`, `DATA/hgsvc3/SAMPLE` |
| Read and assembly databases | `DATA/kmerdb` |
| Runs, adjudication, cards, logs, markers, per-sample tables | `DATA/work/pilot/SAMPLE` (`short`, `long`, `adjudication`, `review`, `plant`, `verkko`, `logs`, `done`, `tables`) |
| The driver's log and progress | `DATA/work/pilot/driver.log`, `progress.tsv` |
| The small tables of the record | this folder, copied by `tables.py pilot` at stage 3 |

`LOCAL_NOTES.md` of the main checkout, which is not in git, gets a section on the pilot's files
when the first of them is written.

## Files of this folder

| File | What |
|---|---|
| `PREREGISTRATION.md`, `PLAN.md` | what is declared; how it is run |
| `FROZEN_TAG`, `prereg.sha256`, `hashes.py` | the code under test; the checksum of every declared file, block by block; the script that writes a block |
| `draw.py`, `draw.tsv`, `samples.tsv` | the draw; the 117 eligible samples in its order; the 20 samples in the order they are run |
| `downloads.py`, `downloads.tsv`, `downloads_by_sample.tsv` | every file with its address, size and published MD5 |
| `budget.py`, `disk_budget.tsv` | the disk, sample by sample |
| `predictions.py`, `predictions.tsv` | every declared number with its source |
| `adjudicate.py` | what the release's own long reads hold at every high-confidence issue |
| `complete_fetches.py` | asks the long reads again at the places where a request of the run with long reads failed |
| `review.py` | the cards of the blind review |
| `tables.py` | a sample's tables; the pilot's tables and verdicts |
| `rehearsal.py`, `rehearsal/` | the rehearsal's results beside the earlier records' numbers; the trials of the long-read check where the answer is known; two counts of one read file, k-mer by k-mer; times and sizes |
| `rehearsal_samples.tsv`, `rehearsal_downloads.tsv` | the two people of the rehearsal, and their files, all of which are on the drive |
| `as_run.py`, `samples_as_run.tsv`, `downloads_as_run.tsv`, `judges.tsv`, `disk_budget_as_run.tsv` | since 2026-12-21: the samples and files as they are run, and the other assemblies of the two chosen samples |
| `second_judge.py` | since 2026-12-21: the two chosen samples' other assemblies as a second judge, by the frozen scorer |
| `cards_for_every_issue.py` | since 2026-12-21: the card of every high-confidence issue, drawn before a sample's track goes |
| `the_list.py`, `evidence_sheet.py` | since 2026-12-21: per release, the places its own reads do not support; and the long reads at a place, base by base, or their depth along the copies |
| `checks_after_the_scored_run.py` | since 2026-12-21: two failures of a scored run that would pass unnoticed, and how many places the run with long reads leaves out |
| `parents_as_a_witness.py` | since 2026-12-21: what the parents' reads, and a named sample's other assemblies, hold of the release's k-mers at the places asked of the long reads; since 2026-12-22 also a chosen sample's other assembly that can judge bases, from the second judge's scan |
| `collapse_candidates.py` | since 2026-12-21: stretches of excess depth, counted where the truth is known and listed apart for a sample |
| `after_a_sample.py` | since 2026-12-21: the scripts above and the two below for one finished sample, in a fixed order, each step once |
| `nanopore_trial.py` | since 2026-12-21: the release's nanopore reads asked what its HiFi reads were asked; a trial on NA19240, run that day, and since then run on the pilot samples beside the list |
| `wrong_bases_by_their_support.py` | since 2026-12-21, after the first sample's results: the listed wrong bases with every witness, counted step by step |
| `reads_at_every_place_asked.py` | since 2026-12-21, after the first sample's results: the long reads read by read at every place a run with long reads asked about, and the release's bases that only part of them hold |
| `stalled_remote_reads.py` | since 2026-12-21: a watch that stops a read of a remote alignment that no longer moves, so that its step asks again |
| `nanopore_as_a_second_witness.py` | since 2026-12-22, after the three named samples' results: the nanopore reads' answers counted where a place's sequence is taken as real, at the listed wrong bases and at what only part of the long reads hold, each by what lies around the place |
| `discordances_by_the_reads.py` | since 2026-12-22, after the three named samples' results: every assessable discordance of 5 kb and more with what the sample's own short reads hold there, whether the package's own segments cover it, and whether it lies in an immunoglobulin locus |
| `long_run_every_place.py` | since 2026-12-21: a second pass that asks the long reads at every qualifying place, beside the declared run |
| `mitochondrial.py` | since 2026-12-21: whether a release's sequence of 16 to 17 kb, on which the list names no place, is the mitochondrial genome |
| `record_tables.py` | since 2026-12-22: copies into the record, byte for byte, the tables that the scripts added since 2026-12-21 write into a sample's folder; it computes nothing |
| `hprcs_call_sets.py` | since 2026-12-22, after the results of all five samples and a review of the method: fetches the runs of HPRC's Flagger and NucFlag that the list did not compare, and sets every listed place beside all seven runs, by three rules for a call at a place, by the kind of change, by run, and with the places moved as a control |
| `missing_alleles_by_their_places.py` | since 2026-12-22, after that review: the listed missing alleles an allele a row with the long reads at each place it is named at, and the counts of the faults of their rows |
| `an_allele_a_row.py` | since 2026-12-24, after the record of part 1: a list once more, into a folder of its own, with a missing allele as one row at the place its long reads point to, its position from the sheets' table of corrections, the alleles with the pattern in a table of their own, and the table of corrections anew; the first list stays as it is |
| `README.md` | since 2026-12-22: the record of part 1 |
| `part1/declared/` | the declared tables of part 1, as `tables.py pilot` wrote them on 2026-12-22 from the five samples as run |
| `part1/afterwards/` | the tables of what was added since 2026-12-21, a sample a set, as `record_tables.py` copied them; `FILES.tsv` names the script behind each |
| `../../tests/test_pilot_as_run.py` | tests of what was added on 2026-12-21 and 2026-12-22 |
| `../../scripts/run_pilot.py`, `../../tests/test_pilot.py` | the driver; tests of the draw, the driver's order of work and the rules that need no data |

## To decide

For the maintainer:

1. **The downloads of part 1:** 218.3 GiB to the drive, from the three sources above, and regions
   of five HPRC alignments. Part 2's 686.3 GiB are asked for when part 2 is.
2. **Who reviews the cards**, and with that whether the reviewer sees the long reads in a genome
   browser or as pictures. At most 136 cards after part 1; at 2 to 3 minutes a card that is 4 to 7
   hours.
3. **The delay before a drawn sample's databases go** (one sample), or keeping them all.

Decided on 2026-12-07: the rehearsal before the push (step 0), with its reads of three public
alignments; and to start with five samples.

Decided on 2026-12-08: the plan and the pre-registration are committed and pushed as they stand,
with NOTEBOOK entry `2026-12-07 (y)`, which names the pre-registration and reports the rehearsal;
the entry on the result comes with the record. And the held-out record's count is corrected in a
change of its own (under "Follow-ups").

Noted, with no decision needed unless the maintainer wants one: two of the drawn samples are named
elsewhere in the repository, outside the sample table (HG02145 in the review of 2026, HG01978 in a
population panel of a litmus test). copyproof was run on neither. Those lines were not read
(pre-registration, section 5), and both samples stay in the draw.

## Part 1 as it is run, since 2026-12-21

The sections above are the plan as it was pushed on 2026-12-08. On 2026-12-21, before any pilot
sample was run, the maintainer allowed part 1 with its downloads and changed its fourth and fifth
samples. The pre-registration records the change and its reason (section 7). This section says
what it does to the logistics.

| | As pushed | As run |
|---|---|---|
| Part 1 | HG00733, HG02818, NA19036, HG01175, HG01109 | HG00733, HG02818, NA19036, HG01258, HG02615 |
| Part 2 | 15 drawn samples | all 17 drawn samples, HG01175 and HG01109 first |
| Downloads of part 1 | 218.3 GiB | 237.7 GiB, of which 18.3 are the other assemblies of the two chosen samples |
| Downloads of part 2 | 686.3 GiB | 777.3 GiB |
| Time of part 1 | 15 to 20 hours | about 18 to 21 hours |

(`as_run.py` writes `samples_as_run.tsv`, `downloads_as_run.tsv`, `judges.tsv` and
`disk_budget_as_run.tsv`. The declared tables are not changed.)

What the maintainer asked of part 1 on 2026-12-08 and 2026-12-21 is a result that can be put to
the HPRC consortium and backed place by place: per release, the places that are not supported by
the reads the release was built from, in plain words, with the evidence at each. The outputs added
below serve that; the declared comparisons are reported after it.

**How the driver is called.** One sample at a time, with the list as run and with every stage but
`clean`:

    scripts/run_pilot.py DATA --samples samples_as_run.tsv --downloads downloads_as_run.tsv --first N \
        --stages fetch check count labels short labelscan score long score_long adjudicate review plant verkko tables

for N from 1 to 5. The first three samples are the same in both lists, and HG00733 was started
with the declared one and the declared stages; no clean runs in a call for the first sample.
Nothing is cleaned during part 1 (pre-registration, section 7, "after a review of the method"): a
second pass over a sample may be needed, and the tracks are read by what follows. What follows is
made for each sample; `after_a_sample.py DATA SAMPLE` runs all of it but the first and the
second-judge step when the driver has finished the sample, each step once and the second pass
last, since it takes longest:

- When its scored run is done, `checks_after_the_scored_run.py SAMPLE DATA/work/pilot/SAMPLE
  --stop DATA/work/pilot/STOP` looks at two things that nothing else looks at: whether the step
  that looks for missing sequence reached its cap of reads, and whether the reads and the release
  are of one person. A failure stops the driver before the sample's next stage. It also says how
  many runs of unread k-mers the run with long reads will leave out.
- `cards_for_every_issue.py DATA/work/pilot/SAMPLE` draws the card of every high-confidence issue:
  about 2,000 cards, 5 minutes and 0.2 GiB a sample.
- Where more than 3,000 runs of unread k-mers qualify, `long_run_every_place.py DATA SAMPLE` asks
  the long reads at all of them in a second pass, into `long_every_place/`: about as long as the
  stage with long reads, half an hour to an hour. It runs while the next sample's files are
  fetched. The declared run in `long/` stays, and the declared tables are made from it.
- For HG01258 and HG02615, `second_judge.py DATA SAMPLE` fetches the sample's other assemblies
  (12.8 and 5.5 GiB), counts them, scans the release once more with them and runs the frozen
  scorer. It does not start while a driver runs. About an hour for HG01258 and half an hour for
  HG02615; neither is measured. The step was tried on NA19240 with her two HGSVC3 assemblies as
  the judges: all 15 tables of the scorer come out as the driver made them, line for line, for the
  scored run and for the run with long reads (`rehearsal/second_judge_on_NA19240.tsv`,
  `rehearsal/second_judge_on_NA19240_beside_the_driver.tsv`). The scan took 130 s.
- `parents_as_a_witness.py SAMPLE DATA/work/pilot/SAMPLE OUT.tsv` counts, for every place that the
  run with long reads asked about, how many of the release's k-mers that the sample's short reads
  lack are held by each parent's reads, and by the other assemblies that a named sample's run
  carries. It reads the scored run's track: 3 minutes. The list takes its table with `--witness`.
- `the_list.py SAMPLE DATA/work/pilot/SAMPLE OUT --qc DATA/hprc_r2/SAMPLE/qc --annot
  DATA/hprc_r2/SAMPLE/annot` writes the sample's list: every finding once, where its own reads
  point, with what the two kinds of read hold, where the place lies, and HPRC's calls there. A
  named sample's calls and annotation are on the drive when its stages have run. The two chosen
  samples' calls are fetched when every scored run of part 1 is done, and their annotation when
  the maintainer allows it; their lists are made without those columns until then. With
  `--long-run long_every_place` the list reads the second pass.
- `evidence_sheet.py SAMPLE DATA/work/pilot/SAMPLE DATA/hprc_r2/SAMPLE LIST OUT --fetch` draws the
  long reads at each listed wrong base, missing allele and join: 0.3 s a place from the kept
  reads, and one more read of some 500 small stretches of HPRC's alignment for the places that
  only the run with long reads has. A join across a run of N too long to draw gets a sheet for
  each edge. A copy-number issue of the scored run gets a sheet of the long reads' depth along
  every stretch that holds its k-mers. It also writes the corrections: at a wrong base or a
  missing allele, what the reads have at each position where they differ from the release, and how
  many of them. With `--tables-only` it draws nothing and takes a minute. Neither script needs the
  sample's track, and the driver leaves the release's files on the drive, so both can wait.
- `mitochondrial.py SAMPLE DATA/work/pilot/SAMPLE DATA/hprc_r2/SAMPLE REFERENCE OUT` says whether
  the release's sequence of 16 to 17 kb, on which the list names no place, is the mitochondrial
  genome: the share of its 31-mers in the mitochondrial sequence of GRCh38, which is on the drive.

Added after the first sample's results (pre-registration, section 7, the entry of 2026-12-21 and
2026-12-22); what these give was looked at afterwards:

- `wrong_bases_by_their_support.py SAMPLE LIST_DIR SHEETS_DIR OUT` puts every witness of a listed
  wrong base in one table and counts the places step by step. It reads tables only and takes a
  second. `after_a_sample.py` runs it after the sheets, and again after the second pass.
- `reads_at_every_place_asked.py SAMPLE DATA/work/pilot/SAMPLE DATA/hprc_r2/SAMPLE OUT --long-run
  RUN` reads the long reads at every place that the run asked about and writes, beside its counts,
  the table of what only part of the long reads hold. One request to HPRC's alignment for some
  thousands of short stretches, of which under 1 GB of reads is kept: 76 minutes for HG00733's
  5,019 places and 31 for HG02818's 4,569. `after_a_sample.py` runs it last, at the
  places of the second pass where there is one. With `--no-fetch` it makes its tables again from
  the reads on the drive.
- `nanopore_trial.py ask SAMPLE DATA/work/pilot/SAMPLE/long_every_place OUT --bam ADDRESS
  --witness TABLE` asks HPRC's nanopore alignment of the release at the same places: 6 to 15 GiB
  read and nothing kept but two tables, 86 minutes for HG00733 and 112 for HG02818. Not a step of
  `after_a_sample.py`: it is started by hand when a sample's second pass is done. What it gives
  is a second witness at places where the HiFi reads answer, and stays beside the list.
- `stalled_remote_reads.py LOG --root PID` runs beside all of it since 2026-12-21, 20:33 CST.
- A named sample without parents (NA19036) gets its two other assemblies as a witness from the
  scan that the driver makes for its scoring (`labels/scan`); `after_a_sample.py` passes it.

Added after the results of all five samples and a review of the method (pre-registration,
section 7, the last entry of 2026-12-22); looked at afterwards:

- `after_a_sample.py` has a last step, `counted`: the list is made once more with `the_list.py
  --evidence`, the table of its sheets, and each wrong base then says what the long reads of its
  sheet hold. A second, where the second pass made a list of its own.
- `hprcs_call_sets.py fetch DATA SAMPLE ...` lists HPRC's bucket and brings a sample's files of the
  six tracks that the list did not compare and the files of NucFlag v0.3.3 that were issued again,
  each into a folder of its own under `DATA/hprc_r2/SAMPLE/qc_other_runs/`: 10 files and 2.5 to 4.4
  MB a sample, in seconds. Only for a sample whose scored run is done (section 5). `hprcs_call_sets.py
  count SAMPLE LIST CORRECTIONS DATA/hprc_r2/SAMPLE/qc DATA/hprc_r2/SAMPLE/qc_other_runs
  DATA/work/pilot/SAMPLE/call_sets --support TABLE` reads tables only and takes a second.
- `missing_alleles_by_their_places.py SAMPLE LIST CORRECTIONS OUT` reads the list and the table of
  corrections and writes beside the list; a second.

Neither of the two scripts is a step of `after_a_sample.py`: the fetch waits for the scored runs.

Added on 2026-12-24, after the record of part 1 (pre-registration, section 7, the entry of that
day, written before a row was made):

- `after_a_sample.py` has a last step, `alleles`: `an_allele_a_row.py SAMPLE LIST CORRECTIONS OUT
  --qc DATA/hprc_r2/SAMPLE/qc` makes each list once more with a missing allele as one row, into a
  folder of its own beside the first (`list_an_allele_a_row`, and `list_every_place_an_allele_a_row`
  for a sample with a second pass). It reads the first list, the table of corrections of its
  sheets and the two call files that the first list read, and takes a few seconds. The first list
  and its sheets are not touched, and the script refuses to write into their folders.
- `hprcs_call_sets.py count` is then run by hand on the new list of record and its table of
  corrections, into `DATA/work/pilot/SAMPLE/call_sets_an_allele_a_row`, with the table of
  witnesses of the first list.

Added after the three named samples' results (pre-registration, section 7, the entry of
2026-12-22); looked at afterwards as well, and neither is a step of `after_a_sample.py`:

- `nanopore_as_a_second_witness.py SAMPLE NANOPORE_DIR ASKED_DIR OUT --support TABLE --chemistry
  NAME` counts the nanopore reads' answers from the tables of the two scripts above and of
  `wrong_bases_by_their_support.py`. It reads tables only and takes seconds; it is run when a
  sample's nanopore reading is done, into the folder of that reading.
- A chosen sample's second judge runs before `after_a_sample.py`, and with `--keep-track` where
  `judges.tsv` names an assembly of it that can judge bases (HG01258: `hifi_trio`): the witness
  step then reads that scan too (`parents_as_a_witness.py --others-from`), and the list and the
  table of witnesses have the other assembly beside the parents. The kept scan, about 20 GiB, is
  removed when the steps after the sample are done.
- `discordances_by_the_reads.py SAMPLE SEGMENTS DATA/work/pilot/SAMPLE/short OUT --release
  DATA/hprc_r2/SAMPLE --indexes SHEETS_DIR --reference GRCh38` takes the scorer's table of
  discordances (`short.eval.segments.tsv` of a named sample; the second judge's table of a chosen
  one) and the windows and the summary of the scored run, so it is run before a sample is cleaned. It reads about
  half a gigabyte from the drive, cuts the discordances out of the release and aligns them to the
  three immunoglobulin loci of GRCh38 with minimap2 (2.30 here; samtools 1.22.1): under a minute.

**Disk.** `disk_budget_as_run.tsv` (`as_run.py --free 848`) has the list as run without the other
assemblies, and with the declared cleaning: the fullest moment of part 1 is then that of the three
named samples, 272 GiB above the start. With nothing cleaned, part 1 ends with 447 GiB on the
drive by the same table (what each sample keeps and what its clean would have removed: 127.5,
128.7, 86.4, 52.5 and 51.8), and the other assemblies add 18 GiB of files and about 24 GiB of
exact databases, and for the time of a scan a track of about 26 GiB. So the fullest moment of part
1 is about 515 GiB above the start, of 848 GiB that were free on 2026-12-21 before the first
download, and the driver's floor of 150 GiB is not reached. What is cleaned before part 2, and
when, is the maintainer's to say; part 2 as declared needs the cleaning.

**The rehearsal's folder** was to stay until part 1 started. It stays until the first pilot sample
has finished: the lists and the sheets are made on it first.

Decided on 2026-12-21: the downloads of part 1 as it is run, 237.7 GiB; its fourth and fifth
samples; that the method is reviewed as built and the review's findings are acted on before the
first report; and, with that, that nothing is cleaned during part 1. Later that day: that the
pilot's downloads from the sources it already uses need no asking, each report saying what was
fetched (with that, HPRC's annotation of the two chosen samples, 72.2 MiB, was fetched, and the
nanopore alignments are read by region); and a table per sample of the release's bases that only
part of its long reads hold. Still open: who reviews the cards; and what is cleaned before part
2, which as declared needs the cleaning.

## Follow-ups, not part of the pilot

Found on the way and left as they are:

- **The package does not ask again after a failed request** (`copyproof.joins.audit_points`). The
  driver completes the table from outside; the repair belongs in the package, after the pilot, as
  a change of its own.
- **The held-out record's count was one short, and is corrected.** Its run with long reads had 3
  places without an answer. With every request answered that run gives 2,971 issues, not 2,970:
  one high-confidence `BASE_ERROR` more, 561 instead of 560. The record was corrected on
  2026-12-08 in a change of its own (commit `149e628`, merged as `0869c9a`), in the form the
  maintainer chose: the stored run's tables are kept as that run wrote them, the record gives
  both numbers, and the run made again with the frozen code of the test is set beside them
  (`../2026-11-14_na19240_heldout/README.md`, "Corrected on 8 December 2026"). It finds the one
  issue more at the place where the rehearsal found it with 0.1.1. None of the seven declared
  comparisons and no count of the scored run is touched: those are of the run without long
  reads. This change holds none of that correction.
- **HG01943's run of 13 November** had 1 place without an answer. Answered in the rehearsal, it
  makes no issue, and the two issue lists are the same (2,737 issues). No committed number changes.
- **Two counts of one read file differ in some hundreds of k-mers** ("What the rehearsal found").
  `docs/method.md`, section 1, says that counts are exact but for the filter's false positives; it
  does not say that a count made with several threads is not repeatable k-mer for k-mer. Whether to
  say so there, or to make the count repeatable, is a change of its own.
- **Faults that the review of the method found in the package** (2026-12-21; made in another
  session on the stored tables of the rehearsal samples and on the code). None is repaired during
  the pilot. The list works around the first five, which were checked again here on the
  rehearsal's tables; the others are as the review reports them.
  - An issue is written at every place of a finding, and the declared check answers for the
    finding as a whole: a missing allele at a place whose own long reads hold the release's
    sequence (the `locus` of an allele is simply the first haplotype), a copy too many at the
    copies that the reads do hold (32 of NA19240's 47 shown rows are partners). The cards of the
    blind review are drawn by the same rows (`review.py`, a declared script): to be settled before
    the review is drawn.
  - The audit of joins needs 500 bases on both sides of a place and has no guard for the end of a
    sequence or a run of N (`copyproof.joins.audit_points`); a place can end past its sequence
    (HG01943 cp002702, by 19 bases). The rule was shown to work on alignments with secondary
    records, and HPRC's alignments hold almost none.
  - The run with long reads adds k - 1 to an end that is exclusive already (`copyproof.pipeline`,
    step S4): its wrong-base places are 30 bases too long, which is how the scored run's wrong
    bases came to be listed twice.
  - The run with long reads asks the long reads at 3,000 runs of unread k-mers and no more
    (`Config.max_points`), and the run script has no option for it: 1,377 of NA19240's 4,377 were
    never asked.
  - The mitochondrial sequence is known by name only (next item), and NA19240's issue list has one
    row on it whose end lies before its start (cp002419, a low-confidence `MISSING_SEQUENCE` from
    0 to -40); the review reports one in HG01943's as well.
  - Nothing stops a run whose missing-sequence step reached its cap of reads, or whose reads are
    another person's (`checks_after_the_scored_run.py` looks from outside).
  - A daughter's X is left out of the phase audit and counted as assessed (`copyproof.hapmers`);
    both samples of the Verkko audit are daughters.
  - A collapse that both haplotypes share is filed as uneven depth (`copyproof.cn`): 20 of the 47
    true collapses missed on `hprc_year2`.
  - Smaller: a missing haplotype whose alleles are all in neither parent's reads and are read
    below one copy carries no label; "4 more copies" is the cap of the window counts and means at
    least 4; the declared copy check can go below zero copies (not seen on NA19240); fewer than 10
    sorted long reads at a place is "cannot say" even when all hold the allele (128 placements of
    NA19240); a missing allele's interval can miss the changed base by one; a missing haplotype
    takes weak one-sided clusters as alleles and is high-confidence from five; a copy-number
    segment can run through sequence that cannot be assessed.
- **The package knows mitochondrial and EBV sequence by the sequence's name, and release 2 names
  its mitochondrial sequence by an accession.** So the package calls a high-confidence `COLLAPSE`
  over the whole of it, in both rehearsal samples (a sequence of 16,570 and of 16,567 bases), and
  on HG01943 a missing haplotype as well. Both sequences are the mitochondrial genome: 0.938 and
  0.924 of their 31-mers are in the mitochondrial sequence of GRCh38
  (`rehearsal/mitochondrial_sequence.tsv`). A cell holds many copies of that genome, and the calls
  are no error of the release. The list leaves out every place on a sequence of 16 to 17 kb and
  says why (`rehearsal/*.not_supported_by_its_reads.tsv`, column `listed`). The rule by name
  (`copyproof.calls.EPISOME`) is not changed during the pilot.
- **A join across a long run of N is called `UNSUPPORTED_JOIN` at high confidence, though no long
  read could span it.** Found on 2026-12-21, when the long reads at each join were drawn. Of
  NA19240's 7 such joins, 2 are across 100 N and 5 across 15,164 to 43,792 N
  (`rehearsal/NA19240.not_supported_by_its_reads.tsv`). A HiFi read is shorter than those runs, so
  that no read links their two sides says nothing against the join. The list does not list a join
  that no HiFi read spans, and keeps it in its table with the reason. Whether the call should
  depend on the length of the run is for the long-read audit, after the pilot.
- **`scripts/fetch_manifest.sh` ends with an error when the server lists a file with a size of
  zero.** Two CRAM indexes of the NYGC set are listed so (HG00619, HG00620). The pilot fetches no
  index.
- **The run with long reads calls a place carried when two long reads hold its k-mers, however
  many lie there** (`copyproof.joins.audit_points`). Found on 2026-12-21, when the long reads at
  every place asked were counted. On HG00733 about half of the long reads hold the release's
  sequence at most carried places, and at 91 places of its 5,019 a quarter or fewer hold it while
  over three quarters hold one other version: wrong bases in all but that rule
  (`reads_at_every_place_asked.py` sets them apart, beside the list). A rule by the share of the
  reads is for the long-read audit, after the pilot.
- **The label `part_of_cells` and the long reads' three-quarter line.** The declared comparison
  counts a labelled allele that nearly all long reads hold against the label. On HG02818 the long
  reads hold a labelled allele at about six in ten on average, and by chance alone some places
  come out over three quarters: six of its eight such alleles, with the release's sequence in 3 to
  12 of its long reads. The comparison stands as declared; what the line should be is for the
  decision on the label, after the pilot.
- **A fetch that goes by size cannot see a server's error text inside a file.** On 2026-12-22 two
  of NA19036's files from the HGSVC3 collection came out, twice each, with the published size and
  another MD5: the server had written 199 bytes of its own error message
  (`ConnectionClosedException`, "Premature end of Content-Length delimited message body") into the
  body in place of the file's bytes, and `scripts/fetch_manifest.sh` went on from its byte count.
  The driver's check stage caught it by the published MD5. A file without a published MD5 is not
  guarded so: those of the first three samples were compared with the MD5 that the server gives
  for them. A check of what a request returned belongs in the fetch script, after the pilot.
- **The package keeps most missed surplus copies as anomalies of depth, and the lists do not name
  the immunoglobulin loci.** Found on 2026-12-22, when the comparison of the surplus copies did not
  hold on any named sample (`discordances_by_the_reads.py`). Of the 76 assessable discordances
  of that kind that the package missed on the three samples, the package holds a segment of
  its own at 69, at 62 of them of the kinds `DEPTH` and `IRREGULAR`, which it keeps as anomalies
  of depth and makes no issue of, and the sample's short reads hold the other assemblies' number
  of copies, or fewer, at 59 of the 76: the reads' deficit is seen and not made an issue. The
  record of 2026-11-14 saw the same at 10 of NA19240's 12. And 34 of NA19036's 39 missed
  ones lie in the three immunoglobulin loci, where a B-cell line's DNA differs from the person's
  by the cells' own rearrangements. Whether a deficit of that kind is to be called, and a column
  that names those loci (and the T-cell receptor loci for a sample that is no B-cell line), are for
  the package and the list, after the pilot.
- **The rows for missing alleles are to be made anew.** A review of the method on 2026-12-22 showed
  what the faults named above (an issue at every place of a finding; an allele's interval that
  misses its base by one) do to the lists of part 1, and found a third
  (`missing_alleles_by_their_places.py`; the record of part 1, "Known faults of the lists"). The
  1,522 listed rows are 959 alleles; at 648 rows more long reads hold the release's sequence than
  the allele; at 222 of 584 exchanged bases the row lies on the base beside the base; and 240
  alleles are held by long reads at one place only, where the long reads are split between the
  allele and the release's sequence, 114 of them on NA19036, which has no parents and so no label
  for a change in part of the cells (at 77 of the 114 nearly all long reads at the place hold the
  allele, where an error of the release with a few stray reads fits as well; at 37 about half
  do). What is to be made: an allele a row, with every place it is
  named at and the long reads there; its position from the table of corrections; the alleles with
  that pattern in a table of their own and out of the corrections; the alleles that are listed
  only where a minority of the long reads hold them beside the list. The first lists stay beside
  the new ones. Not done in part 1's record.
  **Done on 2026-12-24** (`an_allele_a_row.py`; the record of part 1, "The rows for missing
  alleles, an allele a row"): 708 of the 959 alleles are in the new lists, 240 in a table of their
  own and 11 no longer listed; for 690 of the 708 the position is the one the sheet wrote. What
  stays for a later version of the package: that the package itself names an allele once and at
  its base. Not looked at: the 573 listed alleles that long reads hold at two places or more, of
  which the pattern says nothing.
- **The package's sentence at a wrong base of the run with long reads says "in no long read" of a
  rule that lets one long read hold the release's k-mers** (`copyproof.joins.audit_points`; the
  engine keeps a k-mer met once as absent). It stands on 1,754 of the 1,822 listed wrong bases of
  part 1, and at 783 a long read holds the release's sequence by the sheets. The list now says
  the sheets' count beside it; the sentence itself is the package's, for a later version.
- **Where the row of a missing allele comes from** (`copyproof.missing`, `classify_reads` with
  `_left_cut` and `_right_cut`): the gap between the two flanks of a read, from the read's first
  and last missing k-mer, and then the median over the reads of a cluster. With every k-mer over
  an exchanged base among the missing ones the row is the base. Where the k-mer at one end is not
  among them, the row lies one base after the base. Why it lies one base before the base at
  other rows was not found. For a later version of the package.
- **The lists hold the calls of two of HPRC's seven runs, by overlap with the row.** The count
  against all seven is beside the lists (`hprcs_call_sets.py`). Whether the list's own two columns
  should hold all runs, and by which rule, is for the remaking of the lists. The lists with an
  allele a row, of 2026-12-24, keep the two columns and the list's own rule, read at the new
  position; the count against all seven is beside them as before, and the question stays open.

## Not in scope

The full scan; any change to a threshold or a call; the three changes to the long-read audit; the
two items under "To correct" in the README; the landing page and the README of the repository
root.
