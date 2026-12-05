# copyproof outputs

`copyproof run --out DIR ...` writes the files below. Coordinates are 0-based and half-open, on the
sequences of the release itself (not on a reference). A flagged locus is an *issue*: a hypothesis
with evidence, to be adjudicated.

## Issues

**`issues.tsv`**: one row per issue.

| Column | Meaning |
|---|---|
| `id` | `cp000001`, ... in order of position |
| `contig`, `start`, `end` | the locus |
| `class` | see the table of classes below |
| `role` | `locus`: the evidence points here. `partner`: copy number is off here only for k-mers shared with another haplotype or copy, so the change is on that other copy. `unresolved`: this sequence has too few k-mers of its own to tell |
| `confidence` | `high` or `low` (per class; see below) |
| `score` | class-specific strength: log-likelihood ratio in nats (S1, S3), reads (S2), unsupported k-mers (false joins), clipped reads (S4) |
| `channel` | S1 copy number, S2 missing k-mers, S3 parental hapmers, S4 long-read join audit |
| `summary` | one sentence a curator can read |
| `evidence` | `key=value` pairs with the numbers behind the call |
| `label` | empty, or `part_of_cells`: a `MISSING_ALLELE` in neither parent's reads that is read below one copy (from 0.1.1; see "The label `part_of_cells`" below). A label does not change the call. The other columns are those of the same issue without it, except that text is added at the end of `summary` and `evidence` |

**`issues.bed`**: the same loci as BED9 coloured by class. Columns 1–4 are contig, start, end and
class, so the file can be given as it is to scorers that read a label in column 4. It has no
column for `label`: a labelled issue is listed under its class like any other.

| Class | Channel | What the evidence says | `low` confidence when |
|---|---|---|---|
| `COLLAPSE` | S1 | the reads hold more copies of this sequence than the release: a collapsed duplicate, or the other haplotype's copy is missing | a single depth factor explains the segment as well as a whole extra copy does (the issue then names what supports it, `support=`), or the segment has fewer than 5 assessed windows (`low_because=short`) |
| `EXPANSION` | S1 | the release holds one more copy than the reads support: a false duplication | as above (one copy fewer and half the depth cannot be told apart when only one k-mer class is present) |
| `UNSUPPORTED` | S1 | sequence the release holds once has no read support | as above |
| `BASE_ERROR` | S1 + S2, S1 + S4 | a run of up to k assembly k-mers without read support inside normally covered sequence, where the short reads carry another allele, or where long reads run through without carrying those k-mers: a wrong base or small error. A deletion or duplication of a few kb can come out under this name, when alignments run through it with the difference as one long insertion or deletion (2 of 36 planted deletion joins, 2 of 39 planted duplication junctions) | fewer than 6 tracked k-mers, or fewer than 3 long reads running through |
| `MISSING_JUNCTION` | S2 | reads join this position to a distant one; no sequence in the release holds that junction | fewer than 6 reads or 5 tracked k-mers |
| `MISSING_HAPLOTYPE` | S2 | three or more alleles carried by the reads, less than 10 kb apart, are absent: one haplotype of the stretch is not represented | fewer than 5 alleles |
| `MISSING_ALLELE` | S2 | reads carry one allele here that no sequence in the release holds. Where the parents' reads are given and hold none of its k-mers, the summary says so, and the issue is not by itself an error of the release (see "A missing allele in neither parent's reads" below). Where its read count is also below one copy, it carries the label `part_of_cells` | fewer than 6 reads or 5 tracked k-mers |
| `MISSING_SEQUENCE` | S2 | reads run from here into sequence found nowhere in the release (reported with at least 6 reads and 5 tracked k-mers, or when its k-mers are in neither parent's reads; weaker ones stay in `missing_clusters.tsv`) | always |
| `PHASE_SWITCH` | S3 | a stretch carries the other parent's hapmers than the rest of its sequence, where both parents' reads cover it at their usual depth | fewer than 10 hapmer sites |
| `MISPLACED_PIECE` | S3 | a whole gap-delimited scaffold piece carries the other parent's hapmers | never |
| `UNSUPPORTED_JOIN` | S4 | no long read links the two sides of a run of N | unless another issue lies within 20 kb (a misplaced piece, a copy too many or too few, a missing junction): an unlinked scaffold gap alone is ordinary |
| `FALSE_JOIN` | S1 + S4 | a run of assembly k-mers that neither short nor long reads hold, and that no long read runs through (needs `--long-read-bam`). Where too few long reads keep their sequence at the run, which is the usual case at a false join, the alignments decide: none runs through and at least 3 are clipped there. Secondary records are counted, so the alignment file must hold them | by content: fewer than 3 long reads clipped there and fewer than 10 over it; by alignment: fewer than 5 clipped |

Evidence keys of copy-number issues: `delta` (copies in the reads minus copies in the release),
`copies_by_multiplicity` (copies the reads give to k-mers the release holds 1, 2, ... times),
`own_specific` (the same for k-mers found only in this sequence's group), `fit_cn` and `fit_depth`
(the worst z-score of a k-mer class under the whole-copy and the depth-factor reading),
`other_copies` (where else the segment's k-mers occur: sequence:start-end:shared k-mers),
`unique_at_copies` (one-copy k-mers at those copies, and the copies the reads give them) with
`copies_llr` (their log-likelihood for full depth over the segment's depth ratio), and, for
low-confidence issues, `low_because` (`depth_factor_fits`, then with `support` = `own_kmers`,
`other_channel`, `long_and_deep` or `unlinked_join`; or `short`). One event
shows at every copy of its sequence: a false duplication gives an issue on the extra copy, on the
copy it repeats, and a `partner` on the other haplotype; `other_copies` ties them together.

Evidence keys of missing-sequence issues (S2): `reads` (reads that agree on the place),
`tracked_kmers` (tracked read k-mers that the release lacks), `median_count` (their median count
in the sample's reads; `summary.json` gives the depth of one copy), `in_parent1` and `in_parent2`
(with both parents' reads: the share of those k-mers found in the reads of the first and of the
second `--parent`, where a k-mer is found from its second sighting), `mate` (the other end of a
junction), `also_anchors` (other sequences on which the same reads anchor), `twin_of` (the
placement of the same event that has the role `locus`) and, last, for a missing allele in neither
parent's reads, `depth_per_copy` (the depth of one copy that `median_count` is held against for
the label). For a `MISSING_HAPLOTYPE`, `alleles` is
the number of alleles it joins; `reads` and `tracked_kmers` are sums over them, `median_count`
their median, and `in_parent1` and `in_parent2` means.

**A missing allele in neither parent's reads.** A `MISSING_ALLELE` none of whose tracked k-mers
is in either parent's reads (`in_parent1=0.0;in_parent2=0.0`) says so in its summary, and that
this is not by itself an error of the release. The class, role, confidence and score are those
of any other missing allele, and the issue is counted with the others in `summary.json`. A card
prints the first 147 characters of a summary. Unless the allele differs in length by more than
30 bases, which adds a note, that is this sentence up to "an error of the release". From 0.1.1
the summary and the evidence of such an allele go on after that, with what the label below needs.

An allele that the child inherited and the release lacks is found in a parent's reads: of 4,677
strong placements made by errors planted in two genomes, all are, with parents read at 108 to
141 Gb
([`experiments/2026-11-14_missing_alleles_by_parent`](../experiments/2026-11-14_missing_alleles_by_parent/README.md),
`planted_control.tsv`, `read_sets.tsv`). An allele in neither parent's reads is therefore not
inherited sequence that went unread. On the HPRC releases of HG01943 and NA19240, 32% and 52% of
the strong missing-allele placements are of this kind, at a median of 0.56 and 0.59 of one
copy's depth (`clusters_by_parent.tsv`). That record counts a placement as in neither parent's
reads when under half of its k-mers are in each; 545 of 545 and 911 of 922 of them have none in
either, which is what the sentence asks for. The long reads those two releases were built from
sort the 736 events
([`experiments/2026-11-14_missing_alleles_long_reads`](../experiments/2026-11-14_missing_alleles_long_reads/README.md),
`long_reads_events.tsv`):

| Long reads at the event | Events | Reading |
|---|---|---|
| a part of them hold the allele, beside the release's sequence | 716 | as a change in part of the cells gives; by its own reads the release is not in error |
| nearly all hold the allele | 2 | what an error of the assembly gives |
| none holds the allele | 3 | the allele is in the short reads only |
| too few reads to say | 15 | |

The release's own long reads therefore tell the cases apart. Without them, such an issue says
that the sample's short reads hold an allele that the release does not, and no more.

**The label `part_of_cells`** (from 0.1.1). A missing allele in neither parent's reads gets this
label when its read count is also below the depth of one copy: `median_count` is less than
`depth_per_copy`, the number that `summary.json` gives. Both numbers are in the evidence, so the
rule can be checked from the row alone:

    reads=9;tracked_kmers=7;median_count=8;in_parent1=0.0;in_parent2=0.0;depth_per_copy=13.638

- The label is the last column of `issues.tsv`. It is not a class and not a role. The issue keeps
  its class, role, confidence, score and channel. It stays in `issues.bed`, and it is counted in
  `issues` and in `issues_by_class` of `summary.json` like any other. `summary.json` counts the
  labelled issues once more under `part_of_cells`, so that a count can be made with them or
  without.
- The summary of every missing allele in neither parent's reads ends with its read count, the
  depth of one copy, and what followed: "labelled part_of_cells on the parents' reads and the
  read count alone", or "not labelled as such a change" when the count is not below one copy.
  The label's name stands only in the text of a labelled issue, so a search of the file for it
  finds those and no other. Nothing before the added text is changed.
- Without both parents' reads the rule cannot apply. No issue is labelled, no text is added, and
  `part_of_cells` in `summary.json` says why.
- Long reads are not used for the label, also when `--long-read-bam` is given.
- Only an allele that is an issue of its own is labelled. Three or more alleles less than 10 kb
  apart are one `MISSING_HAPLOTYPE`, which never carries the label.

What the label marks in finished runs
([`experiments/2026-12-04_part_of_cells_label`](../experiments/2026-12-04_part_of_cells_label/README.md)):

- On the HPRC releases of HG01943 and NA19240 it marks 712 of the 736 events of the table above
  (`events_by_long_reads.tsv`). Of the 24 it leaves out, 6 have a k-mer in a parent's reads, 8
  are read at one copy or more and 10 lie inside a missing haplotype.
- Of the 712, the long reads hold the allele beside the release's sequence at 694. At 2 nearly
  all hold it, at 2 none does, and 14 have too few reads. So at 4 of the 698 labelled events
  that the long reads can sort, they speak against the label.
- No placement in a parent's reads is labelled, and none of the 4,677 strong placements made by
  planted errors (`labelled_placements.tsv`, `planted_control.tsv`).
- Of the high-confidence `MISSING_ALLELE` issues, 535 of 1,085 on HG01943 and 884 of 1,258 on
  NA19240 carry the label; on HG002's `hprc_year2`, 60 of 734 (`issues_with_and_without.tsv`).

The rule was made on these three people, so these counts are not a test of it. A labelled issue
says this much: the sample's short reads hold an allele that neither parent's reads hold, at
less than one copy, as a change in part of the cells gives. It is the release's own long reads
that show whether it is one.

## What could not be assessed

- **`cannot_assess.bed`**: runs of windows where the copy-number channel makes no statement: too
  few usable k-mers, more than half of the k-mers above the multiplicity cap (satellites and other
  high-copy repeats), extreme GC, or mostly N. Its size is reported in `summary.json`.
- **`depth_anomalies.tsv`**: segments whose depth departs from the release without fitting a whole
  copy: `DEPTH` (every k-mer class scaled by one factor: uneven sequencing depth) and
  `IRREGULAR` (no simple pattern). A change carried by a fraction of the cells has no class of
  its own and is expected to land here. These are not issues. They are worth a look when the
  reads and the assembly come from different DNA, or when the sample is a cell line.
- In `hapmer_sequences.tsv`, sequences with fewer than 20 hapmer sites are `not_assessable`, never
  "consistent".

## Per-channel tables

| File | Content |
|---|---|
| `cn_segments.tsv` | every copy-number segment with its kind (`CN`, `CN_OR_DEPTH`, `ABSENT`, `DEPTH`, `IRREGULAR`), best whole-copy change `delta`, best depth `factor`, copies implied by the reads per k-mer multiplicity (`classes`, as `multiplicity:copies`), the same for k-mers found only in this sequence's own group (`own_classes`), the other copies of the segment (`copies`), the one-copy k-mers at those copies (`copy_unique`, `copy_llr`) and whether they changed the kind (`resolved`) |
| `copies.hits.tsv`, `copies.regions.bed` | where the tracked k-mers of each candidate segment occur in the release (query = row of the segment table) |
| `unsupported_clusters.tsv` | every run of tracked assembly k-mers with no read support, with the support of its flanks and how many of its k-mers occur once in the release. A run is an issue (`BASE_ERROR`) only when the reads carry another allele there; a false join looks the same but so do about a thousand correct stretches of a truth genome that short reads do not cover |
| `missing_clusters.tsv` | clusters of solid read k-mers absent from the release: kind, locus, reads, tracked k-mers, median count, share found in each parent |
| `missing/` | the recruited reads (`missing.reads.fa`) and where their k-mers anchor (`missing.anchors.tsv`) |
| `hapmer_sequences.tsv`, `hapmer_pieces.tsv`, `hapmer_switches.tsv` | hapmer sites per sequence (with `windows_unreadable`: windows set aside because a parent's reads do not cover them at their usual depth), per gap-delimited piece, and the switch segments |
| `joins.tsv` | with `--long-read-bam`: per run of N, reads that link it, reads near it on each side, clips, verdict |
| `unsupported_points.tsv` | with `--long-read-bam`: per unsupported run with normally covered flanks (`run...`) and per copy-number loss on a haplotype's own k-mers (`cn...`): long reads that run through, long reads clipped there, the verdict by alignment (`spanned`, `broken`, `unclear`), the unread assembly k-mers, how many of them at least two long reads hold, and the verdict by content (`long_read_kmers`: `carried`, `not_carried`, `unclear`) |
| `cards/` | per issue, `ID.json` (the numbers) and `ID.png` (copies implied by the reads along the locus, hapmer sites, and where reads and release disagree in sequence) |

## Summary and provenance

- **`summary.json`**: depth per copy and the fitted noise model, assessable fraction, k-mer support
  of the assembly (with the consensus QV it implies), completeness of the read k-mers, counts of
  segments and issues by class, missing k-mers by copy class and by parent, timings. From 0.1.1
  also `part_of_cells`: whether the rule for the label could apply (`applied`, and `why` when
  not), the `MISSING_ALLELE` issues (`missing_alleles`), those with no k-mer in either parent's
  reads (`in_neither_parents_reads`), how many of them are read below one copy and how many at
  one copy or more (`of_them_below_one_copy`, `of_them_at_one_copy_or_more`), and the labelled
  issues (`labelled`; by class, role and confidence in `labelled_by_class`).
- **`run.json`**: inputs with a checksum of their first megabyte, engine version, every parameter.
- **`model.json`**: depth per copy, the GC curve, extra-Poisson noise per k-mer multiplicity and the
  relative wander of depth.

## Engine files

`scan.track.bin` (one record per tracked k-mer position: gap to the previous position, multiplicity
per assembly group, count per read set), `scan.contigs.tsv`, `scan.gaps.bed`, `scan.gc100.u8`,
`scan.acgt100.u8`, `scan.novel.bin` (read k-mers absent from the release), `scan.spectrum.tsv`,
`scan.scan.json`, and `reads.*.cpkdb` (k-mer databases, reusable for any assembly of the same
sample). `copyproof.track.Scan` reads them.
