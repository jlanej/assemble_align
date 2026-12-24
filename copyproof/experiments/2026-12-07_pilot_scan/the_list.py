#!/usr/bin/env python3
"""Per release: the places that the reads it was built from do not support.

  the_list.py SAMPLE SAMPLE_DIR OUT_DIR [--qc QC_DIR] [--annot ANNOTATION_DIR] [--witness TABLE] [--long-run FOLDER]
              [--evidence TABLE] [--downloads downloads_as_run.tsv]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), and changed the
same day on a review of the method that the maintainer asked for. It makes no call: it lists
outputs that were declared, in the form the pilot is to give them. Where it goes its own way it
says so below, and every row that it leaves out stays in the table with `listed` = no and the
reason. The declared tables are counted as declared, by `tables.py`.

A place is listed when

  - it is a high-confidence issue of the scored run (short reads alone) and the release's own long
    reads show it as well, by the check of section 4.1 (`adjudication/verdicts.tsv`); or
  - only the run with long reads has it, at high confidence: bases that neither the short nor the
    long reads hold, or a place where its bases are in no read and no long read runs through.
    These are made with the long reads and cannot be checked by them; the column `found_by` keeps
    the two apart.

Every finding once, where its own reads point.

  Wrong bases. The run with long reads holds the scored run's issues too, and where its own audit
  finds the same wrong bases it adds them a second time, from the same start and over a stretch 30
  bases longer. Where such a row overlaps a high-confidence issue of the same class in the scored
  run, `scored_run_issue_there` names that issue, and where that issue is listed the row is not.

  Missing alleles. An allele is named at two places when two haplotypes could hold it (`role`
  locus and twin; the locus is simply the first haplotype), and the declared check answers for the
  allele as a whole. The list goes by the place: an allele is listed where the long reads at that
  very place hold it, a minority, about half or nearly all of them
  (`adjudication/placements.tsv`). `the_long_reads_here` says which. Where nearly all hold the
  allele, the release's sequence at that place is not what its reads hold; where about half do,
  the reads hold two versions there and the release one; where a minority do, most reads hold the
  release's sequence. The counts give the three apart.

  Copies. A copy-number issue is written at every copy of its sequence that the run could tell
  apart: at the `locus`, the copy whose own k-mers lack reads, at each `partner`, a copy whose own
  k-mers are read, and as `unresolved` where the run could not tell. All of them say "a copy more
  in the release", and most rows are partners: copies that the reads do hold. The list joins the
  rows of one event (a row names the stretches of the other copies in its numbers) and lists the
  event once: at each locus that the long reads show, or, where no locus is shown, at one row,
  with words that say that the copy the reads lack is this one or another of those named
  (`other_copies_named`, `other_rows_of_the_event`). An event can have two loci, where the reads
  of one copy are spread over two copies of the release and each copy's own k-mers are read
  thinly: both are listed, as one event, and the words say that it is one of the two.

A change that part of the cells carry is no error of the release: an allele labelled
`part_of_cells` is written to the table with `a_change_in_part_of_the_cells` = yes, is counted
beside the list and is not in the BED file. The label goes by the short reads' count alone. Where
long reads at the place hold a labelled allele and not one of them holds the release's sequence,
the release's own long reads do not bear the release out there, whatever share of the cells
carries the allele: the place is listed as any other allele that the release lacks, with words
that say both (2 places of HG02818, the second pilot sample, on which this was seen on 2026-12-22
after its results; 1 of NA19240 and none of HG00733 or HG01943). That nearly all long reads hold
the allele is not enough: on HG02818 the long reads hold a labelled allele at about six in ten on
average, and by chance alone some places come out over three quarters with the release's
sequence still in 3 to 12 of its long reads (6 places there, 1 of NA19240). Those stay beside
the list.

The mitochondrial genome. A cell holds many copies of it, so more reads than one copy is what is
expected on it and on its copies in the nuclear sequence, whose k-mers the same reads hold. The
package knows such sequence by its name, and release 2 names it by an accession. No place on a
sequence of 16 to 17 kb is listed, and no copy-number event that has a row there or names such a
sequence among its copies (`mitochondrial.py` checks which sequence it is).

Joins. Where a join's bases are in no read and no long read runs through, the package calls a
false join. Its audit needs 500 bases on both sides of the place and does not look whether they
are there: within 500 bases of the end of a sequence, or of a run of N, it cannot tell a join from
the end, and the list says so in plain words instead of "a join". A join that no HiFi read spans
(`UNSUPPORTED_JOIN`) is not listed: every one is across a run of N, the long ones cannot be
spanned by a HiFi read whatever the truth is, and HiFi reads alone do not say that a join is
wrong. That the package calls no false join in a release does not say that the release has none.

Where a place lies. `bases_of_its_sequence` is the length of the sequence a place lies on,
`size_of_its_sequence` its class, `bases_to_the_end_of_its_sequence` the way to the nearer end,
and `the_whole_of_its_sequence` says where a place is nine tenths of its sequence or more. With
--annot, the folder of HPRC's annotation of the release, `where` says whether the place lies in
rDNA, in a satellite, between the satellites of a centromere or in a segmental duplication.
Places under 10 kb apart are one `group`: a count of places in satellite sequence is a count of
few groups.

Telomere repeats are in neither file of that annotation, so a wrong base in the repeats at the end
of a chromosome came out as lying in none of these: 64 of the 336 such places of HG00733, the
first pilot sample, on which this was seen (2026-12-21, after its results). `where` now names
them from the release's own sequence: a place of the run with long reads whose stretch, as that
run cut it out (`joins/points.regions.fa`), is TTAGGG or CCCTAA for a third or more, and for which
the annotation names nothing or was not given, lies in "telomere repeats".

A row is an issue of the package, and two rows can lie at one stretch of the release: a wrong base
and the allele that the reads hold in its place. The counts therefore give, beside the places,
the findings (`events`: an allele at two places is one, and so is a missing haplotype at its locus
and at a twin), the stretches that the places make when overlapping places are joined
(`stretches`) and the groups, for every kind and for the list in all.

The run with long reads asks the long reads at the 3,000 strongest runs of unread k-mers. Where a
release has more, `long_run_every_place.py` asks at all of them in a second pass, and with
`--long-run long_every_place` the list takes the places of the run with long reads from it. The
column `the_run_with_long_reads` names the folder that was read.

The parents' reads. With --witness, the table of `parents_as_a_witness.py`, a wrong base or a false
join also says what the parents' reads hold of the release's k-mers there
(`the_parents_reads_there`). Where a parent's reads hold them, the sequence is in the family, and
the place deserves a second look though the sample's own reads of both kinds lack it; where
neither parent's reads hold them, that confirms little, since short reads may fail there in all
three. The counts give the three apart, and no place is left out or brought in by it. For a sample
whose scored run carries other assemblies of the same person (the named samples' two HGSVC3
assemblies), the table has their k-mers too, and `the_other_assemblies_there` says whether they
hold the release's k-mers at the place: assemblies from other reads, which is the strongest of the
three witnesses where there is one.

The long reads at a wrong base. `what_was_found` is the package's own sentence. For a wrong base of
the run with long reads it says that the release's k-mers are "in no short read and in no long
read". The second half is the package's rule and not a count of reads: its engine keeps a k-mer
that it met in one long read as absent, so the sentence stands where one long read holds the
release's sequence, and a place counts as not held where up to a fifth of its k-mers are in two
long reads or more. A review of the method found this on 2026-12-22, after the results of the five
samples of part 1: the sentence is on every such row, and at about four in ten of them a long read
holds the release's sequence. With --evidence, the table that `evidence_sheet.py` writes from the
long reads at each listed place, `the_long_reads_here` says for a wrong base what the sheet
counted: the long reads over the place, those that hold something else than the release's sequence
and those that hold the release's sequence. The sheets are drawn from the list, so the list is made
first without this and once more with it (`after_a_sample.py`, step `counted`); nothing else of
the list changes by it. The package's sentence is left as the package wrote it.

It needs only what a cleaned sample keeps: the two issue lists, the tables of the long-read check
and the cards. With --qc, the folder of HPRC's own Flagger and NucFlag calls of the release, each
place gets the calls that overlap it (any label but NNN, as in the held-out record). That folder is
given only when the sample's scored run is done (section 5). In the pilot it holds the two files
that HPRC's index of release 2 names for a sample: the conservative track of Flagger v1.2.0 and
NucFlag v0.3.3, both run on the HiFi reads. HPRC's bucket holds five more runs of the two tools;
`hprcs_call_sets.py` sets the listed places beside all seven, and by a wider rule than overlap
with the row, which misses a call of one base where a row lies beside its base.

Writes OUT_DIR/SAMPLE.not_supported_by_its_reads.tsv, .bed, SAMPLE.counts.tsv and SAMPLE.where.tsv.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SHOWS = "the long reads show it"
BY_SHORT = "short reads, and the release's own long reads show it as well"
BY_BOTH = "short and long reads together, in the run with long reads"
IN_ALL = "the list in all"
ONLY_WITH_LONG_READS = ["FALSE_JOIN", "UNSUPPORTED_JOIN", "BASE_ERROR"]
COPIES = ["EXPANSION", "COLLAPSE"]
PLAIN = {"BASE_ERROR": "bases in the release that its reads do not hold",
         "EXPANSION": "a copy more in the release than its reads hold",
         "COLLAPSE": "a copy fewer in the release than its reads hold",
         "UNSUPPORTED": "sequence in the release that its reads do not hold",
         "MISSING_ALLELE": "an allele in the reads that the release lacks",
         "MISSING_HAPLOTYPE": "a stretch of one haplotype in the reads that the release lacks",
         "MISSING_JUNCTION": "a junction in the reads that the release lacks",
         "MISPLACED_PIECE": "a piece that carries the other parent's sequence",
         "FALSE_JOIN": "a join in the release that its reads do not make",
         "UNSUPPORTED_JOIN": "a join in the release that no long read spans"}
THIS_COPY = {"EXPANSION": ": this copy, by its own k-mers", "COLLAPSE": ": of this stretch, by its own k-mers"}
ONE_OF_THE_LOCI = {"EXPANSION": ": this copy or another locus of the event, by their own k-mers",
                   "COLLAPSE": ": of this stretch or of another locus of the event, by their own k-mers"}
SOME_COPY = {"EXPANSION": ": this copy or another of those named", "COLLAPSE": ": of this stretch or of another of those named"}
AT_AN_END = "bases that its reads do not hold, within 500 bases of the end of a sequence or of a run of N: called a false join, which cannot be told there"
LABELLED_BUT_HELD = ("an allele in the reads that the release lacks; the package labels it as carried by part of the cells, "
                     "but at the place long reads hold it and none holds the release's sequence")
NONE_FOR_THE_RELEASE = " and 0 the release's sequence"  # how `the_long_reads_here` ends where no long read holds the release's sequence
PLACE = ["contig", "start", "end", "class"]
HOLD_IT = ("a minority do", "about half do", "nearly all do")  # the groups of the long-read record in which long reads hold the allele
MITOCHONDRIAL = (16_000, 17_000)  # bases of a sequence that is taken for the mitochondrial genome
OF_MANY_COPIES = "no: on a sequence of mitochondrial length, of which a cell holds many copies"
A_COPY_OF_IT = "no: a nuclear copy of the mitochondrial sequence, whose k-mers the many reads of that sequence hold as well"
THE_SAME_PLACE = "no: the scored run has this place, and it is listed there"
ANOTHER_ROW = "no: a row of an event that is listed at another of its rows"
NOT_BY_HIFI_ALONE = "no: a join across a run of N that no HiFi read spans; HiFi reads alone do not say that it is wrong"
NO_BASES = "no: the row's end lies at or before its start"
NOT_HERE = {"no long read holds the allele": "no: at this place no long read holds the allele", "too few reads to say": "no: too few long reads at this place to say"}
WHOLE = 0.9  # a place of this share of its sequence is the whole of it
NEAR = 500  # the join audit needs this many bases on both sides of a place (copyproof.joins.audit_points)
GROUP = 10_000  # places nearer to each other than this are one group
SIZES = ((10_000_000, "10 Mb or more"), (1_000_000, "1 Mb to 10 Mb"), (0, "under 1 Mb"))
NOT_LOOKED = "not looked at"
TELOMERE_REPEATS, A_THIRD = "telomere repeats", 1 / 3  # a stretch of which this share or more is the telomere's repeat
COMPARED_AT_POSITIONS = "the positions that differ"  # evidence_sheet.py: where the reads of a sheet were compared with the release
COLUMNS = ["sample", "haplotype", "contig", "start", "end", "bases", "bases_of_its_sequence", "size_of_its_sequence", "the_whole_of_its_sequence",
           "bases_to_the_end_of_its_sequence", "where", "group", "in_plain_words", "class", "role", "event", "allele", "other_copies_named",
           "other_rows_of_the_event", "a_change_in_part_of_the_cells", "listed", "found_by", "what_was_found", "short_read_numbers",
           "what_the_long_reads_hold", "the_long_reads_here", "the_parents_reads_there", "the_other_assemblies_there", "scored_run_issue_there", "hprc_flagger_calls_there", "hprc_nucflag_calls_there", "run",
           "the_run_with_long_reads", "id", "score", "card", "long_read_alignment", "place_for_a_genome_browser"]


def read_bed(path: Path) -> pd.DataFrame:
    rows = []
    for line in open(path):
        if line.startswith(("track", "#", "browser")) or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        rows.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
    return pd.DataFrame(rows, columns=["contig", "start", "end", "label"])


def calls_there(qc: Path, tool: str) -> dict[str, pd.DataFrame]:
    beds = [read_bed(f) for f in sorted(qc.glob("*.bed")) if tool in f.name.lower()]
    if not beds:
        raise SystemExit(f"no {tool} calls in {qc}")
    calls = pd.concat(beds, ignore_index=True)
    return {c: g for c, g in calls[calls["label"] != "NNN"].groupby("contig")}


def labels_there(calls: dict[str, pd.DataFrame], contig: str, start: int, end: int) -> set[str]:
    c = calls.get(contig)
    return set() if c is None else set(c.loc[(c["start"] < end) & (c["end"] > start), "label"])


def labels_at(calls: dict[str, pd.DataFrame], contig: str, start: int, end: int) -> str:
    return ",".join(sorted(labels_there(calls, contig, start, end)))


def where_it_lies(annot: Path | None, t: pd.DataFrame) -> list[str]:
    """Per place, what HPRC's annotation of the release says of it: rDNA, a satellite, the sequence between the
    satellites of a centromere, or a segmental duplication; the first of these that holds."""
    if annot is None:
        return [NOT_LOOKED] * len(t)
    sat, dup = calls_there(annot, "censat"), calls_there(annot, "segdup")
    out = []
    for contig, start, end in zip(t["contig"], t["start"], t["end"]):
        kinds = {x.split("(")[0] for x in labels_there(sat, contig, start, end)} - {"GAP"}  # a label's family: hor(S1C1/5/19H1L) is hor
        if "rDNA" in kinds:
            out.append("rDNA")
        elif kinds - {"ct"}:
            out.append("satellite: " + ", ".join(sorted(kinds - {"ct"})))
        elif kinds:
            out.append("between the satellites of a centromere")
        else:
            out.append("segmental duplication" if labels_there(dup, contig, start, end) else "none of these")
    return out


def telomere_share(seq: str) -> float:
    """The share of a stretch that is the telomere's repeat: TTAGGG, or CCCTAA on the other strand."""
    seq = seq.upper()
    return 6 * (seq.count("TTAGGG") + seq.count("CCCTAA")) / len(seq) if seq else 0.0


def stretches_asked(w: Path, long_run: str) -> dict[tuple[str, int], str]:
    """The release's sequence at every place that a run with long reads asked the long reads about, by sequence and
    start: the stretches that the run cut out for its audit. Empty where the run kept none."""
    bed, fa = w / long_run / "joins" / "points.regions.bed", w / long_run / "joins" / "points.regions.fa"
    if not (bed.is_file() and fa.is_file()):
        return {}
    at = {}
    for line in open(bed):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4:
            at[f[3]] = (f[0], int(f[1]))
    out, name = {}, None
    for line in open(fa):
        if line.startswith(">"):
            name = line[1:].strip()
        elif name in at:
            out[at[name]] = out.get(at[name], "") + line.strip()
    return out


def other_copies(numbers: str) -> list[tuple[str, int, int]]:
    """The stretches that a copy-number issue names as the other copies of its sequence (other_copies=contig:start-end:kmers,...)."""
    m = re.search(r"other_copies=([^;]+)", numbers)
    out = []
    for part in m.group(1).split(",") if m else []:
        contig, span, _ = part.rsplit(":", 2)
        s, e = span.split("-")
        out.append((contig, int(s), int(e)))
    return out


def copy_events(issues: pd.DataFrame) -> dict[str, int]:
    """Which copy-number rows are one event: two rows of a class are joined when one names, among the other copies of its
    sequence, a stretch at which the other lies. Returns the number of its event for every row, by id."""
    rows = issues[issues["class"].isin(COPIES)].to_dict("records")
    parent = list(range(len(rows)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    at = defaultdict(list)
    for i, r in enumerate(rows):
        at[(r["class"], r["contig"])].append(i)
    for i, r in enumerate(rows):
        for contig, s, e in other_copies(str(r["evidence"])):
            for j in at.get((r["class"], contig), []):
                if rows[j]["start"] < e and rows[j]["end"] > s:
                    parent[find(i)] = find(j)
    number: dict[int, int] = {}
    return {r["id"]: number.setdefault(find(i), len(number) + 1) for i, r in enumerate(rows)}


def near_a_run_of_n(gaps: dict[str, list[tuple[int, int]]], contig: str, start: int, end: int) -> bool:
    return any(s - NEAR < end and e + NEAR > start for s, e in gaps.get(contig, []))


def at_a_wrong_base(over: int, releases: int, other: int, where: str) -> str:
    """What the long reads hold at a wrong base, as the sheet of the place counted them."""
    words = f"of {over} long reads over the place, {other} {'holds' if other == 1 else 'hold'} something else and {releases} the release's sequence"
    return words if where == COMPARED_AT_POSITIONS else words + "; at no position do a quarter or more of them differ from the release"


def the_list(sample: str, w: Path, annot: Path | None = None, long_run: str = "long", witness: Path | None = None,
             evidence: Path | None = None) -> pd.DataFrame:
    """Every listed place of a sample, and beside them the alleles that part of the cells carry and the rows left out."""
    short = pd.read_csv(w / "short" / "issues.tsv", sep="\t", dtype={"contig": str, "label": str}).fillna({"label": "", "evidence": ""})
    long_ = pd.read_csv(w / long_run / "issues.tsv", sep="\t", dtype={"contig": str, "label": str}).fillna({"label": "", "evidence": ""})
    v = pd.read_csv(w / "adjudication" / "verdicts.tsv", sep="\t", dtype={"sequence": str, "label": str}).fillna({"label": ""})
    lengths = pd.read_csv(w / "short" / "scan.contigs.tsv", sep="\t", dtype={"name": str}).set_index("name")["length"]
    mitochondrial = set(lengths.index[lengths.between(*MITOCHONDRIAL)])
    a = v.rename(columns={"sequence": "contig"}).merge(short[["id", "confidence", "score", "summary", "evidence"]], on="id", how="left")
    if not (a["confidence"] == "high").all():
        raise SystemExit(f"{sample}: the long-read check holds an issue that is not a high-confidence issue of the scored run")
    a = a[a["answer"] == SHOWS].assign(found_by=BY_SHORT, run="short", scored_run_issue_there="", listed="yes", event="", allele="",
                                       other_copies_named="", other_rows_of_the_event="").rename(
        columns={"summary": "what_was_found", "evidence": "short_read_numbers"}).reset_index(drop=True)
    a["in_plain_words"] = a["class"].map(PLAIN)

    # a missing allele: what the long reads hold at this place itself, and the allele (event) the place belongs to
    p = pd.read_csv(w / "adjudication" / "placements.tsv", sep="\t", dtype={"sequence": str, "id": str})
    p = p[(p["kind"] == "MISSING_ALLELE") & p["id"].notna()]
    if not p["id"].is_unique:
        raise SystemExit(f"{sample}: placements.tsv names an issue at two places")
    a = a.merge(p[["id", "event", "long_reads_covering", "long_reads_hold_the_allele", "long_reads_hold_the_release", "long_read_group"]].rename(
        columns={"event": "allele_event"}), on="id", how="left")
    allele = a["class"] == "MISSING_ALLELE"
    if a.loc[allele, "long_read_group"].isna().any():
        raise SystemExit(f"{sample}: a missing allele of the scored run has no row in placements.tsv")
    a["the_long_reads_here"] = ""
    a.loc[allele, "the_long_reads_here"] = [f"{g}: of {int(n)} long reads over the place, {int(h)} hold the allele and {int(r)} the release's sequence"
                                            for g, n, h, r in zip(a.loc[allele, "long_read_group"], a.loc[allele, "long_reads_covering"],
                                                                  a.loc[allele, "long_reads_hold_the_allele"], a.loc[allele, "long_reads_hold_the_release"])]
    a.loc[allele, "what_the_long_reads_hold"] = "the allele as a whole: " + a.loc[allele, "what_the_long_reads_hold"]
    a.loc[allele, "allele"] = a.loc[allele, "allele_event"].astype(int).astype(str)
    a.loc[allele, "event"] = "allele " + a.loc[allele, "allele"]
    a.loc[allele, "listed"] = a.loc[allele, "long_read_group"].map(lambda g: "yes" if g in HOLD_IT else NOT_HERE[g])
    # a missing haplotype is one at its locus and at a twin, which names its locus in its numbers
    for i in a.index[a["class"] == "MISSING_HAPLOTYPE"]:
        m = re.search(r"twin_of=([^;]+)", str(a.at[i, "short_read_numbers"]))
        a.at[i, "event"] = "haplotype at " + (m.group(1) if m else f"{a.at[i, 'contig']}:{a.at[i, 'start']}")

    # a copy-number event: its rows, which of them is listed, and whether it touches the mitochondrial sequence
    event_of = copy_events(short)
    rows_of = defaultdict(list)
    for r in short[short["class"].isin(COPIES)].to_dict("records"):
        rows_of[event_of[r["id"]]].append(r)
    of_many = {e for e, rows in rows_of.items()
               if any(r["contig"] in mitochondrial or any(c in mitochondrial for c, _, _ in other_copies(str(r["evidence"]))) for r in rows)}
    shown = defaultdict(list)
    for i in a.index[a["class"].isin(COPIES)]:
        shown[event_of[a.at[i, "id"]]].append(i)
    for e, idx in shown.items():
        loci = [i for i in idx if a.at[i, "role"] == "locus"]
        # where no locus is shown, one row stands for the event: an unresolved one before a partner, the best-scoring first
        chosen = loci or sorted(idx, key=lambda i: (a.at[i, "role"] != "unresolved", -float(a.at[i, "score"])))[:1]
        for i in idx:
            others = [r for r in rows_of[e] if r["id"] != a.at[i, "id"]]
            a.at[i, "event"] = f"{a.at[i, 'class'].lower()} {e}"
            a.at[i, "other_copies_named"] = "; ".join(f"{c}:{s + 1}-{t}" for c, s, t in other_copies(str(a.at[i, "short_read_numbers"])))
            a.at[i, "other_rows_of_the_event"] = "; ".join(f"{r['id']} ({r['role']}, {r['confidence']}) {r['contig']}:{r['start'] + 1}-{r['end']}" for r in others)
            if e in of_many:
                a.at[i, "listed"] = OF_MANY_COPIES if a.at[i, "contig"] in mitochondrial else A_COPY_OF_IT
            elif i not in chosen:
                a.at[i, "listed"] = ANOTHER_ROW
            pointing = SOME_COPY if a.at[i, "role"] != "locus" else (THIS_COPY if len(loci) == 1 else ONE_OF_THE_LOCI)
            a.at[i, "in_plain_words"] = PLAIN[a.at[i, "class"]] + pointing[a.at[i, "class"]]

    # the run with long reads: its own high-confidence joins and wrong bases, which are not rows of the scored run
    scored = short[short["confidence"] == "high"]
    in_short = set(map(tuple, scored[PLACE].itertuples(index=False)))
    b = long_[(long_["confidence"] == "high") & long_["class"].isin(ONLY_WITH_LONG_READS)]
    b = b.loc[np.array([tuple(r) not in in_short for r in b[PLACE].itertuples(index=False)], dtype=bool)]
    b = b.assign(found_by=BY_BOTH, run="long", the_long_reads_here="", allele="", event="", other_copies_named="", other_rows_of_the_event="", listed="yes",
                 short_read_numbers="").rename(columns={"summary": "what_was_found", "evidence": "what_the_long_reads_hold"})
    b["in_plain_words"] = b["class"].map(PLAIN)
    # ... and those of them that say again, over a longer stretch, what the scored run has: named, and not listed twice
    there = {k: g for k, g in scored.groupby(["contig", "class"])}
    listed_in_short = set(a.loc[a["listed"] == "yes", "id"])
    again = []
    for r in b[["contig", "start", "end", "class"]].itertuples(index=False):
        g = there.get((r[0], r[3]))
        hit = g[(g["start"] < r[2]) & (g["end"] > r[1])] if g is not None else []
        again.append("" if not len(hit) else next((i for i in hit["id"] if i in listed_in_short), hit["id"].iloc[0]))
    b["scored_run_issue_there"] = again
    b.loc[b["scored_run_issue_there"].isin(listed_in_short), "listed"] = THE_SAME_PLACE
    b.loc[b["class"] == "UNSUPPORTED_JOIN", "listed"] = NOT_BY_HIFI_ALONE

    cols = ["id", "contig", "start", "end", "class", "role", "label", "found_by", "run", "in_plain_words", "what_was_found", "short_read_numbers",
            "what_the_long_reads_hold", "the_long_reads_here", "scored_run_issue_there", "event", "allele", "other_copies_named", "other_rows_of_the_event",
            "listed", "score"]
    t = pd.concat([a[cols], b[cols]], ignore_index=True)
    t.insert(0, "sample", sample)
    t["the_run_with_long_reads"] = long_run
    if not t["contig"].isin(lengths.index).all():
        raise SystemExit(f"{sample}: a listed place lies on a sequence that short/scan.contigs.tsv does not name")
    t["haplotype"] = t["contig"].str.split("#").str[1]
    t["bases_of_its_sequence"] = t["contig"].map(lengths).astype(int)
    t["end"] = np.minimum(t["end"], t["bases_of_its_sequence"])  # the package can end a place past the end of its sequence
    t["bases"] = t["end"] - t["start"]
    t.loc[t["bases"] <= 0, "listed"] = NO_BASES
    t["size_of_its_sequence"] = [next(name for least, name in SIZES if n >= least) for n in t["bases_of_its_sequence"]]
    t["the_whole_of_its_sequence"] = (t["bases"] >= WHOLE * t["bases_of_its_sequence"]).map({True: "yes", False: ""})
    t["bases_to_the_end_of_its_sequence"] = np.minimum(t["start"], t["bases_of_its_sequence"] - t["end"]).clip(lower=0)
    t["a_change_in_part_of_the_cells"] = t["label"].eq("part_of_cells").map({True: "yes", False: "no"})
    # the label goes by the short reads' count: where long reads at the place hold the allele (enough of them to be sorted as nearly
    # all) and none holds the release's sequence, the release's own long reads do not bear it out there
    held = ((t["a_change_in_part_of_the_cells"] == "yes") & (t["class"] == "MISSING_ALLELE") & t["the_long_reads_here"].str.startswith(HOLD_IT[2])
            & t["the_long_reads_here"].str.endswith(NONE_FOR_THE_RELEASE))
    t.loc[held, "a_change_in_part_of_the_cells"] = "no"
    t.loc[held, "in_plain_words"] = LABELLED_BUT_HELD
    t.loc[t["contig"].isin(mitochondrial), "listed"] = OF_MANY_COPIES
    # a false join within 500 bases of the end of its sequence or of a run of N: the audit cannot tell a join there
    gaps = defaultdict(list)
    if (w / "short" / "scan.gaps.bed").is_file():
        for line in open(w / "short" / "scan.gaps.bed"):
            c, s, e = line.rstrip("\n").split("\t")[:3]
            gaps[c].append((int(s), int(e)))
    by_n = pd.Series([near_a_run_of_n(gaps, c, s, e) for c, s, e in zip(t["contig"], t["start"], t["end"])], index=t.index, dtype=bool)
    at_an_end = (t["class"] == "FALSE_JOIN") & ((t["bases_to_the_end_of_its_sequence"] < NEAR) | by_n)
    t.loc[at_an_end, "in_plain_words"] = AT_AN_END
    t["where"] = where_it_lies(annot, t)
    # telomere repeats are in no file of the annotation: named from the release's own sequence, where the run cut the place out
    stretch = stretches_asked(w, long_run)
    in_repeats = pd.Series([cls in ("BASE_ERROR", "FALSE_JOIN") and telomere_share(stretch.get((c, int(s)), "")) >= A_THIRD
                            for cls, c, s in zip(t["class"], t["contig"], t["start"])], index=t.index, dtype=bool)
    t.loc[in_repeats & t["where"].isin(["none of these", NOT_LOOKED]), "where"] = TELOMERE_REPEATS
    # what the parents' reads hold of the release's k-mers at a wrong base or a false join: by the place's sequence and start
    t["the_parents_reads_there"] = t["the_other_assemblies_there"] = ""
    asked = t["class"].isin(["BASE_ERROR", "FALSE_JOIN"])
    if witness is None:
        t.loc[asked, ["the_parents_reads_there", "the_other_assemblies_there"]] = NOT_LOOKED
    else:
        said = {(r["contig"], int(r["start"])): r for r in csv.DictReader(open(witness), delimiter="\t")}
        for i in t.index[asked]:
            r = said.get((t.at[i, "contig"], int(t.at[i, "start"])))
            if r is None:
                continue
            n = int(r["unread_kmers"])
            if r["the_parents_reads"]:  # empty for a sample without parents, whose table holds its other assemblies alone
                t.at[i, "the_parents_reads_there"] = (f"the parents' reads {r['the_parents_reads']}: of {n} k-mers of the release that no short read of "
                                                      f"the sample holds, the mother's reads hold {r['in_the_mothers_reads']} and the father's {r['in_the_fathers_reads']}")
            others = {k[len("held_by_"):]: int(v) for k, v in r.items() if k.startswith("held_by_")}
            if others and n:  # by the bounds of the witness table: from 0.8 of the k-mers a set holds them, up to 0.2 it does not
                words = ("hold them" if all(v >= 0.8 * n for v in others.values()) else
                         "do not hold them" if all(v <= 0.2 * n for v in others.values()) else "hold some, or one does and one does not")
                t.at[i, "the_other_assemblies_there"] = f"the other assemblies {words}: of {n} k-mers, " + ", ".join(f"{k} holds {v}" for k, v in others.items())
    # a wrong base: the long reads that the sheet of the place counted (the package's sentence is a rule, not a count)
    if evidence is not None:
        counted = {(r["run"], r["id"]): r for r in csv.DictReader(open(evidence), delimiter="\t") if r["class"] == "BASE_ERROR"}
        for i in t.index[t["class"] == "BASE_ERROR"]:
            r = counted.get((t.at[i, "run"], t.at[i, "id"]))
            if r is not None and r["long_reads_over_the_place"] != "":
                t.at[i, "the_long_reads_here"] = at_a_wrong_base(int(r["long_reads_over_the_place"]), int(r["reading_the_releases_sequence"]),
                                                                 int(r["reading_something_else"]), r["compared_where"])
    # places under 10 kb apart are one group, over the places that are listed
    t["group"] = ""
    is_listed = (t["listed"] == "yes") & (t["a_change_in_part_of_the_cells"] == "no")
    n, last = 0, None
    for i in t[is_listed].sort_values(["contig", "start", "end"]).index:
        if last is None or t.at[i, "contig"] != last[0] or t.at[i, "start"] - last[1] >= GROUP:
            n, last = n + 1, (t.at[i, "contig"], t.at[i, "end"])
        else:
            last = (last[0], max(last[1], t.at[i, "end"]))
        t.at[i, "group"] = f"{sample}.g{n:04d}"
    return t


def stretches(g: pd.DataFrame) -> tuple[int, int]:
    """The stretches that places make when overlapping places are joined into one, and their bases."""
    n = bases = 0
    last: tuple[str, int, int] | None = None
    for c, s, e in sorted(zip(g["contig"], g["start"].astype(int), g["end"].astype(int))):
        if last and c == last[0] and s < last[2]:
            last = (c, last[1], max(last[2], e))
            continue
        if last:
            bases += last[2] - last[1]
        n, last = n + 1, (c, s, e)
    if last:
        bases += last[2] - last[1]
    return n, bases


def counts(t: pd.DataFrame) -> pd.DataFrame:
    def events(g: pd.DataFrame) -> int:  # a finding at two places is one: an allele, a missing haplotype, a copy-number event
        return int((g["event"] == "").sum()) + g.loc[g["event"] != "", "event"].nunique()

    def row(g: pd.DataFrame, **first) -> dict:
        return {**first, "places": len(g), "events": events(g), "stretches": stretches(g)[0], "groups": g.loc[g["group"] != "", "group"].nunique(),
                "bases": int(g["bases"].sum()), "with_a_card": int((g["card"] != "").sum()),
                "the_whole_of_their_sequence": int((g["the_whole_of_its_sequence"] == "yes").sum())}

    listed = t[(t["a_change_in_part_of_the_cells"] == "no") & (t["listed"] == "yes")]
    looked = (t["hprc_flagger_calls_there"] != NOT_LOOKED).any()
    sample = t["sample"].iloc[0] if len(t) else ""
    rows = []
    for (found_by, cls, words), g in sorted(listed.groupby(["found_by", "class", "in_plain_words"], sort=False),
                                            key=lambda x: (x[0][0] != BY_SHORT, -len(x[1]))):
        r = row(g, sample=sample, found_by=found_by, **{"class": cls}, in_plain_words=words)
        if cls == "MISSING_ALLELE":  # how strongly the long reads at the place hold the allele: nearly all of them, about half, or a minority
            for group in reversed(HOLD_IT):
                r[f"places_where_{group[:-3].replace(' ', '_')}_long_reads_hold_the_allele"] = int(g["the_long_reads_here"].str.startswith(group).sum())
        if cls in ("BASE_ERROR", "FALSE_JOIN") and g["the_parents_reads_there"].str.startswith("the parents' reads").any():
            for words in ("hold them", "hold some", "do not hold them"):  # what the parents' reads hold of the release's k-mers there
                r[f"places_where_the_parents_reads_{words.replace(' ', '_')}"] = int(g["the_parents_reads_there"].str.startswith(f"the parents' reads {words}:").sum())
        # what other assemblies of the person hold there: also for a sample without parents, whose witness table holds them alone
        if cls in ("BASE_ERROR", "FALSE_JOIN") and g["the_other_assemblies_there"].str.startswith("the other assemblies").any():
            for words in ("hold them", "do not hold them"):
                r[f"places_where_the_other_assemblies_{words.replace(' ', '_')}"] = int(
                    g["the_other_assemblies_there"].str.startswith(f"the other assemblies {words}:").sum())
        if looked:
            r.update({"at_a_flagger_call": int((g["hprc_flagger_calls_there"] != "").sum()), "at_a_nucflag_call": int((g["hprc_nucflag_calls_there"] != "").sum()),
                      "at_neither": int(((g["hprc_flagger_calls_there"] == "") & (g["hprc_nucflag_calls_there"] == "")).sum())})
        rows.append(r)
    whole = row(listed, sample=sample, found_by=IN_ALL, **{"class": ""}, in_plain_words="every listed place; `bases` are those of the stretches, each counted once")
    whole.update(events=sum(r["events"] for r in rows), bases=stretches(listed)[1])
    rows.append(whole)
    cells = t[(t["a_change_in_part_of_the_cells"] == "yes") & (t["listed"] == "yes")]
    rows.append(row(cells, sample=sample, found_by="beside the list", **{"class": "MISSING_ALLELE"},
                    in_plain_words="an allele that part of the cells carry: no error of the release"))
    # the rows that are not listed, by their reason: alleles that part of the cells carry among them
    for (cells_too, cls, reason), g in t[t["listed"] != "yes"].groupby(["a_change_in_part_of_the_cells", "class", "listed"]):
        rows.append(row(g, sample=sample, found_by="not listed" + (", an allele that part of the cells carry" if cells_too == "yes" else ""), **{"class": cls},
                        in_plain_words=("the allele is shown, but " if reason in NOT_HERE.values() else "") + reason[4:]))
    c = pd.DataFrame(rows)
    for col in c.columns[4:]:  # the counts: whole numbers, and empty where a row has none
        c[col] = c[col].astype("Int64")
    return c


def where_counts(t: pd.DataFrame) -> pd.DataFrame:
    """The listed places by where they lie: the kind of sequence, its size and how near its end, with the groups they make."""
    listed = t[(t["a_change_in_part_of_the_cells"] == "no") & (t["listed"] == "yes")]
    looked = (t["hprc_flagger_calls_there"] != NOT_LOOKED).any()
    rows = []
    for (found_by, cls, where, size), g in listed.groupby(["found_by", "class", "where", "size_of_its_sequence"], sort=True):
        r = {"sample": g["sample"].iloc[0], "found_by": found_by, "class": cls, "where": where, "size_of_its_sequence": size, "places": len(g),
             "groups": g["group"].nunique(), "within_10_kb_of_the_end_of_their_sequence": int((g["bases_to_the_end_of_its_sequence"] < GROUP).sum())}
        if looked:
            r["at_no_call_of_hprc"] = int(((g["hprc_flagger_calls_there"] == "") & (g["hprc_nucflag_calls_there"] == "")).sum())
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--qc", help="folder with HPRC's Flagger and NucFlag calls of the release (only once the scored run is done)")
    ap.add_argument("--annot", help="folder with HPRC's annotation of the release: satellites (cenSat) and segmental duplications")
    ap.add_argument("--witness", help="the table of parents_as_a_witness.py: what the parents' reads hold at a wrong base")
    ap.add_argument("--long-run", default="long", help="the folder of the run with long reads: long, or long_every_place")
    ap.add_argument("--evidence", help="the table of evidence_sheet.py: the long reads that each sheet counted, said at a wrong base")
    ap.add_argument("--downloads", default=str(HERE / "downloads_as_run.tsv"))
    a = ap.parse_args()
    w, out = Path(a.sample_dir), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t = the_list(a.sample, w, Path(a.annot) if a.annot else None, a.long_run, Path(a.witness) if a.witness else None,
                 Path(a.evidence) if a.evidence else None)
    for tool in ("flagger", "nucflag"):
        if a.qc:
            calls = calls_there(Path(a.qc), tool)
            t[f"hprc_{tool}_calls_there"] = [labels_at(calls, c, s, e) for c, s, e in zip(t["contig"], t["start"], t["end"])]
        else:
            t[f"hprc_{tool}_calls_there"] = NOT_LOOKED
    have = {}
    of_long = ["review/cards_long", "long/cards", "cards/long"] if a.long_run == "long" else [f"cards/{a.long_run}"]  # a second pass numbers its issues anew
    for run, folders in (("short", ["review/cards_short", "short/cards", "cards/short"]), ("long", of_long)):
        for folder in folders:
            for p in sorted((w / folder).glob("*.png")) if (w / folder).is_dir() else []:
                have[(run, p.stem)] = f"{folder}/{p.name}"
    t["card"] = [have.get((r, i), "") for r, i in zip(t["run"], t["id"])]
    address = next((r["url"] for r in csv.DictReader(open(a.downloads), delimiter="\t")
                    if r["sample"] == a.sample and r["what"].startswith("the release's own long reads: HiFi")), "")
    t["long_read_alignment"] = address
    t["place_for_a_genome_browser"] = [f"{c}:{max(1, s - 49)}-{e + 50}" for c, s, e in zip(t["contig"], t["start"], t["end"])]
    t = t.sort_values(["a_change_in_part_of_the_cells", "contig", "start", "end"], kind="stable")[COLUMNS]
    t.to_csv(out / f"{a.sample}.not_supported_by_its_reads.tsv", sep="\t", index=False)
    listed = t[(t["a_change_in_part_of_the_cells"] == "no") & (t["listed"] == "yes")]
    listed[["contig", "start", "end", "class"]].to_csv(out / f"{a.sample}.not_supported_by_its_reads.bed", sep="\t", index=False, header=False)
    c = counts(t)
    c.to_csv(out / f"{a.sample}.counts.tsv", sep="\t", index=False)
    where_counts(t).to_csv(out / f"{a.sample}.where.tsv", sep="\t", index=False)
    all_, cells = c[c["found_by"] == IN_ALL].iloc[0], c[c["found_by"] == "beside the list"].iloc[0]
    print(f"{a.sample}: {int(all_['places'])} places listed: {int(all_['events'])} findings when one at two places is counted once, at "
          f"{int(all_['stretches'])} stretches of the release when overlapping places are joined, in {int(all_['groups'])} groups under 10 kb apart; "
          f"beside the list {int(cells['events'])} alleles that part of the cells carry, at {int(cells['places'])} places; a card for "
          f"{int(all_['with_a_card'])} of the {int(all_['places'])}")


if __name__ == "__main__":
    main()
