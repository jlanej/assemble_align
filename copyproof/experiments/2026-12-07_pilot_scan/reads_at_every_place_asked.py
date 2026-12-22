#!/usr/bin/env python3
"""The release's own long reads at every place that a run with long reads asked them about, read by read; and from
that, the release's bases that only part of its long reads hold.

  reads_at_every_place_asked.py SAMPLE SAMPLE_DIR RELEASE_DIR OUT_DIR [--long-run long] [--witness TABLE]
                                [--annot DIR] [--qc DIR] [--limit N] [--no-fetch]

Added on 2026-12-21, after the results of the first pilot sample, HG00733, had been seen: what it
gives was looked at afterwards and is no declared number. Its rules were fixed on that sample's
tables and are applied unchanged to every other sample. It makes no call and changes none, and
nothing of it is on the list of places that a release's reads do not support.

Why. In a run with long reads the package asks the long reads at each run of the release's k-mers
that no short read holds, and answers by k-mers (`copyproof.joins.audit_points`): `carried` when 80%
or more of those k-mers are each found in two long reads or more, `not_carried` when 20% or fewer
are and five long reads or more lie there, `unclear` between. Two reads are enough for a k-mer, and
the run keeps no reads. So its answer does not say what share of the long reads at a place hold the
release's sequence: a place is `carried` when nearly all of them hold it, and also when two of
thirty do. On HG00733 the long reads turned out to be split at most carried places, about half of
them holding the release's sequence and half something else.

What it does. For every run of unread k-mers in LONG_RUN/unsupported_points.tsv it reads the long
reads there from HPRC's alignment of the release's HiFi reads, the file the long-read check read,
and counts them as the sheets do (`evidence_sheet.py`, with which it shares every rule): the reads
over the place, those that hold the release's sequence, those that hold something else, and the
positions at which a quarter or more of them differ from the release. No sheet is drawn.

The table of what part of the long reads hold. At a `carried` place, every position at which a
quarter or more of the long reads hold something else than the release is a row: what the release
has, what those reads have, how many reads hold each, and what the row is taken for:

  a base that part of the cells behind the long reads carry
      the reads differ by another base; ten long reads or more lie there; and where the sample has
      parents, neither parent's reads hold the release's k-mers of the place. The release has there
      a base that part of its own long reads hold and that no short read of the sample holds: a
      change of the cells that the long reads were made from, not the person's inherited sequence.
  a length that part of the long reads hold
      the reads differ by a number of bases. In a run of one base or a short repeat the long reads
      err, the short reads may fail, and the release may be wrong: this table does not tell which.
  a version that a few long reads hold against nearly all the others
      a quarter or fewer of the long reads there hold the release's version, and over three quarters
      hold one other version. The run calls such a place carried because two long reads are enough
      for it; but for those few reads it is a wrong base of the list: no short read of the sample
      holds the release's version, and nearly all long reads hold another.
  in a parent's reads too
      a parent's reads hold the release's k-mers: inherited, and the sample's short reads fell short.
  too few long reads there to say
      fewer than ten.

Beside each row: whether a quarter or fewer of the long reads hold the release's version or more
(`of_the_long_reads`), how many of them are placed with a mapping quality of 20 or more, what lies
around the place (telomere repeats, as the list names them; a run of 8 or more of one base; a short
repeat of 12 bases or more with a unit of 2 to 6; or none of these, the first that holds), what a
named sample's other assemblies hold, and, where their folders are given, HPRC's annotation and its
own calls there. Around the place is the stretch that the run cut out for it: the place and the 31
bases after it, over which its k-mers reach.

Writes, into OUT_DIR:
  places.tsv                                    the places, in the list's columns, as the sheets' script takes them
  SAMPLE.evidence.tsv, SAMPLE.corrections.tsv   that script's own tables for these places
  SAMPLE.reads_at_every_place_asked.tsv         a row a place: the run's answer, the reads counted, how they differ,
                                                what lies around, and what the witness table says there
  SAMPLE.reads_at_every_place_asked.by_group.tsv    the same, counted by the run's answer, the parents' reads and
                                                whether the place holds a run of 8 or more of one base
  SAMPLE.held_by_part_of_its_long_reads.tsv     the table above, a row a position
  SAMPLE.held_by_part_of_its_long_reads.counts.tsv  its rows counted by what they are taken for
  SAMPLE.held_by_part_of_its_long_reads.by_sequencing_run.tsv   for the bases that part of the cells carry: the reads
                                                of each sequencing run that hold the release's base and the other
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import itertools
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
HOLD, DO_NOT = 0.8, 0.2  # as in parents_as_a_witness.py: the package's bounds for the long reads
LONG_RUN_OF_ONE_BASE = 8
K = 31  # the run cuts out a place and the K bases after it, over which the k-mers that start in the place reach (joins/points.regions.bed)
A_THIRD = 1 / 3  # a stretch of which this share or more is the telomere's repeat lies in telomere repeats, as in the_list.py
SHORT_REPEAT, UNITS = 12, range(2, 7)  # a repeat of this many bases or more, of a unit of 2 to 6
MINORITY = 0.25  # a quarter or fewer of the long reads: a minority, as in the long-read record
ENOUGH = 10  # long reads at a position from which the table says what it is, as that record asks for an allele
CONFIDENT = 20  # a read with this mapping quality or more is placed with confidence
ASKED = "a run of the release's k-mers that no short read holds, asked of the long reads"
POSITIONS = "the positions that differ"  # evidence_sheet.py's word where a quarter or more of the reads differ at some position
NOT_LOOKED = "not looked at"
BY = ["the_run_with_long_reads_said", "the_parents_reads", "a_run_of_8_or_more_of_one_base"]
A_BASE = "a base that part of the cells behind the long reads carry"
A_LENGTH = "a length that part of the long reads hold"
A_FEW = "a version that a few long reads hold against nearly all the others"
INHERITED = "in a parent's reads too"
TOO_FEW = "too few long reads there to say"
TELOMERE, RUN_OF_ONE, REPEAT, NEITHER = "telomere repeats", "a run of 8 or more of one base", "a short repeat of 12 bases or more", "none of these"
ONE_BASE, A_NUMBER, BOTH, NOWHERE = "by one base", "by a number of bases", "by one base and by a number of bases", "at no position do a quarter differ"


def longest_run(seq: str) -> int:
    """The longest run of one base in a sequence."""
    return max((len(list(g)) for _, g in itertools.groupby(seq.upper())), default=0)


def longest_repeat(seq: str) -> tuple[int, int]:
    """The longest stretch that repeats a unit of 2 to 6 bases at least twice, in bases, and its unit; (0, 0) where none."""
    seq, best = seq.upper(), (0, 0)
    for unit in UNITS:
        run = 0
        for i in range(unit, len(seq)):
            run = run + 1 if seq[i] == seq[i - unit] else 0
            if run >= unit and run + unit > best[0]:
                best = (run + unit, unit)
    return best


def telomere_share(seq: str) -> float:
    """The share of a stretch that is the telomere's repeat: TTAGGG, or CCCTAA on the other strand (the rule of the_list.py)."""
    seq = seq.upper()
    return 6 * (seq.count("TTAGGG") + seq.count("CCCTAA")) / len(seq) if seq else 0.0


def around(seq: str) -> str:
    """What lies around a place: telomere repeats, a run of one base, a short repeat, or none of these; the first that holds."""
    if telomere_share(seq) >= A_THIRD:
        return TELOMERE
    if longest_run(seq) >= LONG_RUN_OF_ONE_BASE:
        return RUN_OF_ONE
    return REPEAT if longest_repeat(seq)[0] >= SHORT_REPEAT else NEITHER


def others(row: dict) -> str:
    """What the other read sets of the witness table (a named sample's other assemblies) hold of the place's k-mers, in the list's words."""
    held = [int(v) for k, v in row.items() if k.startswith("held_by_") and str(v) not in ("", "nan")]
    n = int(row["unread_kmers"])
    if not held:
        return ""
    return "hold them" if all(h >= HOLD * n for h in held) else ("do not hold them" if all(h <= DO_NOT * n for h in held) else "hold some, or one does and one does not")


def places(sample: str, points: pd.DataFrame, address: str) -> pd.DataFrame:
    """The runs of unread k-mers of a run with long reads, in the columns of the list, as evidence_sheet.py takes them."""
    p = points[points["name"].astype(str).str.startswith("run")]
    return pd.DataFrame({
        "sample": sample, "contig": p["contig"], "start": p["start"], "end": p["end"], "class": "BASE_ERROR", "run": "long", "id": p["name"],
        "in_plain_words": ASKED,
        "what_was_found": [f"{k} k-mers of the release that no short read holds; the run with long reads finds {c} of them in two long reads or more"
                           for k, c in zip(p["kmers"], p["kmers_carried"])],
        "short_read_numbers": "", "what_the_long_reads_hold": p["long_read_kmers"], "the_long_reads_here": "", "a_change_in_part_of_the_cells": "no",
        "long_read_alignment": address, "listed": ""})


def how_they_differ(changes: list[str]) -> str:
    """By what the reads that differ from the release do so, from the changes of a place's positions (evidence_sheet.py's words)."""
    base, number = "another base" in changes, any(c != "another base" for c in changes)
    return BOTH if base and number else ONE_BASE if base else A_NUMBER if number else NOWHERE


def table(sample: str, points: pd.DataFrame, evidence: pd.DataFrame, witness: pd.DataFrame | None, sequence_of, corrections: pd.DataFrame | None = None) -> pd.DataFrame:
    """A row a place: the run's answer, the reads as the sheets count them, how they differ, what lies around, the witness."""
    e = evidence.set_index("id")
    w = witness.set_index("name") if witness is not None else None
    changes = corrections.groupby("id")["change"].agg(list).to_dict() if corrections is not None and len(corrections) else {}
    rows = []
    for r in points[points["name"].astype(str).str.startswith("run")].to_dict("records"):
        name, seq = str(r["name"]), sequence_of(r["contig"], int(r["start"]), int(r["end"]))
        row = {"sample": sample, "name": name, "contig": r["contig"], "start": int(r["start"]), "end": int(r["end"]), "unread_kmers": int(r["kmers"]),
               "of_them_in_two_long_reads_or_more": int(r["kmers_carried"]), "the_run_with_long_reads_said": r["long_read_kmers"],
               "longest_run_of_one_base": longest_run(seq), "around_it": around(seq)}
        row["a_run_of_8_or_more_of_one_base"] = "yes" if row["longest_run_of_one_base"] >= LONG_RUN_OF_ONE_BASE else "no"
        if name in e.index:
            s = e.loc[name]
            over, same, other = int(s["long_reads_over_the_place"]), int(s["reading_the_releases_sequence"]), int(s["reading_something_else"])
            row |= {"long_reads_over_the_place": over, "holding_the_releases_sequence": same, "holding_something_else": other,
                    "share_holding_the_releases_sequence": round(same / (same + other), 3) if same + other else "",
                    "a_quarter_or_more_differ_at_a_position": "yes" if s["compared_where"] == POSITIONS else "no",
                    "how_the_reads_differ": how_they_differ(changes.get(name, [])),
                    "positions_that_differ": s["positions_that_differ"] if isinstance(s["positions_that_differ"], str) else ""}
        if w is not None and name in w.index:
            x = w.loc[name].to_dict()
            row |= {"the_parents_reads": x["the_parents_reads"], "the_other_assemblies": others(x)}
        rows.append(row)
    return pd.DataFrame(rows)


def by_group(t: pd.DataFrame) -> pd.DataFrame:
    """The places counted by the run's answer, the parents' reads and a long run of one base; and by the answer alone."""
    t = t.copy()
    for c in BY + ["the_other_assemblies", "share_holding_the_releases_sequence", "a_quarter_or_more_differ_at_a_position"]:
        if c not in t:
            t[c] = ""
    t[BY] = t[BY].fillna("")
    share = pd.to_numeric(t["share_holding_the_releases_sequence"], errors="coerce")
    t = t.assign(share=share)
    out = []
    for keys in (BY[:1], BY[:2], BY):
        for k, g in t.groupby(keys, sort=True):
            k = k if isinstance(k, tuple) else (k,)
            s = g["share"].dropna()
            row = dict.fromkeys(BY, "every")
            row |= dict(zip(keys, k))
            row |= {"places": len(g), "with_reads_counted": len(s),
                    "no_position_at_which_a_quarter_differ": int((g["a_quarter_or_more_differ_at_a_position"] == "no").sum()),
                    "three_quarters_or_more_hold_the_releases_sequence": int((s >= 0.75).sum()),
                    "between_a_quarter_and_three_quarters_do": int(((s > 0.25) & (s < 0.75)).sum()),
                    "a_quarter_or_fewer_do": int((s <= 0.25).sum()),
                    "share_median": round(float(s.median()), 3) if len(s) else "",
                    "share_lower_quartile": round(float(s.quantile(0.25)), 3) if len(s) else "",
                    "share_upper_quartile": round(float(s.quantile(0.75)), 3) if len(s) else "",
                    "the_other_assemblies_hold_them": int((g["the_other_assemblies"] == "hold them").sum()),
                    "the_other_assemblies_do_not_hold_them": int((g["the_other_assemblies"] == "do not hold them").sum())}
            out.append(row)
    return pd.DataFrame(out).drop_duplicates(BY).reset_index(drop=True)


def taken_for(change: str, reads_there: int, parents: str, share: float = 1.0, nearly_all_hold_another: bool = False) -> str:
    """What a position at which part of the long reads hold the release's version is taken for; `parents` is the witness
    table's word for the place ('' where the sample has no parents' reads), `share` that of the long reads there that
    hold the release's version, and `nearly_all_hold_another` whether over three quarters of them hold one other version."""
    if reads_there < ENOUGH:
        return TOO_FEW
    if parents in ("hold them", "hold some"):
        return INHERITED
    if share <= MINORITY and nearly_all_hold_another:
        return A_FEW
    return A_BASE if change == "another base" else A_LENGTH


def held_by_part(sample: str, t: pd.DataFrame, reads_at, sheet) -> tuple[pd.DataFrame, pd.DataFrame]:
    """At every carried place, a row a position at which a quarter or more of the long reads hold something else than the
    release; and, for the bases that part of the cells carry, the reads of each sequencing run that hold the release's
    base and the other. `reads_at(contig, start, end)` gives the stretch drawn for the place, the release's sequence
    there and the long reads over it, as the sheets take them."""
    rows, runs = [], Counter()
    for r in t[t["the_run_with_long_reads_said"] == "carried"].to_dict("records"):
        lo, ref, reads = reads_at(r["contig"], int(r["start"]), int(r["end"]))
        if not ref:
            continue
        s = sheet.summarise(reads, ref, lo, int(r["start"]), int(r["end"]), False)
        over = s["same"] + s["other"]
        parents = r.get("the_parents_reads", "") if isinstance(r.get("the_parents_reads", ""), str) else ""
        for c in sheet.corrections({"run": "long", "id": r["name"], "class": "BASE_ERROR"}, sample, r["contig"], s["differences"]):
            p = int(c["position"]) - 1
            there = [x for x in over if p in x["cells"]]
            share = int(c["reads_with_the_releases"]) / int(c["reads_there"]) if int(c["reads_there"]) else 0.0
            what = taken_for(c["change"], int(c["reads_there"]), parents, share, c["how_many"] == "nearly all")
            rows.append({"sample": sample, "contig": r["contig"], "position": c["position"], "to": c["to"], "change": c["change"],
                         "the_release_has": c["the_release_has"], "part_of_the_long_reads_have": c["the_reads_have"],
                         "long_reads_with_the_releases": c["reads_with_the_releases"], "long_reads_with_the_other": c["reads_with_it"],
                         "long_reads_there": c["reads_there"], "share_with_the_releases": round(share, 3),
                         "of_the_long_reads": "a quarter or fewer hold the release's" if share <= MINORITY else "more than a quarter hold the release's",
                         "placed_with_mapping_quality_20_or_more": sum(1 for x in there if x["mapq"] >= CONFIDENT),
                         "what_it_is_taken_for": what, "around_it": r["around_it"], "the_parents_reads": parents or "no such witness for this sample",
                         "the_other_assemblies": r.get("the_other_assemblies", "") if isinstance(r.get("the_other_assemblies", ""), str) else "",
                         "place": r["name"], "start": int(r["start"]), "end": int(r["end"]), "unread_kmers": int(r["unread_kmers"])})
            if what == A_BASE and c["change"] == "another base":
                for x in there:
                    cell = x["cells"][p]
                    runs[(x["name"].split("/")[0], "the release's" if cell == "." else "the other" if cell == c["the_reads_have"] else "something else")] += 1
    by_run = [{"sample": sample, "sequencing_run": run, "long_reads_with_the_releases_base": runs[(run, "the release's")], "with_the_other_base": runs[(run, "the other")],
               "with_something_else": runs[(run, "something else")],
               "share_with_the_releases_base": round(runs[(run, "the release's")] / max(1, runs[(run, "the release's")] + runs[(run, "the other")]), 3)}
              for run in sorted({k[0] for k in runs})]
    return pd.DataFrame(rows), pd.DataFrame(by_run)


def held_counts(h: pd.DataFrame) -> pd.DataFrame:
    """The rows of the table counted by what they are taken for, how many of the long reads hold the release's version, and what lies around."""
    if not len(h):
        return pd.DataFrame(columns=["sample", "what_it_is_taken_for", "of_the_long_reads", "around_it", "positions", "places"])
    out = []
    for keys in (["what_it_is_taken_for"], ["what_it_is_taken_for", "of_the_long_reads"], ["what_it_is_taken_for", "of_the_long_reads", "around_it"]):
        for k, g in h.groupby(keys, sort=True):
            k = k if isinstance(k, tuple) else (k,)
            row = {"sample": h["sample"].iloc[0], "what_it_is_taken_for": "", "of_the_long_reads": "every", "around_it": "every"} | dict(zip(keys, k))
            placed = g["placed_with_mapping_quality_20_or_more"] / g["long_reads_there"].clip(lower=1)
            row |= {"positions": len(g), "places": g["place"].nunique(), "median_share_with_the_releases": round(float(g["share_with_the_releases"].median()), 3),
                    "most_reads_placed_with_mapping_quality_20_or_more": int((placed > 0.8).sum()),
                    "the_other_assemblies_hold_them": int((g["the_other_assemblies"] == "hold them").sum()),
                    "the_other_assemblies_do_not_hold_them": int((g["the_other_assemblies"] == "do not hold them").sum())}
            for column, name in (("where", "in_ordinary_sequence_by_hprcs_annotation"),):
                if column in g and (g[column] != NOT_LOOKED).any():
                    row[name] = int((g[column] == "none of these").sum())
            if "hprc_flagger_calls_there" in g and (g["hprc_flagger_calls_there"] != NOT_LOOKED).any():
                row["at_no_call_of_hprc"] = int(((g["hprc_flagger_calls_there"] == "") & (g["hprc_nucflag_calls_there"] == "")).sum())
            out.append(row)
    return pd.DataFrame(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("release_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--long-run", default="long", help="the folder of the run with long reads")
    ap.add_argument("--witness", help="SAMPLE.parents_as_a_witness.tsv of that run (default: the one in SAMPLE_DIR/list, where there is one)")
    ap.add_argument("--annot", help="folder with HPRC's annotation of the release: satellites (cenSat) and segmental duplications")
    ap.add_argument("--qc", help="folder with HPRC's Flagger and NucFlag calls of the release (only once the scored run is done)")
    ap.add_argument("--limit", type=int, default=0, help="the first N places only, for a trial")
    ap.add_argument("--no-fetch", action="store_true", help="read no alignment: make the tables from the reads fetched before")
    a = ap.parse_args()
    w, out, release_dir = Path(a.sample_dir), Path(a.out_dir), Path(a.release_dir)
    out.mkdir(parents=True, exist_ok=True)
    points = pd.read_csv(w / a.long_run / "unsupported_points.tsv", sep="\t", dtype={"name": str})
    if a.limit:
        points = points[points["name"].str.startswith("run")].head(a.limit)
    address = json.loads((w / "adjudication" / "reads_at_placements.fetch.json").read_text())["address"]
    places(a.sample, points, address).to_csv(out / "places.tsv", sep="\t", index=False, lineterminator="\n")
    cmd = [sys.executable, str(HERE / "evidence_sheet.py"), a.sample, str(w), a.release_dir, str(out / "places.tsv"), str(out), "--tables-only"]
    code = subprocess.run(cmd + ([] if a.no_fetch else ["--fetch"])).returncode
    if code != 0:
        print(f"{a.sample}: reading the long reads failed with status {code}")
        return code
    evidence = pd.read_csv(out / f"{a.sample}.evidence.tsv", sep="\t", dtype={"id": str})
    corrections = pd.read_csv(out / f"{a.sample}.corrections.tsv", sep="\t", dtype={"id": str})
    default = w / "list" / f"{a.sample}.parents_as_a_witness.tsv"
    witness = Path(a.witness) if a.witness else (default if default.is_file() and a.long_run == "long" else None)

    def module(name: str):
        spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    sheet, the_list = module("evidence_sheet"), module("the_list")
    t = table(a.sample, points, evidence, pd.read_csv(witness, sep="\t", dtype={"name": str}) if witness else None,
              lambda contig, start, end: sheet.release_sequence(release_dir, contig, start, end + K, out), corrections)
    t.to_csv(out / f"{a.sample}.reads_at_every_place_asked.tsv", sep="\t", index=False, lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    g = by_group(t)
    g.insert(0, "sample", a.sample)
    g.to_csv(out / f"{a.sample}.reads_at_every_place_asked.by_group.tsv", sep="\t", index=False, lineterminator="\n")

    bam, regions = out / "reads_at_places.bam", sheet.fetched_regions(out / "reads_at_places.bam")

    def reads_at(contig: str, start: int, end: int):
        lo, hi = sheet.window(start, end, False)
        ref = sheet.release_sequence(release_dir, contig, lo, hi, out)
        if not ref or not sheet.holds(regions, contig, lo, lo + len(ref)):
            return lo, "", []
        return lo, ref, sheet.reads_over(bam, contig, lo, lo + len(ref), ref)

    h, by_run = held_by_part(a.sample, t, reads_at, sheet)
    if len(h):
        h["where"] = the_list.where_it_lies(Path(a.annot) if a.annot else None, h)
        for tool in ("flagger", "nucflag"):
            calls = the_list.calls_there(Path(a.qc), tool) if a.qc else None
            h[f"hprc_{tool}_calls_there"] = [the_list.labels_at(calls, c, s, e) for c, s, e in zip(h["contig"], h["start"], h["end"])] if a.qc else NOT_LOOKED
        h = h.sort_values(["what_it_is_taken_for", "contig", "position"], kind="stable")
    h.to_csv(out / f"{a.sample}.held_by_part_of_its_long_reads.tsv", sep="\t", index=False, lineterminator="\n")
    held_counts(h).to_csv(out / f"{a.sample}.held_by_part_of_its_long_reads.counts.tsv", sep="\t", index=False, lineterminator="\n")
    by_run.to_csv(out / f"{a.sample}.held_by_part_of_its_long_reads.by_sequencing_run.tsv", sep="\t", index=False, lineterminator="\n")
    read = int(pd.to_numeric(t.get("share_holding_the_releases_sequence", pd.Series(dtype=float)), errors="coerce").notna().sum())
    bases = h[h["what_it_is_taken_for"] == A_BASE] if len(h) else h
    print(f"{a.sample}: {len(t)} places asked in {a.long_run}; the long reads were counted at {read}; {len(bases)} bases at "
          f"{bases['place'].nunique() if len(bases) else 0} places that part of the cells behind the long reads carry; tables in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
