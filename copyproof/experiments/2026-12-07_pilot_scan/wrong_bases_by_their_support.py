#!/usr/bin/env python3
"""The listed wrong bases of a release, each with every witness the pilot has for it, and counted by how many agree.

  wrong_bases_by_their_support.py SAMPLE LIST_DIR EVIDENCE_DIR OUT_DIR

Added on 2026-12-21, after the results of the first pilot sample, HG00733, had been seen. The
steps below were chosen on that sample's tables. They are applied unchanged to every other sample,
and what the script gives was looked at afterwards: it is no declared number. It makes no call and
takes no place on or off the list.

Why. A wrong base is listed where no short read of the sample holds the release's k-mers and the
release's long reads do not hold them either. The pilot has more witnesses for such a place, each
in a column of its own in the list or the sheets' tables: where the place lies, what the parents'
reads hold, what other assemblies of the same person hold, how many long reads hold the release's
sequence, and whether the long reads agree on another version. This script puts them side by side,
a row a place, and counts the places step by step:

  listed     every listed wrong base
  ordinary   ... that lies in ordinary sequence: HPRC's annotation of the release names no satellite, no
             rDNA and no segmental duplication there, it is not between the satellites of a centromere,
             and it is not in telomere repeats (the list's `where` is "none of these")
  large      ... on a sequence of 10 Mb or more
  parents    ... of whose k-mers that no short read of the sample holds neither parent's reads hold any to speak of
  others     ... nor any other assembly of the same person
  agree      ... and at which nearly all long reads hold one other version at some position (a correction)

A sample that has no witness of a kind (no annotation fetched, no parents, no other assembly in its
scored run) skips that step, and the table says so: its last step is then reached on fewer
witnesses, and is not to be set beside that of a sample with all of them. A place for which a
witness the sample has was not asked (the list's column is empty there) does not pass that step.

Reads LIST_DIR/SAMPLE.not_supported_by_its_reads.tsv (the_list.py) and EVIDENCE_DIR/SAMPLE.evidence.tsv
and SAMPLE.corrections.tsv (evidence_sheet.py). Writes, into OUT_DIR:
  SAMPLE.wrong_bases_by_their_support.tsv          a row a listed wrong base, a column a witness
  SAMPLE.wrong_bases_by_their_support.counts.tsv   a row a step: the places that pass it and every step before it
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

NOT_LOOKED = "not looked at"  # the_list.py's word where a witness was not given to it
NEAR_AN_END = 10_000
STEPS = [("listed", "every listed wrong base"),
         ("ordinary", "in ordinary sequence: no satellite, rDNA or segmental duplication by HPRC's annotation, and no telomere repeats"),
         ("large", "on a sequence of 10 Mb or more"),
         ("parents", "neither parent's reads hold the release's k-mers there"),
         ("others", "no other assembly of the person holds them"),
         ("agree", "nearly all long reads hold one other version at a position there")]
NO_WITNESS = "no such witness for this sample"


def words(cell: str, opening: str) -> str:
    """What a witness column of the list says, without its numbers: 'hold them', 'do not hold them', ...; empty where it was not asked."""
    return cell[len(opening):].split(":")[0].strip() if isinstance(cell, str) and cell.startswith(opening) else ""


def places(sample: str, listed: pd.DataFrame, evidence: pd.DataFrame, corrections: pd.DataFrame) -> pd.DataFrame:
    """A row a listed wrong base, a column a witness, and a column a step ('yes', 'no' or NO_WITNESS)."""
    t = listed[(listed["class"] == "BASE_ERROR") & (listed["listed"] == "yes") & (listed["a_change_in_part_of_the_cells"] == "no")].copy()
    e = evidence.drop_duplicates(["run", "id"]).set_index(["run", "id"])
    nearly = corrections[corrections["how_many"] == "nearly all"].groupby(["run", "id"]).size()
    key = list(zip(t["run"], t["id"]))
    number = lambda column: [int(e.at[k, column]) if k in e.index and str(e.at[k, column]) not in ("", "nan") else "" for k in key]  # noqa: E731
    out = pd.DataFrame({
        "sample": sample, "run": t["run"].to_numpy(), "id": t["id"].to_numpy(), "contig": t["contig"].to_numpy(), "start": t["start"].to_numpy(),
        "end": t["end"].to_numpy(), "group": t["group"].to_numpy(), "found_by": t["found_by"].to_numpy(), "where": t["where"].to_numpy(),
        "size_of_its_sequence": t["size_of_its_sequence"].to_numpy(),
        "bases_to_the_end_of_its_sequence": pd.to_numeric(t["bases_to_the_end_of_its_sequence"]).to_numpy(),
        "the_parents_reads": [words(x, "the parents' reads ") for x in t["the_parents_reads_there"]],
        "the_other_assemblies": [words(x, "the other assemblies ") for x in t["the_other_assemblies_there"]],
        "long_reads_over_the_place": number("long_reads_over_the_place"),
        "long_reads_holding_the_releases_sequence": number("reading_the_releases_sequence"),
        "positions_at_which_nearly_all_long_reads_hold_another_version": [int(nearly.get(k, 0)) for k in key],
        "at_a_flagger_call": [NOT_LOOKED if x == NOT_LOOKED else ("yes" if x else "no") for x in t["hprc_flagger_calls_there"]],
        "at_a_nucflag_call": [NOT_LOOKED if x == NOT_LOOKED else ("yes" if x else "no") for x in t["hprc_nucflag_calls_there"]]})
    has = {"ordinary": (t["where"] != NOT_LOOKED).any(), "parents": (out["the_parents_reads"] != "").any(), "others": (out["the_other_assemblies"] != "").any()}
    passes = {"listed": pd.Series(True, index=out.index),
              "ordinary": out["where"] == "none of these",
              "large": out["size_of_its_sequence"] == "10 Mb or more",
              "parents": out["the_parents_reads"] == "do not hold them",
              "others": out["the_other_assemblies"] == "do not hold them",
              "agree": out["positions_at_which_nearly_all_long_reads_hold_another_version"] > 0}
    every = pd.Series(True, index=out.index)
    for step, _ in STEPS:
        if has.get(step, True):
            out[step] = passes[step].map({True: "yes", False: "no"})
            every &= passes[step]
        else:
            out[step] = NO_WITNESS
    out["passes_every_step_the_sample_has_a_witness_for"] = every.map({True: "yes", False: "no"})
    return out


def counts(p: pd.DataFrame) -> pd.DataFrame:
    """A row a step: the places that pass it and every step before it, and what the long reads and HPRC's calls say of them."""
    sample = p["sample"].iloc[0] if len(p) else ""
    rows, still = [], pd.Series(True, index=p.index)
    for step, in_words in STEPS:
        if len(p) and (p[step] == NO_WITNESS).all():
            rows.append({"sample": sample, "step": step, "in_words": in_words, "witness": NO_WITNESS})
            continue
        still = still & (p[step] == "yes")
        g = p[still]
        holds = pd.to_numeric(g["long_reads_holding_the_releases_sequence"], errors="coerce")
        over = pd.to_numeric(g["long_reads_over_the_place"], errors="coerce")
        row = {"sample": sample, "step": step, "in_words": in_words, "witness": "asked", "places": len(g), "groups": g["group"].nunique(),
               "no_long_read_holds_the_releases_sequence": int((holds == 0).sum()), "one_long_read_does": int((holds == 1).sum()),
               "two_or_more_do": int((holds >= 2).sum()), "median_long_reads_over_the_place": float(over.median()) if over.notna().any() else "",
               "within_10_kb_of_the_end_of_their_sequence": int((g["bases_to_the_end_of_its_sequence"] < NEAR_AN_END).sum()),
               "positions_at_which_nearly_all_long_reads_hold_another_version": int(g["positions_at_which_nearly_all_long_reads_hold_another_version"].sum())}
        if len(g) and (g["at_a_flagger_call"] != NOT_LOOKED).any():
            row |= {"at_no_call_of_hprc": int(((g["at_a_flagger_call"] == "no") & (g["at_a_nucflag_call"] == "no")).sum()),
                    "at_a_nucflag_call_and_no_flagger_call": int(((g["at_a_flagger_call"] == "no") & (g["at_a_nucflag_call"] == "yes")).sum()),
                    "at_a_flagger_call": int((g["at_a_flagger_call"] == "yes").sum())}
        rows.append(row)
    columns = ["sample", "step", "in_words", "witness", "places", "groups", "no_long_read_holds_the_releases_sequence", "one_long_read_does", "two_or_more_do",
               "median_long_reads_over_the_place", "within_10_kb_of_the_end_of_their_sequence", "positions_at_which_nearly_all_long_reads_hold_another_version",
               "at_no_call_of_hprc", "at_a_nucflag_call_and_no_flagger_call", "at_a_flagger_call"]
    out = pd.DataFrame(rows).reindex(columns=columns)
    for c in columns[4:]:
        if c != "median_long_reads_over_the_place":
            out[c] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
    return out


def main() -> int:
    if len(sys.argv) != 5:
        print(__doc__)
        return 2
    sample, list_dir, evidence_dir, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    read = lambda path: pd.read_csv(path, sep="\t", dtype=str).fillna("")  # noqa: E731
    p = places(sample, read(list_dir / f"{sample}.not_supported_by_its_reads.tsv"), read(evidence_dir / f"{sample}.evidence.tsv"),
               read(evidence_dir / f"{sample}.corrections.tsv"))
    out.mkdir(parents=True, exist_ok=True)
    p.to_csv(out / f"{sample}.wrong_bases_by_their_support.tsv", sep="\t", index=False, lineterminator="\n")
    c = counts(p)
    c.to_csv(out / f"{sample}.wrong_bases_by_their_support.counts.tsv", sep="\t", index=False, lineterminator="\n")
    last = c[c["witness"] == "asked"].iloc[-1] if len(c[c["witness"] == "asked"]) else None
    skipped = [s for s, w in zip(c["step"], c["witness"]) if w == NO_WITNESS]
    print(f"{sample}: {len(p)} listed wrong bases; {int(last['places']) if last is not None else 0} pass every step"
          + (f" (no witness for: {', '.join(skipped)})" if skipped else "") + f"; tables in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
