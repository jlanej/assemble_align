#!/usr/bin/env python3
"""The nanopore reads' answer at every place asked, beside the HiFi reads counted there: how far that answer can be relied on.

  nanopore_as_a_second_witness.py SAMPLE NANOPORE_DIR ASKED_DIR OUT_DIR [--support TABLE] [--chemistry NAME]

Added on 2026-12-22, after results of three pilot samples had been seen (HG00733, HG02818 and
NA19036). For those three the tables below were first made by hand; this script makes them, the
same way for every sample. What it gives was looked at afterwards: it is no declared number. It
makes no call and takes no place on or off the list.

Why. `nanopore_trial.py ask` gives every place of a run with long reads two answers, that of the
release's HiFi reads and that of its nanopore reads, by the package's rule. Whether a "not carried"
from nanopore reads can be relied on depends on their chemistry and on what lies around a place,
and the sample itself can say: at some places the release's sequence can be taken as real, because
a witness that shares no read with the release holds its k-mers there (a parent's short reads, or
every other assembly of the person that the table of witnesses holds: two of a named sample, one
of HG01258). At such places a "not carried" is the nanopore reads' failure, not the release's. The
script counts the nanopore reads' answers

  asked      at every place asked, by the HiFi reads' answer
  real       at places taken as real where the HiFi reads carry the k-mers: the rule tried on these reads
  thin       at places taken as real where the HiFi reads cannot say: the rule tried where it would be needed
  listed     at the listed wrong bases, at those in ordinary sequence, and at those with the fullest support
  part       at the places of each kind in the table of what only part of the long reads hold

each for every such place and by what lies around it (telomere repeats, a run of 8 or more of one
base, a short repeat of 12 bases or more, none of these), as `reads_at_every_place_asked.py` names
it. A kind of place for which the sample has no witness (no parents, no other assembly) has one
row that says so.

Reads NANOPORE_DIR/SAMPLE.nanopore_points.tsv (nanopore_trial.py), ASKED_DIR/SAMPLE.reads_at_every_place_asked.tsv
and, where it exists, ASKED_DIR/SAMPLE.held_by_part_of_its_long_reads.tsv (reads_at_every_place_asked.py,
run on the same run with long reads), and with --support the table SAMPLE.wrong_bases_by_their_support.tsv
(wrong_bases_by_their_support.py, of a list made from that run; a listed place is the place asked
that starts at the same base). Writes, into OUT_DIR:
  SAMPLE.nanopore_beside_the_reads_counted.tsv   a row a place: the read-by-read table with the nanopore reads' answer
  SAMPLE.nanopore_as_a_second_witness.tsv        a row a kind of place and what lies around: the nanopore reads' answers
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

ANSWERS = ["carried", "not_carried", "unclear"]
AROUND = ["none of these", "a short repeat of 12 bases or more", "a run of 8 or more of one base", "telomere repeats"]
NO_WITNESS = "no such witness for this sample"
HOLD = "hold them"
PLACE = ["contig", "start"]  # a listed place and the place asked are one where they start at one base: the scored run gives a place's end as
# its last k-mer's start, the run with long reads as that k-mer's last base, and no two places asked start at one base
COLUMNS = ["sample", "chemistry", "kind", "the_places", "witness", "around_it", "places", "nanopore_carried", "nanopore_not_carried", "nanopore_unclear",
           "without_a_nanopore_answer", "median_hifi_reads_over", "median_nanopore_reads_over"]


def beside(asked: pd.DataFrame, points: pd.DataFrame) -> pd.DataFrame:
    """The read-by-read table, a row a place, with the nanopore reads' answer and their number beside it."""
    n = points[["name", "kmers", "nanopore_reads", "nanopore_reads_over", "nanopore_kmers_carried"]].drop_duplicates("name")
    m = asked.merge(n, on="name", how="left")
    for c in ("the_parents_reads", "the_other_assemblies"):
        m[c] = m[c].astype("object").where(m[c].notna(), "") if c in m else ""
    return m


def rows_of(head: dict, g: pd.DataFrame) -> list[dict]:
    """The nanopore reads' answers at the places `g`: at all of them, and by what lies around them."""
    out = []
    for around in ["every"] + AROUND:
        x = g if around == "every" else g[g["around_it"] == around]
        if around != "every" and not len(x):
            continue
        a = x["nanopore_reads"]
        median = lambda c: float(pd.to_numeric(x[c], errors="coerce").median()) if pd.to_numeric(x[c], errors="coerce").notna().any() else ""  # noqa: E731
        out.append(head | {"witness": "asked", "around_it": around, "places": len(x), "nanopore_carried": int((a == "carried").sum()),
                           "nanopore_not_carried": int((a == "not_carried").sum()), "nanopore_unclear": int((a == "unclear").sum()),
                           "without_a_nanopore_answer": int((~a.isin(ANSWERS)).sum()),
                           "median_hifi_reads_over": median("long_reads_over_the_place"), "median_nanopore_reads_over": median("nanopore_reads_over")})
    return out


def counts(sample: str, chemistry: str, m: pd.DataFrame, support: pd.DataFrame | None = None, held: pd.DataFrame | None = None) -> pd.DataFrame:
    """A row a kind of place and what lies around it: how the nanopore reads answer there."""
    hifi, parents, others = m["the_run_with_long_reads_said"], m["the_parents_reads"], m["the_other_assemblies"]
    has = {"parents": (parents != "").any(), "others": (others != "").any()}
    kinds = [("asked", "every place asked at which the HiFi reads carry the release's k-mers", hifi == "carried", ()),
             ("asked", "every place asked at which the HiFi reads do not carry them", hifi == "not_carried", ()),
             ("asked", "every place asked at which the HiFi reads cannot say", hifi == "unclear", ()),
             ("real", "taken as real: the HiFi reads carry them and a parent's reads hold them", (hifi == "carried") & (parents == HOLD), ("parents",)),
             ("real", "taken as real: the HiFi reads carry them and the other assemblies hold them", (hifi == "carried") & (others == HOLD), ("others",)),
             ("real", "taken as real: the HiFi reads carry them, and a parent's reads and the other assemblies hold them",
              (hifi == "carried") & (parents == HOLD) & (others == HOLD), ("parents", "others")),
             ("thin", "taken as real where the HiFi reads cannot say: a parent's reads hold them", (hifi == "unclear") & (parents == HOLD), ("parents",)),
             ("thin", "taken as real where the HiFi reads cannot say: the other assemblies hold them", (hifi == "unclear") & (others == HOLD), ("others",))]
    rows = []
    for kind, words, chosen, needs in kinds:
        head = {"sample": sample, "chemistry": chemistry, "kind": kind, "the_places": words}
        if all(has[w] for w in needs):
            rows += rows_of(head, m[chosen])
        else:
            rows.append(head | {"witness": NO_WITNESS, "around_it": "every"})
    if support is not None:
        s = support.copy()
        s["start"] = pd.to_numeric(s["start"])
        s = s.merge(m.drop_duplicates(PLACE)[PLACE + ["around_it", "nanopore_reads", "nanopore_reads_over", "long_reads_over_the_place"]], on=PLACE, how="left",
                    suffixes=("_of_the_sheet", ""))
        for words, chosen in (("a listed wrong base", pd.Series(True, index=s.index)),
                              ("a listed wrong base in ordinary sequence", s["where"] == "none of these"),
                              ("a listed wrong base with the fullest support", s["passes_every_step_the_sample_has_a_witness_for"] == "yes")):
            rows += rows_of({"sample": sample, "chemistry": chemistry, "kind": "listed", "the_places": words}, s[chosen])
    if held is not None and len(held):
        for what in sorted(held["what_it_is_taken_for"].unique()):
            names = set(held.loc[held["what_it_is_taken_for"] == what, "place"])
            rows += rows_of({"sample": sample, "chemistry": chemistry, "kind": "part", "the_places": "a place with " + what}, m[m["name"].isin(names)])
    out = pd.DataFrame(rows).reindex(columns=COLUMNS)
    for c in COLUMNS[6:11]:
        out[c] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sample")
    ap.add_argument("nanopore_dir", type=Path)
    ap.add_argument("asked_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--support", type=Path, help="SAMPLE.wrong_bases_by_their_support.tsv of a list made from the same run with long reads")
    ap.add_argument("--chemistry", default="", help="the nanopore reads' chemistry, as the alignment's file name gives it (R1041, R941)")
    a = ap.parse_args()
    read = lambda path: pd.read_csv(path, sep="\t", dtype={"name": str, "place": str})  # noqa: E731
    asked, points = read(a.asked_dir / f"{a.sample}.reads_at_every_place_asked.tsv"), read(a.nanopore_dir / f"{a.sample}.nanopore_points.tsv")
    m = beside(asked, points)
    held_path = a.asked_dir / f"{a.sample}.held_by_part_of_its_long_reads.tsv"
    c = counts(a.sample, a.chemistry, m, read(a.support) if a.support else None, read(held_path) if held_path.exists() else None)
    a.out.mkdir(parents=True, exist_ok=True)
    m.to_csv(a.out / f"{a.sample}.nanopore_beside_the_reads_counted.tsv", sep="\t", index=False, lineterminator="\n")
    c.to_csv(a.out / f"{a.sample}.nanopore_as_a_second_witness.tsv", sep="\t", index=False, lineterminator="\n")
    both = m[m["the_run_with_long_reads_said"].isin(ANSWERS[:2]) & m["nanopore_reads"].isin(ANSWERS[:2])]
    same = int((both["the_run_with_long_reads_said"] == both["nanopore_reads"]).sum())
    print(f"{a.sample}: {len(m)} places, {int(m['nanopore_reads'].isin(ANSWERS).sum())} with a nanopore answer; where both kinds of read answer, "
          f"the same answer at {same} of {len(both)}; tables in {a.out}")
    for _, r in c[(c["kind"].isin(["real", "thin"])) & (c["around_it"] == "every") & (c["witness"] == "asked")].iterrows():
        print(f"  {r['the_places']}: {r['places']} places; nanopore carried {r['nanopore_carried']}, not carried {r['nanopore_not_carried']}, unclear {r['nanopore_unclear']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
