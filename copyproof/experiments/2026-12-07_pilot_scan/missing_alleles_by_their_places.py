#!/usr/bin/env python3
"""The listed missing alleles of a release, an allele a row, with what the long reads hold at each place it is named at.

  missing_alleles_by_their_places.py SAMPLE LIST.tsv CORRECTIONS.tsv OUT_DIR

Added on 2026-12-22, after the results of all five samples of part 1 had been seen and after a
review of the method (PREREGISTRATION.md, section 7). It makes no call and takes no place on or off
the list: it counts faults of the list as it stands, so that the record can name them.

Why. `the_list.py` lists a missing allele by the place: at every place where a long read holds it.
An allele is named at up to two places, one on each haplotype, because the short reads cannot say
which haplotype lacks it. The review found three things that a reader of the list is not told.

  1. The list's rows are places, not alleles: an allele that is listed at two places is two rows.
  2. At many rows more long reads hold the release's sequence than the allele. Such a row points at
     a place where the release is what most of its reads hold; if the allele is missing, it is
     missing at its other place, or it is no error of the release.
  3. Many alleles are held by long reads at one of their places only, and there the long reads are
     split: two or more hold the allele and two or more the release's sequence. An error of the
     release at that place would leave no long read for the release's sequence there, or a few
     that belong to the other haplotype. Reads of one haplotype that are split in two fit a change
     that part of the cells carry, or reads of another copy of the sequence that are placed here.
     The package labels a change in part of the cells from the parents' reads, so a sample without
     parents has no such label: most of the listed alleles of NA19036 have this pattern. The
     pattern proves no cause, and the counts say how the long reads at that place are split:
     nearly all, about half or a minority of them for the allele.

A fourth fault is in the rows themselves. The row of a missing allele is the gap between the two
flanks of the reads that hold the allele (the package, `missing.py`), and it can lie on the base
beside the base in question. The table of corrections (`evidence_sheet.py`) has the base itself, as
the long reads' alignment shows it: this script counts, for every exchanged base written for a
listed place of a missing allele, where it lies by the row.

The counts of the long reads are the list's own (`the_long_reads_here`, from the declared check's
table of placements): the long reads over the place, those that hold the allele and those that
hold the release's sequence, and the group the check sorts the place into (nearly all, about half
or a minority of the long reads hold the allele; no long read holds it; too few reads to say).

Writes, into OUT_DIR:
  SAMPLE.missing_alleles_by_their_places.tsv         a row an allele that is listed at one place at least: every place it is
                                                     named at with its long reads, and what the places show together
  SAMPLE.missing_alleles_by_their_places.counts.tsv  the counts of the four faults
"""

from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE_SAYS = re.compile(r"^(.*?): of (\d+) long reads over the place, (\d+) hold the allele and (\d+) the release's sequence$")
NEARLY_ALL, ABOUT_HALF, A_MINORITY = "nearly all do", "about half do", "a minority do"
SPLIT = "held at one place only, and there the long reads are split"
NONE_FOR_THE_RELEASE = "at a listed place nearly all long reads hold it and none the release's sequence"
INSIDE, BEFORE, AT_END, FURTHER = "inside the row", "on the base before the row's start", "on the base at the row's end", "further from the row"
TWO = 2  # long reads: the engine keeps a k-mer that it met in one long read as absent, and one read may be a chance error


def places_of_alleles(t: pd.DataFrame) -> pd.DataFrame:
    """Every row of the list for a missing allele, with the numbers of its sentence on the long reads at the place."""
    a = t[t["class"] == "MISSING_ALLELE"].copy()
    said = [HERE_SAYS.match(x) for x in a["the_long_reads_here"]]
    if not all(said):
        raise SystemExit("a row of a missing allele does not say what the long reads at its place hold")
    a["group"] = [m.group(1) for m in said]
    for col, n in (("over", 2), ("hold_it", 3), ("hold_the_releases", 4)):
        a[col] = [int(m.group(n)) for m in said]
    a["start"], a["end"] = a["start"].astype(int), a["end"].astype(int)
    a["is_listed"] = (a["listed"] == "yes") & (a["a_change_in_part_of_the_cells"] == "no")
    return a


def by_allele(a: pd.DataFrame) -> pd.DataFrame:
    """A row an allele that is listed at one place at least."""
    rows = []
    for event, g in a.groupby("event", sort=False):
        listed = g[g["is_listed"]]
        if not len(listed):
            continue
        g = g.sort_values(["hold_it", "is_listed"], ascending=False, kind="stable")  # the place at which most long reads hold it first
        split = g[(g["hold_it"] >= TWO) & (g["hold_the_releases"] >= TWO)]
        is_split = len(split) == 1 and int((g["hold_it"] >= 1).sum()) == 1
        none = bool(((listed["group"] == NEARLY_ALL) & (listed["hold_the_releases"] == 0)).any())
        rows.append({"sample": g["sample"].iloc[0], "allele": event, "places_named": len(g), "places_listed": len(listed),
                     "its_places": "; ".join(f"{c}:{s + 1}-{e}" for c, s, e in zip(g["contig"], g["start"], g["end"])),
                     "their_rows": "; ".join(f"{r}:{i}" for r, i in zip(g["run"], g["id"])),
                     "listed_there": "; ".join("yes" if x else "no" for x in g["is_listed"]),
                     "long_reads_over_each": "; ".join(map(str, g["over"])), "holding_the_allele": "; ".join(map(str, g["hold_it"])),
                     "holding_the_releases_sequence": "; ".join(map(str, g["hold_the_releases"])), "the_checks_group_at_each": "; ".join(g["group"]),
                     "more_long_reads_hold_the_releases_sequence_at_every_listed_place": "yes" if (listed["hold_the_releases"] > listed["hold_it"]).all() else "no",
                     "listed_only_where_a_minority_of_the_long_reads_hold_it": "yes" if (listed["group"] == A_MINORITY).all() else "no",
                     "what_its_places_show": NONE_FOR_THE_RELEASE if none else SPLIT if is_split else ""})
    return pd.DataFrame(rows)


def where_the_base_lies(a: pd.DataFrame, corrections: pd.DataFrame) -> Counter:
    """For every exchanged base that the sheets wrote for a listed place of a missing allele: where it lies by the row.
    A correction's position counts from 1; a row's start counts from 0 and its end is left out."""
    row = {(r, i): (c, s, e) for r, i, c, s, e in zip(a.loc[a["is_listed"], "run"], a.loc[a["is_listed"], "id"], a.loc[a["is_listed"], "contig"],
                                                       a.loc[a["is_listed"], "start"], a.loc[a["is_listed"], "end"])}
    out = Counter()
    for c in corrections[(corrections["class"] == "MISSING_ALLELE") & (corrections["change"] == "another base")].to_dict("records"):
        at = row.get((c["run"], c["id"]))
        if at is None or at[0] != c["contig"]:
            continue
        base, (_, start, end) = int(c["position"]) - 1, at
        out[INSIDE if start <= base < end else BEFORE if base == start - 1 else AT_END if base == end else FURTHER] += 1
    return out


def counts(sample: str, a: pd.DataFrame, alleles: pd.DataFrame, bases: Counter) -> pd.DataFrame:
    listed = a[a["is_listed"]]
    split = alleles[alleles["what_its_places_show"] == SPLIT]
    at_that_place = split["the_checks_group_at_each"].map(lambda groups: groups.split("; ")[0])  # the place at which long reads hold it comes first
    n_rows, n_alleles, n_bases = len(listed), len(alleles), sum(bases.values())
    rows = [("places listed for a missing allele", n_rows, ""),
            ("alleles that these places stand for", n_alleles, ""),
            ("alleles listed at two places", int((alleles["places_listed"] == 2).sum()), n_alleles),
            ("listed places at which nearly all long reads hold the allele", int((listed["group"] == NEARLY_ALL).sum()), n_rows),
            ("listed places at which about half of the long reads hold the allele", int((listed["group"] == ABOUT_HALF).sum()), n_rows),
            ("listed places at which a minority of the long reads hold the allele", int((listed["group"] == A_MINORITY).sum()), n_rows),
            ("listed places at which more long reads hold the release's sequence than the allele", int((listed["hold_the_releases"] > listed["hold_it"]).sum()), n_rows),
            ("alleles listed only where a minority of the long reads hold them", int((alleles["listed_only_where_a_minority_of_the_long_reads_hold_it"] == "yes").sum()), n_alleles),
            ("alleles at whose every listed place more long reads hold the release's sequence than the allele",
             int((alleles["more_long_reads_hold_the_releases_sequence_at_every_listed_place"] == "yes").sum()), n_alleles),
            ("alleles held by long reads at one place only, where 2 or more hold the allele and 2 or more the release's sequence", len(split), n_alleles),
            ("... of them named at one place only", int((split["places_named"] == 1).sum()), len(split)),
            ("... of them with nearly all long reads at that place holding the allele", int((at_that_place == NEARLY_ALL).sum()), len(split)),
            ("... of them with about half", int((at_that_place == ABOUT_HALF).sum()), len(split)),
            ("... of them with a minority", int((at_that_place == A_MINORITY).sum()), len(split)),
            ("listed places at which nearly all long reads hold the allele, of alleles with that pattern",
             int(((listed["group"] == NEARLY_ALL) & listed["event"].isin(set(split["allele"]))).sum()), int((listed["group"] == NEARLY_ALL).sum())),
            ("alleles with a listed place at which nearly all long reads hold the allele and none the release's sequence",
             int((alleles["what_its_places_show"] == NONE_FOR_THE_RELEASE).sum()), n_alleles),
            ("exchanged bases that the sheets wrote for these places", n_bases, "")]
    rows += [(f"... {where}", bases[where], n_bases) for where in (INSIDE, BEFORE, AT_END, FURTHER)]
    return pd.DataFrame([{"sample": sample, "what": w, "n": n, "of": of} for w, n, of in rows])


def main() -> int:
    if len(sys.argv) != 5:
        print(__doc__)
        return 2
    sample, out = sys.argv[1], Path(sys.argv[4])
    t = pd.read_csv(sys.argv[2], sep="\t", dtype=str, keep_default_na=False)
    cor = pd.read_csv(sys.argv[3], sep="\t", dtype=str, keep_default_na=False)
    a = places_of_alleles(t)
    alleles = by_allele(a)
    out.mkdir(parents=True, exist_ok=True)
    alleles.to_csv(out / f"{sample}.missing_alleles_by_their_places.tsv", sep="\t", index=False)
    c = counts(sample, a, alleles, where_the_base_lies(a, cor))
    c.to_csv(out / f"{sample}.missing_alleles_by_their_places.counts.tsv", sep="\t", index=False)
    said = c.set_index("what")["n"]
    print(f"{sample}: {said.iloc[1]} alleles at {said.iloc[0]} listed places; held at one place only with the long reads split there: {said.iloc[9]}; "
          f"with a place where no long read holds the release's sequence: {said.iloc[15]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
