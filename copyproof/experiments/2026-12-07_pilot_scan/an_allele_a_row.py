#!/usr/bin/env python3
"""The list of a release once more, with a missing allele as one row.

  an_allele_a_row.py SAMPLE LIST.tsv CORRECTIONS.tsv OUT_DIR [--qc QC_DIR]

Added on 2026-12-24, after the results of the five samples of part 1 and after their record
(PREREGISTRATION.md, section 7, the entry of that day, which was written before a row was made by
this script). It reads the first list of a sample (`the_list.py`, as the step `counted` of
`after_a_sample.py` left it) and the table of corrections of its sheets (`evidence_sheet.py`), and
no read. The first list is not changed: the new one goes into a folder of its own, and the script
refuses to write into the folder of the first.

Why. `the_list.py` lists a missing allele by the place, at every place where a long read holds it,
and takes the place from the gap between the flanks of the reads that hold the allele. The record
of part 1 counts what that does ("Known faults of the lists"; `missing_alleles_by_their_places.py`).
The 1,522 listed rows of five samples are 959 alleles. At 648 rows more long reads hold the
release's sequence than the allele. 240 alleles are held by long reads at one place only, where the
long reads are split between the allele and the release's sequence. And a row can lie one base
beside its base.

An allele a row. An allele is the rows of the first list's table that carry one allele's number
(`event`), listed or not. Its row lies at one of its places: among the places where the first list
has it as listed, the one at which the long reads hold it most strongly. That goes by the group of
the declared check at the place (nearly all of the long reads hold the allele, before about half,
before a minority), then by the number of long reads that hold the allele, then by the fewer that
hold the release's sequence, then by the order of the first list's table. The other places are
named in the row (`other_rows_of_the_event`), each with what the long reads hold there, and
`in_plain_words` says when long reads hold the allele at more places than one.

Its position. The sheet of a place writes every position of the stretch drawn at which a quarter
or more of the long reads, and two at least, hold something else than the release (the table of
corrections). The allele's positions are those that the sheet of the row's place wrote in the
first list's row or on the base before or after it, and the new row runs from the first of them to
the last. Where the sheet wrote positions only further away, none is taken: the first list's row
stands, and the table of alleles names them with their distance. The aligner may put a change of
length in a repeat some bases aside, and a change that lies apart may be another one. Where the
sheet wrote no position, the first list's row stands as well. `position_from` says which of the
three it is.

Where an allele goes, by the first of these that holds:

  1. No place of it is listed in the first list: it stays out, with the first list's reason.
  2. Every place where the first list has it as listed carries the label `part_of_cells`: beside
     the list as before, now once.
  3. The pattern: over all the places it is named at, long reads hold it at one place only, and
     there two or more hold the allele and two or more the release's sequence. Not in the list. It
     is written to a table of its own, with how the long reads there are split, and its positions
     are taken out of the table of corrections. The pattern proves no cause: it fits a change that
     part of the cells carry and reads of another copy of the sequence, and, where nearly all long
     reads hold the allele, an error of the release as well.
  4. At every place where it is listed, a minority of the long reads hold it: not in the list.
  5. Otherwise it is in the list, once.

Every row of another kind is the first list's row, unchanged but for `group`, which is counted
over the places of the new list. The first list holds HPRC's calls by overlap with the row, so at
an allele's row they are read again at its new position, from the two files that the first list
read (--qc).

The table of corrections anew. A position is left out when every row of the first list that names
it is a place of an allele with the pattern. Every other position stays. Where a place of an
allele names it, it says which allele, whether its place is the place of that allele's row and
whether it is taken as the allele's position; a position at another place of an allele does not
count as listed. A position that several rows name is written under the first of them that the new
list lists.

Positions. `start` and `end` count from 0 and leave the end out, as in the first list. A
correction's `position` and `to`, and every position in words, count from 1 and include the end.

Writes, into OUT_DIR:
  SAMPLE.not_supported_by_its_reads.tsv, .bed  the new list: the first list's columns, and `position_from`
  SAMPLE.counts.tsv, SAMPLE.where.tsv          its counts, by the first list's own functions
  SAMPLE.missing_alleles.tsv                   an allele a row: where it goes, its position, every place it is named at
  SAMPLE.missing_alleles.set_apart.tsv         the alleles with the pattern, a table of their own
  SAMPLE.missing_alleles.counts.tsv            the counts of all this
  SAMPLE.corrections.tsv                       the table of corrections anew
"""

from __future__ import annotations

import argparse
import importlib.util
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"pilot_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


L, M = _load("the_list"), _load("missing_alleles_by_their_places")  # the first list's columns and counts; the pattern as it was counted

RANK = {M.NEARLY_ALL: 3, M.ABOUT_HALF: 2, M.A_MINORITY: 1}  # how strongly the long reads at a place hold the allele: the check's groups
IN_THE_LIST = "in the list"
LABELLED = "beside the list: labelled as carried by part of the cells"
PATTERN = "a table of its own: long reads hold it at one place only, and there they are split between the allele and the release's sequence"
A_MINORITY_ONLY = "not in the list: a minority of the long reads hold it at every place where the first list lists it"
NOT_LISTED = "not in the list: the first list lists no place of it"
GOES = [IN_THE_LIST, PATTERN, A_MINORITY_ONLY, LABELLED, NOT_LISTED]
NO_PATTERN = "no: long reads hold the allele at one place only, and there they are split between the allele and the release's sequence"
NO_MINORITY = "no: a minority of the long reads hold the allele at every place where the first list lists it"
ANOTHER_PLACE = "no: the allele's row is at another of its places"
AT_MORE_PLACES = ": long reads hold it at this place and at another that is named"
FROM_THE_SHEET = "the sheet of the place"
FURTHER_ONLY = "the first list's row: the sheet wrote positions further away only"
NO_POSITION = "the first list's row: the sheet wrote no position"
COLUMNS = L.COLUMNS + ["position_from"]
NUMBERS = ["start", "end", "bases", "bases_of_its_sequence", "bases_to_the_end_of_its_sequence"]  # the columns that the first list's counts add up or compare
OF_A_CORRECTION = ["change", "the_release_has", "the_reads_have", "reads_with_it", "reads_with_the_releases", "reads_there", "how_many"]
ALLELES = (["sample", "allele", "where_it_goes", "contig", "start", "end", "run", "id", "position_from", "the_first_lists_row", "positions"] + OF_A_CORRECTION
           + ["positions_not_taken", "the_long_reads_at_its_row", "places_named", "places_listed_in_the_first_list", "places_where_long_reads_hold_it",
              "its_places", "their_rows", "listed_there_in_the_first_list", "long_reads_over_each", "holding_the_allele", "holding_the_releases_sequence",
              "the_checks_group_at_each", "more_long_reads_hold_the_releases_sequence_at_every_listed_place",
              "listed_only_where_a_minority_of_the_long_reads_hold_it", "what_its_places_show"])
MORE_OF_A_CORRECTION = ["allele", "at_the_place_of_the_alleles_row", "taken_as_the_alleles_position"]


def typed(t: pd.DataFrame) -> pd.DataFrame:
    """A list as it was read, every field a text, with its numbers as numbers: what the first list's counts are made from."""
    return t.astype({c: int for c in NUMBERS})


def groups(t: pd.DataFrame, sample: str) -> pd.Series:
    """Places under 10 kb apart are one group, over the places that are listed: as `the_list.py` numbers them."""
    out = pd.Series("", index=t.index, dtype=object)
    listed = t[(t["listed"] == "yes") & (t["a_change_in_part_of_the_cells"] == "no")]
    n, last = 0, None
    for i in listed.assign(s=listed["start"].astype(int), e=listed["end"].astype(int)).sort_values(["contig", "s", "e"], kind="stable").index:
        contig, start, end = t.at[i, "contig"], int(t.at[i, "start"]), int(t.at[i, "end"])
        if last is None or contig != last[0] or start - last[1] >= L.GROUP:
            n, last = n + 1, (contig, end)
        else:
            last = (last[0], max(last[1], end))
        out[i] = f"{sample}.g{n:04d}"
    return out


def places(first: pd.DataFrame) -> pd.DataFrame:
    """Every row of the first list for a missing allele, with the numbers of its sentence on the long reads at the place."""
    a = M.places_of_alleles(first)
    if (a["event"] == "").any():
        raise SystemExit("a row of a missing allele does not say which allele it is a place of")
    a["order"] = a.index  # where the row stands in the first list's table
    a["yes"] = a["listed"] == "yes"
    a["rank"] = a["group"].map(RANK).fillna(0).astype(int)
    return a


def by_strength(g: pd.DataFrame) -> pd.DataFrame:
    """The places of an allele, the one at which the long reads hold it most strongly first."""
    return g.sort_values(["rank", "hold_it", "hold_the_releases", "order"], ascending=[False, False, True, True], kind="stable")


def where_it_goes(g: pd.DataFrame) -> str:
    """Of the five, the first that holds for an allele with the places `g`."""
    yes, own, held = g[g["yes"]], g[g["is_listed"]], g[g["hold_it"] >= 1]
    if not len(yes):
        return NOT_LISTED
    if not len(own):
        return LABELLED
    if len(held) == 1 and int(held["hold_it"].iloc[0]) >= M.TWO and int(held["hold_the_releases"].iloc[0]) >= M.TWO:
        return PATTERN
    if (own["group"] == M.A_MINORITY).all():
        return A_MINORITY_ONLY
    return IN_THE_LIST


def named_by(corrections: pd.DataFrame) -> dict[tuple[str, str], list[int]]:
    """For every row of the first list, by run and id: the positions of the table of corrections that it names, by their line."""
    out: dict[tuple[str, str], list[int]] = {}
    for n, c in enumerate(corrections.to_dict("records")):
        for key in names_of(c):
            out.setdefault(key, []).append(n)
    return out


def names_of(c: dict) -> list[tuple[str, str]]:
    """The rows of the first list that name a position: the one it is written under, and the others."""
    return [(c["run"], c["id"])] + [tuple(x.split(":", 1)) for x in c["also_named_by"].split("; ") if x]


def away(c: dict, start: int, end: int) -> str:
    """How far a position lies from a row that it is neither in nor beside. The row's first base is start + 1, its last is end."""
    position, to = int(c["position"]), int(c["to"])
    n, side = (position - end, "after") if position > end else (start + 1 - to, "before")
    return f"{n} bases {side} the row"


def in_words(c: dict) -> str:
    position, to = int(c["position"]), int(c["to"])
    return f"{position}" if to == position else f"{position}-{to}"


def remake(sample: str, first: pd.DataFrame, corrections: pd.DataFrame, qc: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The new list, the table of alleles, the table of corrections anew and the counts."""
    if list(first.columns) != L.COLUMNS:
        raise SystemExit("LIST.tsv does not have the columns of a first list (the_list.py)")
    if not (groups(first, sample) == first["group"]).all():
        raise SystemExit("the groups of LIST.tsv are not those that the_list.py numbers: is SAMPLE its sample?")
    looked = bool((first["hprc_flagger_calls_there"] != L.NOT_LOOKED).any())
    if looked != (qc is not None):
        raise SystemExit("the first list holds HPRC's calls: give --qc, the folder it read them from" if looked else
                         "the first list did not read HPRC's calls: --qc is not taken")
    calls = {tool: L.calls_there(qc, tool) for tool in ("flagger", "nucflag")} if qc is not None else {}
    cor = corrections.to_dict("records")
    names = named_by(corrections)
    a = places(first)
    row_of = dict(zip(zip(first["run"], first["id"]), first.to_dict("records")))
    of_place: dict[tuple[str, str], dict] = {}  # for every place of an allele: its allele, where that goes, and whether the allele's row is here
    taken_lines: set[int] = set()
    new_rows, table = [], []
    for event, g in a.groupby("event", sort=False):
        goes = where_it_goes(g)
        yes, own = g[g["yes"]], g[g["is_listed"]]
        g = by_strength(g)
        at = by_strength(own if len(own) else yes if len(yes) else g).iloc[0]  # the place of the allele's row
        g = pd.concat([g[g["order"] == at["order"]], g[g["order"] != at["order"]]])  # ... first, then the others by the same order
        key = (at["run"], at["id"])
        r = dict(row_of[key])
        start, end = int(at["start"]), int(at["end"])
        there = [n for n in names.get(key, []) if cor[n]["contig"] == at["contig"]]
        there.sort(key=lambda n: (int(cor[n]["position"]), int(cor[n]["to"])))
        taken = [n for n in there if int(cor[n]["to"]) >= start and int(cor[n]["position"]) <= end + 1]  # in the row, or on the base before or after it
        others = [n for n in there if n not in taken]
        taken_lines.update(taken)
        new_start, new_end = (min(int(cor[n]["position"]) for n in taken) - 1, max(int(cor[n]["to"]) for n in taken)) if taken else (start, end)
        position_from = FROM_THE_SHEET if taken else FURTHER_ONLY if others else NO_POSITION
        held = int((g["hold_it"] >= 1).sum())
        length = int(r["bases_of_its_sequence"])
        elsewhere = g.iloc[1:]
        r.update({"start": str(new_start), "end": str(new_end), "bases": str(new_end - new_start),
                  "the_whole_of_its_sequence": "yes" if new_end - new_start >= L.WHOLE * length else "",
                  "bases_to_the_end_of_its_sequence": str(max(0, min(new_start, length - new_end))),
                  "in_plain_words": r["in_plain_words"] + (AT_MORE_PLACES if held >= 2 else ""),
                  "other_rows_of_the_event": "; ".join(f"{i} ({role}) {c}:{s + 1}-{e}: {said}" for i, role, c, s, e, said in zip(
                      elsewhere["id"], elsewhere["role"], elsewhere["contig"], elsewhere["start"], elsewhere["end"], elsewhere["the_long_reads_here"])),
                  "listed": {IN_THE_LIST: "yes", LABELLED: "yes", PATTERN: NO_PATTERN, A_MINORITY_ONLY: NO_MINORITY}.get(goes, r["listed"]),
                  "place_for_a_genome_browser": f"{at['contig']}:{max(1, new_start - 49)}-{new_end + 50}", "position_from": position_from,
                  "_order": int(at["order"])})
        for tool, there_ in calls.items():
            said = L.labels_at(there_, at["contig"], new_start, new_end)
            if (new_start, new_end) == (start, end) and said != r[f"hprc_{tool}_calls_there"]:
                raise SystemExit(f"the {tool} calls in --qc are not those that the first list read ({at['contig']}:{start + 1}-{end})")
            r[f"hprc_{tool}_calls_there"] = said
        new_rows.append(r)
        for run, i, is_the_row in zip(g["run"], g["id"], g["order"] == at["order"]):
            of_place[(run, i)] = {"allele": event, "goes": goes, "the_row_is_here": bool(is_the_row), "listed": r["listed"],
                                  "a_change_in_part_of_the_cells": r["a_change_in_part_of_the_cells"]}
        listed = g[g["is_listed"]]
        none = bool(((listed["group"] == M.NEARLY_ALL) & (listed["hold_the_releases"] == 0)).any())
        split = len(g[g["hold_it"] >= 1]) == 1 and len(g[(g["hold_it"] >= M.TWO) & (g["hold_the_releases"] >= M.TWO)]) == 1
        table.append({"sample": sample, "allele": event, "where_it_goes": goes, "contig": at["contig"], "start": new_start, "end": new_end, "run": at["run"],
                      "id": at["id"], "position_from": position_from, "the_first_lists_row": f"{at['contig']}:{start + 1}-{end}",
                      "positions": "; ".join(in_words(cor[n]) for n in taken), **{c: "; ".join(str(cor[n][c]) for n in taken) for c in OF_A_CORRECTION},
                      "positions_not_taken": "; ".join(f"{in_words(cor[n])} {cor[n]['change']}, {away(cor[n], start, end)}" for n in others),
                      "the_long_reads_at_its_row": at["the_long_reads_here"], "places_named": len(g), "places_listed_in_the_first_list": len(listed),
                      "places_where_long_reads_hold_it": held,
                      "its_places": "; ".join(f"{c}:{s + 1}-{e}" for c, s, e in zip(g["contig"], g["start"], g["end"])),
                      "their_rows": "; ".join(f"{run}:{i}" for run, i in zip(g["run"], g["id"])),
                      "listed_there_in_the_first_list": "; ".join("yes" if own_ else "beside the list" if yes_ else "no" for own_, yes_ in zip(g["is_listed"], g["yes"])),
                      "long_reads_over_each": "; ".join(map(str, g["over"])), "holding_the_allele": "; ".join(map(str, g["hold_it"])),
                      "holding_the_releases_sequence": "; ".join(map(str, g["hold_the_releases"])), "the_checks_group_at_each": "; ".join(g["group"]),
                      "more_long_reads_hold_the_releases_sequence_at_every_listed_place":
                          ("yes" if (listed["hold_the_releases"] > listed["hold_it"]).all() else "no") if len(listed) else "",
                      "listed_only_where_a_minority_of_the_long_reads_hold_it": ("yes" if (listed["group"] == M.A_MINORITY).all() else "no") if len(listed) else "",
                      "what_its_places_show": (M.NONE_FOR_THE_RELEASE if none else M.SPLIT if split else "") if len(listed) else ""})
    alleles = pd.DataFrame(table, columns=ALLELES)

    # the new list: every other row as the first list has it, and an allele once; the groups are counted anew
    rest = first[first["class"] != "MISSING_ALLELE"].assign(position_from="")
    rest["_order"] = rest.index  # where the row stands in the first list's table; an allele's row stands where its place stood
    new = pd.concat([rest, pd.DataFrame(new_rows, columns=COLUMNS + ["_order"])], ignore_index=True)
    new["_start"], new["_end"] = new["start"].astype(int), new["end"].astype(int)
    new = new.sort_values(["a_change_in_part_of_the_cells", "contig", "_start", "_end", "_order"], kind="stable").reset_index(drop=True)[COLUMNS]
    new["group"] = groups(new, sample)

    # the table of corrections anew
    in_the_new = {(run, i) for run, i, listed, cells in zip(new["run"], new["id"], new["listed"], new["a_change_in_part_of_the_cells"])
                  if listed == "yes" and cells == "no"}
    kept, left_out = [], 0
    for n, c in enumerate(cor):
        still = [k for k in names_of(c) if of_place.get(k, {}).get("goes") != PATTERN]
        if not still:
            left_out += 1
            continue
        under = next((k for k in still if k in in_the_new), still[0])  # an allele's other places have no row in the new list
        if under not in row_of:
            raise SystemExit(f"the table of corrections names a row that LIST.tsv does not have: {under[0]}:{under[1]}")
        its = of_place.get(under) or next((of_place[k] for k in still if k in of_place), None)
        if under in of_place:
            flags = ((of_place[under]["listed"], of_place[under]["a_change_in_part_of_the_cells"]) if of_place[under]["the_row_is_here"] else
                     (ANOTHER_PLACE, row_of[under]["a_change_in_part_of_the_cells"]))
        else:
            flags = (row_of[under]["listed"], row_of[under]["a_change_in_part_of_the_cells"])
        kept.append({**c, "run": under[0], "id": under[1], "class": row_of[under]["class"], "listed": flags[0], "a_change_in_part_of_the_cells": flags[1],
                     "also_named_by": "; ".join(f"{run}:{i}" for run, i in still if (run, i) != under),
                     "allele": its["allele"] if its else "", "at_the_place_of_the_alleles_row": ("yes" if its["the_row_is_here"] else "no") if its else "",
                     "taken_as_the_alleles_position": ("yes" if n in taken_lines else "no") if its else ""})
    anew = pd.DataFrame(kept, columns=list(corrections.columns) + MORE_OF_A_CORRECTION)
    return new, alleles, anew, counts(sample, a, alleles, new, cor, names, len(anew))


def counts(sample: str, a: pd.DataFrame, alleles: pd.DataFrame, new: pd.DataFrame, cor: list[dict], names: dict, positions_anew: int) -> pd.DataFrame:
    goes = alleles["where_it_goes"]
    own = alleles[goes.isin([IN_THE_LIST, PATTERN, A_MINORITY_ONLY])]  # the alleles that the first list lists at one place at least, without a label
    listed, apart, labelled = alleles[goes == IN_THE_LIST], alleles[goes == PATTERN], a[a["yes"] & ~a["is_listed"]]
    at_its_row = listed["the_long_reads_at_its_row"].map(lambda said: M.HERE_SAYS.match(said))
    group = at_its_row.map(lambda m: m.group(1))
    hold_it, releases = at_its_row.map(lambda m: int(m.group(3))), at_its_row.map(lambda m: int(m.group(4)))
    there = apart["the_checks_group_at_each"].map(lambda g: g.split("; ")[0])  # of an allele with the pattern: the place at which long reads hold it
    from_the_sheet = listed[listed["position_from"] == FROM_THE_SHEET]
    several = from_the_sheet["positions"].str.contains("; ")
    moved = [f"{c}:{s + 1}-{e}" != was for c, s, e, was in zip(listed["contig"], listed["start"], listed["end"], listed["the_first_lists_row"])]
    lies = Counter()  # a row whose position is from the sheet, by the first list's row
    for start, end, was in zip(from_the_sheet["start"], from_the_sheet["end"], from_the_sheet["the_first_lists_row"]):
        first, last = was.rsplit(":", 1)[1].split("-")
        s0, e0 = int(first) - 1, int(last)
        lies["itself" if (start, end) == (s0, e0) else "inside" if start >= s0 and end <= e0 else "before" if end <= e0 else "after" if start >= s0 else "both"] += 1
    n_own, n_listed, n_sheet = len(own), len(listed), len(from_the_sheet)
    rows = [("rows of the first list for a missing allele, listed", int(a["is_listed"].sum()), ""),
            ("alleles that these rows stand for", n_own, ""),
            ("... in the new list, a row each", n_listed, n_own),
            ("... in a table of their own: long reads hold the allele at one place only, where 2 or more hold it and 2 or more the release's sequence",
             len(apart), n_own),
            ("... ... with nearly all long reads at that place holding the allele", int((there == M.NEARLY_ALL).sum()), len(apart)),
            ("... ... with about half", int((there == M.ABOUT_HALF).sum()), len(apart)),
            ("... ... with a minority", int((there == M.A_MINORITY).sum()), len(apart)),
            ("... not in the list: a minority of the long reads hold the allele at every place where the first list lists it",
             int((goes == A_MINORITY_ONLY).sum()), n_own),
            ("alleles labelled as carried by part of the cells, beside the list, a row each", int((goes == LABELLED).sum()), ""),
            ("... their rows beside the first list", len(labelled), ""),
            ("alleles of which the first list lists no place", int((goes == NOT_LISTED).sum()), ""),
            ("alleles in the new list that long reads hold at one place", int((listed["places_where_long_reads_hold_it"] == 1).sum()), n_listed),
            ("... at two places or more", int((listed["places_where_long_reads_hold_it"] >= 2).sum()), n_listed),
            ("alleles in the new list at whose row nearly all long reads hold the allele", int((group == M.NEARLY_ALL).sum()), n_listed),
            ("... and none the release's sequence", int(((group == M.NEARLY_ALL) & (releases == 0)).sum()), n_listed),
            ("... and one long read the release's sequence", int(((group == M.NEARLY_ALL) & (releases == 1)).sum()), n_listed),
            ("alleles in the new list at whose row about half of the long reads hold the allele", int((group == M.ABOUT_HALF).sum()), n_listed),
            ("alleles in the new list at whose row more long reads hold the release's sequence than the allele", int((releases > hold_it).sum()), n_listed),
            ("alleles in the new list with a place at which nearly all long reads hold the allele and none the release's sequence",
             int((listed["what_its_places_show"] == M.NONE_FOR_THE_RELEASE).sum()), n_listed),
            ("alleles in the new list with their position from the sheet of the place", n_sheet, n_listed),
            ("... one position: an exchanged base", int((~several & (from_the_sheet["change"] == "another base")).sum()), n_sheet),
            ("... one position: more bases than the release has", int((~several & (from_the_sheet["change"] == "more bases before it")).sum()), n_sheet),
            ("... one position: bases of the release that the reads lack", int((~several & (from_the_sheet["change"] == "no base")).sum()), n_sheet),
            ("... several positions", int(several.sum()), n_sheet),
            ("... the new row is the first list's row", lies["itself"], n_sheet),
            ("... the new row lies inside the first list's row", lies["inside"], n_sheet),
            ("... the new row begins before the first list's row", lies["before"], n_sheet),
            ("... the new row ends after the first list's row", lies["after"], n_sheet),
            ("... the new row begins before the first list's row and ends after it", lies["both"], n_sheet),
            ("alleles in the new list at the first list's row: the sheet wrote positions further away only",
             int((listed["position_from"] == FURTHER_ONLY).sum()), n_listed),
            ("alleles in the new list at the first list's row: the sheet wrote no position", int((listed["position_from"] == NO_POSITION).sum()), n_listed),
            ("alleles in the new list whose row is not the first list's row", int(sum(moved)), n_listed)]
    # every listed row of the first list, whatever becomes of its allele: the positions that the sheets wrote for it
    n = Counter()
    for r in a[a["is_listed"]].to_dict("records"):
        there_ = [cor[i] for i in names.get((r["run"], r["id"]), []) if cor[i]["contig"] == r["contig"]]
        near = [c for c in there_ if int(c["to"]) >= r["start"] and int(c["position"]) <= r["end"] + 1]
        n["none"] += not there_
        n["near"] += bool(near)
        n["further only"] += bool(there_) and not near
        n["positions"] += len(there_)
        n["positions near"] += len(near)
    n_rows = int(a["is_listed"].sum())
    rows += [("listed rows of the first list for which the sheets wrote no position", n["none"], n_rows),
             ("listed rows of the first list with a position in the row or on the base before or after it", n["near"], n_rows),
             ("listed rows of the first list with positions further away only", n["further only"], n_rows),
             ("positions that the sheets wrote for the listed rows of the first list", n["positions"], ""),
             ("... in the row or on the base beside it", n["positions near"], n["positions"]),
             ("... further away", n["positions"] - n["positions near"], n["positions"]),
             ("positions in the first table of corrections", len(cor), ""),
             ("... left out of the table anew: named only by places of alleles with the pattern", len(cor) - positions_anew, len(cor)),
             ("places in the new list", int(((new["listed"] == "yes") & (new["a_change_in_part_of_the_cells"] == "no")).sum()), "")]
    if (new["hprc_flagger_calls_there"] != L.NOT_LOOKED).any():  # HPRC's calls at the new rows, of the two runs that the list compares
        calls = new[new["class"] == "MISSING_ALLELE"].set_index("event")

        def at_neither(events) -> int:
            there = calls.loc[list(events)]
            return int(((there["hprc_flagger_calls_there"] == "") & (there["hprc_nucflag_calls_there"] == "")).sum())

        strongest = listed.loc[(group == M.NEARLY_ALL) & (releases == 0), "allele"] if n_listed else []
        rows += [("alleles in the new list at a call of neither of the two runs that the list compares", at_neither(listed["allele"]), n_listed),
                 ("alleles in the new list at whose row nearly all long reads hold the allele and none the release's sequence, at a call of neither of the two runs",
                  at_neither(strongest), len(strongest))]
    return pd.DataFrame([{"sample": sample, "what": what, "n": n_, "of": of} for what, n_, of in rows])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("list", help="SAMPLE.not_supported_by_its_reads.tsv of the_list.py: the first list")
    ap.add_argument("corrections", help="SAMPLE.corrections.tsv of evidence_sheet.py, from the sheets of that list")
    ap.add_argument("out_dir", help="a folder of its own: not that of the first list, nor that of its sheets")
    ap.add_argument("--qc", help="the folder with HPRC's Flagger and NucFlag calls that the first list read, where it read them")
    a = ap.parse_args()
    out = Path(a.out_dir)
    if out.resolve() in (Path(a.list).resolve().parent, Path(a.corrections).resolve().parent):
        raise SystemExit("OUT_DIR is the folder of the first list or of its sheets: the first list and its table of corrections stay as they are")
    first = pd.read_csv(a.list, sep="\t", dtype=str, keep_default_na=False)
    corrections = pd.read_csv(a.corrections, sep="\t", dtype=str, keep_default_na=False)
    new, alleles, anew, c = remake(a.sample, first, corrections, Path(a.qc) if a.qc else None)
    out.mkdir(parents=True, exist_ok=True)
    new.to_csv(out / f"{a.sample}.not_supported_by_its_reads.tsv", sep="\t", index=False)
    listed = new[(new["a_change_in_part_of_the_cells"] == "no") & (new["listed"] == "yes")]
    listed[["contig", "start", "end", "class"]].to_csv(out / f"{a.sample}.not_supported_by_its_reads.bed", sep="\t", index=False, header=False)
    L.counts(typed(new)).to_csv(out / f"{a.sample}.counts.tsv", sep="\t", index=False)
    L.where_counts(typed(new)).to_csv(out / f"{a.sample}.where.tsv", sep="\t", index=False)
    alleles.to_csv(out / f"{a.sample}.missing_alleles.tsv", sep="\t", index=False)
    alleles[alleles["where_it_goes"] == PATTERN].to_csv(out / f"{a.sample}.missing_alleles.set_apart.tsv", sep="\t", index=False)
    c.to_csv(out / f"{a.sample}.missing_alleles.counts.tsv", sep="\t", index=False)
    anew.to_csv(out / f"{a.sample}.corrections.tsv", sep="\t", index=False)
    goes = Counter(alleles["where_it_goes"])
    print(f"{a.sample}: {len(listed)} places in the new list, {int(((first['a_change_in_part_of_the_cells'] == 'no') & (first['listed'] == 'yes')).sum())} "
          f"in the first; alleles in the list: {goes[IN_THE_LIST]}, in a table of their own: {goes[PATTERN]}, a minority only: {goes[A_MINORITY_ONLY]}, "
          f"labelled: {goes[LABELLED]}, not listed: {goes[NOT_LISTED]}; {len(corrections) - len(anew)} of {len(corrections)} positions left out of the corrections")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
