#!/usr/bin/env python3
"""The cards of the blind review: which issues, and what the reviewer is given.

  review.py candidates SAMPLE SAMPLE_DIR OUT_DIR      for one sample, while its track is still there
  review.py select PILOT_DIR SAMPLES.tsv OUT_DIR [FIRST_N]   once, when the samples it is drawn from have run
                                                         (FIRST_N: the first N samples of the list)

The review calibrates the check that the release's own long reads make of every high-confidence
issue (adjudicate.py): a person looks at a small sample of issues and says what they see, without
knowing what the check answered. The rules are in PREREGISTRATION.md, section 4, and nothing here
depends on anything but the issue lists, the check's answers and a hash.

`candidates` names, for one sample, the issues that the review may be drawn from: in every class
and for every answer of the check, the PER_SAMPLE issues with the lowest SHA-256 of
"SEED:SAMPLE:ISSUE". The driver draws their cards while the run's track exists.

`select` takes the cards of the review from those candidates, class by class, turn by turn through
the samples in the order they were run, so that no sample gives more than its share. It writes

  review_sheet.tsv   what the reviewer gets: a card number, the sample, the class, the place, the
                     picture, and empty columns to fill in
  review_key.tsv     what the reviewer does not get: the issue, its role and label, its score and
                     confidence, and the answer of the long-read check
  cards/             the pictures under their card numbers
"""

from __future__ import annotations

import hashlib
import shutil
import sys
from pathlib import Path

import pandas as pd

SEED = "20261207-review"
PER_SAMPLE = 8
SHOWS, NOT, CANNOT, UNCHECKED = "the long reads show it", "the long reads do not show it", "cannot say", "not checked"
MADE_WITH = "made with the long reads"
# cards per class, by the answer of the long-read check; a class of the scored run unless it says otherwise
QUOTA = {
    "MISSING_ALLELE": {SHOWS: 8, NOT: 6, CANNOT: 2},
    "MISSING_HAPLOTYPE": {SHOWS: 8, NOT: 6, CANNOT: 2},
    "EXPANSION": {SHOWS: 8, NOT: 6, CANNOT: 2},
    "COLLAPSE": {SHOWS: 8, NOT: 6, CANNOT: 2},
    "BASE_ERROR": {SHOWS: 8, NOT: 6, CANNOT: 2},
    "PHASE_SWITCH": {UNCHECKED: 16},
    "UNSUPPORTED": {SHOWS: 3, NOT: 3, CANNOT: 2},
    "MISPLACED_PIECE": {SHOWS: 3, NOT: 3, CANNOT: 2},
    "MISSING_JUNCTION": {SHOWS: 3, NOT: 3, CANNOT: 2},
    "UNSUPPORTED_JOIN": {MADE_WITH: 8},  # the two classes that only the run with long reads has
    "FALSE_JOIN": {MADE_WITH: 8},
}
ONE_PER_EVENT = ("MISSING_ALLELE", "MISSING_HAPLOTYPE")  # a twin is the same event at the other haplotype's place
FILL = [SHOWS, NOT, CANNOT, UNCHECKED, MADE_WITH]  # where cards go when an answer has fewer issues than its share
BLANK = ["short_reads_show_it (yes / no / cannot tell)", "long_reads_show_it (yes / no / both / cannot tell)", "what_it_is", "note"]


def rank(*parts: str) -> str:
    return hashlib.sha256(":".join((SEED,) + parts).encode()).hexdigest()


def candidates(sample: str, w: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    v = pd.read_csv(w / "adjudication" / "verdicts.tsv", sep="\t", dtype={"sequence": str, "label": str, "what_the_long_reads_hold": str})
    v[["label", "what_the_long_reads_hold"]] = v[["label", "what_the_long_reads_hold"]].fillna("")
    for r in v.to_dict("records"):
        if r["class"] in ONE_PER_EVENT and r["role"] != "locus":
            continue
        rows.append({"sample": sample, "run": "short", "id": r["id"], "class": r["class"], "role": r["role"], "label": r["label"],
                     "sequence": r["sequence"], "start": int(r["start"]), "end": int(r["end"]), "answer": r["answer"],
                     "what_the_long_reads_hold": r["what_the_long_reads_hold"]})
    long_issues = w / "long" / "issues.tsv"
    if long_issues.is_file():
        li = pd.read_csv(long_issues, sep="\t", dtype={"contig": str})
        li = li[(li["confidence"] == "high") & li["class"].isin(["UNSUPPORTED_JOIN", "FALSE_JOIN"])]
        for r in li.to_dict("records"):
            rows.append({"sample": sample, "run": "long", "id": r["id"], "class": r["class"], "role": r["role"], "label": "", "sequence": r["contig"],
                         "start": int(r["start"]), "end": int(r["end"]), "answer": MADE_WITH, "what_the_long_reads_hold": ""})
    c = pd.DataFrame(rows, columns=["sample", "run", "id", "class", "role", "label", "sequence", "start", "end", "answer", "what_the_long_reads_hold"])
    c = c[c["class"].isin(list(QUOTA))].copy()
    c["rank"] = [rank(sample, r, i) for r, i in zip(c["run"], c["id"])]
    c = c.sort_values("rank")
    c["turn"] = c.groupby(["class", "answer"]).cumcount() + 1  # the sample's first, second, ... issue of this kind
    c["issues_of_this_kind"] = c.groupby(["class", "answer"])["id"].transform("size")
    c = c[c["turn"] <= PER_SAMPLE]
    c.to_csv(out / "candidates.tsv", sep="\t", index=False)
    for run in ("short", "long"):
        (out / f"ids.{run}.txt").write_text(" ".join(c.loc[c["run"] == run, "id"]) + "\n")
    print(f"{sample}: {len(c)} issues may be drawn for the review")


def select(pilot: Path, samples_file: Path, out: Path, first: int = 0) -> None:
    samples = list(pd.read_csv(samples_file, sep="\t")["sample"])[:first or None]
    parts = [pd.read_csv(pilot / s / "review" / "candidates.tsv", sep="\t", dtype={"sequence": str, "label": str, "what_the_long_reads_hold": str})
             for s in samples if (pilot / s / "review" / "candidates.tsv").is_file()]
    c = pd.concat(parts, ignore_index=True)
    c[["label", "what_the_long_reads_hold"]] = c[["label", "what_the_long_reads_hold"]].fillna("")
    order = {s: i for i, s in enumerate(samples)}
    c["sample_order"] = c["sample"].map(order)
    chosen = []
    for cls, quota in QUOTA.items():
        g = c[c["class"] == cls].sort_values(["turn", "sample_order"])  # turn by turn through the samples
        left = sum(quota.values())
        taken = set()
        for answer, n in quota.items():
            x = g[g["answer"] == answer].head(n)
            chosen.append(x)
            taken |= set(x.index)
            left -= len(x)
        for answer in FILL:  # what an answer could not give goes to the class's other answers
            if left <= 0:
                break
            x = g[(g["answer"] == answer) & ~g.index.isin(list(taken))].head(left)
            chosen.append(x)
            taken |= set(x.index)
            left -= len(x)
    k = pd.concat(chosen, ignore_index=True)
    k["card_rank"] = [rank("card", s, r, i) for s, r, i in zip(k["sample"], k["run"], k["id"])]
    k = k.sort_values("card_rank").reset_index(drop=True)
    k.insert(0, "card", [f"card_{i + 1:03d}" for i in range(len(k))])
    out.mkdir(parents=True, exist_ok=True)
    (out / "cards").mkdir(exist_ok=True)
    extra = []
    for r in k.itertuples(index=False):
        run_dir = pilot / r.sample / r.run
        issue = pd.read_csv(run_dir / "issues.tsv", sep="\t").set_index("id").loc[r.id]
        extra.append({"confidence": issue["confidence"], "score": issue["score"], "channel": issue["channel"]})
        png = pilot / r.sample / "review" / f"cards_{r.run}" / f"{r.id}.png"
        if png.is_file():
            shutil.copyfile(png, out / "cards" / f"{r.card}.png")
    k = pd.concat([k, pd.DataFrame(extra)], axis=1)
    k.drop(columns=["card_rank", "sample_order"]).to_csv(out / "review_key.tsv", sep="\t", index=False)
    sheet = k[["card", "sample", "class", "sequence", "start", "end"]].copy()
    sheet["place"] = [f"{c}:{max(int(s) - 2000, 1)}-{int(e) + 2000}" for c, s, e in zip(k["sequence"], k["start"], k["end"])]
    sheet["picture"] = "cards/" + sheet["card"] + ".png"
    for col in BLANK:
        sheet[col] = ""
    sheet.to_csv(out / "review_sheet.tsv", sep="\t", index=False)
    print(k.groupby(["class", "answer"]).size().to_string())
    print(f"{len(k)} cards")


def main() -> None:
    if len(sys.argv) == 5 and sys.argv[1] == "candidates":
        candidates(sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]))
    elif len(sys.argv) in (5, 6) and sys.argv[1] == "select":
        select(Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) == 6 else 0)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
