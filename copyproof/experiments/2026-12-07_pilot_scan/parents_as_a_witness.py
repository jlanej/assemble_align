#!/usr/bin/env python3
"""Do a parent's reads hold the release's bases where the sample's own short reads do not?

  parents_as_a_witness.py SAMPLE SAMPLE_DIR OUT.tsv [--long-run long] [--scan PREFIX] [--parents MOTHER FATHER] [--summary-only]
                          [--others-from PREFIX [--others NAME ...]]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), at the maintainer's
word after a review of the method. It makes no call and changes no rule: it reads counts that the
scored run already holds.

Why. A run of the release's k-mers that no short read of the sample holds is one of two things: a
wrong base, or sequence that short reads fail on. The run with long reads asks the release's own
long reads which. The scored run of a sample with both parents has a second witness that costs
nothing: it has counted every tracked k-mer of the release in each parent's reads as well. Each
base of the sample came from a parent, so where a parent's reads hold the release's k-mers, the
sequence is in the family and short reads can read it. Where neither parent's reads hold them, that
says less: short reads may fail there in all three people.

What it does. For every place that the run with long reads asked the long reads about
(`long/unsupported_points.tsv`, the runs of unread k-mers), it takes the same k-mers from the
scored run's track, as the package takes them (tracked k-mers of the place that no short read of
the sample holds, at up to 8 copies in the release), and counts how many of them each parent's
reads hold. A read set holds a k-mer when it has it twice or more: the engine stores a count of one
as none. `the_parents_reads` puts the share in words by the package's own two bounds for long
reads: "hold them" from 0.8, "do not hold them" up to 0.2, "hold some" between.

Where the scored run carries further sets of k-mers, as a named sample's run carries its two
HGSVC3 assemblies for the scoring, the table also says how many of a place's k-mers each of them
holds (`held_by_...`): a third witness, for the samples that have one.

It needs the scored run's track, so it runs before the sample is cleaned. A sample without parents
in its scored run gets a table without rows. A named sample without parents has its two other
assemblies in a scan of their own, which the driver makes for the scoring (`labels/scan`): given
with --scan, it gives a row a place with what those assemblies hold, and nothing for the parents
(added on 2026-12-22, before the first such sample, NA19036, had finished its stages).

A chosen sample has its parents in its scored run and its other assemblies in a second scan, the
one that `second_judge.py` makes of the release with the sample's reads and those assemblies. With
--others-from that scan is read as well, and the sets named with --others (every further set when
none is named) are added to the table as `held_by_...`, beside the parents: the third witness for
such a sample. The two scans track the same k-mers of the same release, so a place has the same
number of unread k-mers in both; the script stops if one does not (added on 2026-12-22, after
HG01258 had finished its declared stages and before a list of it was made).

Writes OUT.tsv, a row a place, and beside it
OUT.by_the_long_reads.tsv: the places by what the long reads said and what the parents' reads say,
and, where the run carries further sets, at how many of them all of those sets hold the k-mers and
at how many none does, by the same two bounds. With --summary-only the second table is made again
from the first, without the track.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CAP = 8  # Config.cap of the frozen package: k-mers at more copies in the release are not asked about
HOLD, DO_NOT = 0.8, 0.2  # the package's bounds for the long reads (copyproof.joins.audit_points)
COLUMNS = ["sample", "name", "contig", "start", "end", "unread_kmers", "in_the_mothers_reads", "in_the_fathers_reads", "in_a_parents_reads",
           "share_in_a_parents_reads", "the_parents_reads", "what_the_long_reads_said", "long_reads_over_the_place"]


def in_words(n: int, held: int) -> str:
    if not n:
        return "no tracked k-mer to ask about"
    return "hold them" if held >= HOLD * n else ("do not hold them" if held <= DO_NOT * n else "hold some")


def witness(sample: str, sc, points: pd.DataFrame, mother: int | None, father: int | None, others: dict[str, int] | None = None) -> list[dict]:
    """Per place, its unread tracked k-mers and how many of them each parent's reads hold. `sc` is the scored run's
    scan; `mother` and `father` are the columns of their read sets in it, `others` those of further sets by name.
    Without parents (None) the parents' columns stay empty and the further sets alone are counted."""
    rows = []
    for contig, g in points.groupby("contig", sort=False):
        pos, m, c = sc.records(contig)
        unread = (c[:, 0] == 0) & (m.sum(axis=1) <= CAP)
        for r in g.itertuples(index=False):
            a, b = np.searchsorted(pos, [int(r.start), int(r.end)])
            sel = unread[a:b]
            n = int(sel.sum())
            if mother is None or father is None:
                parents = {"in_the_mothers_reads": "", "in_the_fathers_reads": "", "in_a_parents_reads": "", "share_in_a_parents_reads": "", "the_parents_reads": ""}
            else:
                mo, fa = c[a:b][sel, mother] > 0, c[a:b][sel, father] > 0
                either = int((mo | fa).sum())
                parents = {"in_the_mothers_reads": int(mo.sum()), "in_the_fathers_reads": int(fa.sum()), "in_a_parents_reads": either,
                           "share_in_a_parents_reads": f"{either / n:.2f}" if n else "", "the_parents_reads": in_words(n, either)}
            rows.append({"sample": sample, "name": r.name, "contig": contig, "start": int(r.start), "end": int(r.end), "unread_kmers": n, **parents,
                         "what_the_long_reads_said": getattr(r, "long_read_kmers", ""), "long_reads_over_the_place": getattr(r, "long_reads_over", ""),
                         **{f"held_by_{name}": int((c[a:b][sel, i] > 0).sum()) for name, i in (others or {}).items()}})
    return rows


def sets_of(reads: list[str], parents: list[str], named: list[str]) -> dict[str, int]:
    """The further sets of a scan by name and column: those named, or every set but the first (the sample's) and the parents'."""
    missing = [name for name in named if name not in reads]
    if missing:
        raise SystemExit(f"the scan has no set named {', '.join(missing)} (its sets: {', '.join(reads)})")
    return {name: i for i, name in enumerate(reads) if i > 0 and name not in parents and (not named or name in named)}


def with_the_sets_of(rows: list[dict], second: list[dict]) -> list[dict]:
    """The rows of the scored run's scan with the further sets of a second scan beside them. Both scans track the same
    k-mers of the same release and count the same reads of the sample, so a place's unread k-mers are the same in both."""
    by_name = {r["name"]: r for r in second}
    out = []
    for r in rows:
        x = by_name.get(r["name"])
        if x is None or int(x["unread_kmers"]) != int(r["unread_kmers"]):
            raise SystemExit(f"{r['name']}: {r['unread_kmers']} unread k-mers in the scored run's scan and "
                             f"{'no row' if x is None else x['unread_kmers']} in the second scan: the two are not of the same release and reads")
        out.append({**r, **{k: v for k, v in x.items() if k.startswith("held_by_")}})
    return out


def by_the_long_reads(sample: str, rows: list[dict]) -> list[dict]:
    """The places by what the long reads said and what the parents' reads say; with further sets of k-mers in the
    table, at how many places all of them hold the place's k-mers and at how many none does."""
    others = [k for k in (rows[0] if rows else {}) if k.startswith("held_by_")]
    out: dict[tuple, dict] = {}
    for r in rows:
        n = int(r["unread_kmers"])
        row = out.setdefault((r["what_the_long_reads_said"], r["the_parents_reads"]),
                             {"sample": sample, "what_the_long_reads_said": r["what_the_long_reads_said"], "the_parents_reads": r["the_parents_reads"], "places": 0,
                              **({"all_the_other_sets_hold_them": 0, "no_other_set_holds_them": 0} if others else {})})
        row["places"] += 1
        if others and n:
            row["all_the_other_sets_hold_them"] += all(int(r[k]) >= HOLD * n for k in others)
            row["no_other_set_holds_them"] += all(int(r[k]) <= DO_NOT * n for k in others)
    return [out[k] for k in sorted(out)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("out")
    ap.add_argument("--long-run", default="long", help="the folder of the run with long reads whose places are taken: long, or long_every_place")
    ap.add_argument("--scan", help="the scored run's scan, as a prefix (default SAMPLE_DIR/short/scan)")
    ap.add_argument("--parents", nargs=2, default=["mother", "father"], help="the names of the parents' read sets in the scan")
    ap.add_argument("--summary-only", action="store_true", help="make the second table again from OUT.tsv, without the track")
    ap.add_argument("--others-from", help="a second scan of the release, as a prefix, whose further sets of k-mers are added to the table (second_judge.py's scan)")
    ap.add_argument("--others", nargs="*", default=[], help="the sets of that scan to take, by name (default: every set but the sample's and the parents')")
    a = ap.parse_args()
    out = Path(a.out)
    if a.summary_only:
        summary = by_the_long_reads(a.sample, list(csv.DictReader(open(out), delimiter="\t")))
        return write_summary(out, summary)
    sys.path.insert(0, str(REPO / "src"))  # the package as the tag has it
    from copyproof.track import Scan

    w = Path(a.sample_dir)
    sc = Scan(a.scan or str(w / "short" / "scan"))
    points = pd.read_csv(w / a.long_run / "unsupported_points.tsv", sep="\t", dtype={"name": str, "contig": str})
    points = points[points["name"].str.startswith("run")]
    out.parent.mkdir(parents=True, exist_ok=True)
    if not all(p in sc.reads for p in a.parents):
        others = {name: i for i, name in enumerate(sc.reads) if i > 0 and name not in a.parents}
        print(f"{a.sample}: the scan has no reads of {' and '.join(a.parents)} (its read sets: {', '.join(sc.reads)}): "
              + ("no witness" if not others else f"the further sets alone ({', '.join(others)})"))
        rows = witness(a.sample, sc, points, None, None, others) if others else []
    else:
        others = {name: i for i, name in enumerate(sc.reads) if i > 0 and name not in a.parents}
        rows = witness(a.sample, sc, points, sc.reads.index(a.parents[0]), sc.reads.index(a.parents[1]), others)
    if a.others_from and rows:
        second = Scan(a.others_from)
        rows = with_the_sets_of(rows, witness(a.sample, second, points, None, None, sets_of(second.reads, a.parents, a.others)))
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=COLUMNS + [k for k in (rows[0] if rows else {}) if k.startswith("held_by_")], delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    return write_summary(out, by_the_long_reads(a.sample, rows))


def write_summary(out: Path, summary: list[dict]) -> int:
    with open(out.with_suffix(".by_the_long_reads.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(summary[0]) if summary else ["sample", "what_the_long_reads_said", "the_parents_reads", "places"],
                            delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(summary)
    print(f"{sum(r['places'] for r in summary)} places; "
          + "; ".join(f"long reads {r['what_the_long_reads_said']}, parents' reads {r['the_parents_reads']}: {r['places']}" for r in summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
