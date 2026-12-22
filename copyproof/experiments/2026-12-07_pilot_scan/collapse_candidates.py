#!/usr/bin/env python3
"""Stretches that the reads cover more deeply than the model expects, as candidates for a collapse.

  collapse_candidates.py measure DATA OUT.tsv
  collapse_candidates.py list SAMPLE SAMPLE_DIR OUT.tsv

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), at the maintainer's
word after a review of the method. It makes no call and adds nothing to the list.

Why. The package files a stretch of excess depth as uneven depth and reports no issue there
(`depth_anomalies.tsv`, direction `gain`). The review found that some collapses that the package
misses are among them: a collapse that both haplotypes share looks like depth. Before such
stretches are offered as candidates, their false calls had to be counted.

`measure` counts them where the truth is known: on every HG002 assembly that an earlier record
scored against the HG002 truth genome (`DATA/work/hg002_assemblies/NAME/` with
`NAME.eval.truth_cn_segments.tsv`), and on the run of the truth genome against its own reads
(`DATA/work/hg002_v1.1/run35`), where every such stretch is a false one. A stretch is at a true
collapse when it overlaps a segment of the truth table in which the reads hold more copies than
the assembly (direction `gain`), masked or not: the most lenient reading. It counts all stretches,
and those that pass a bound on their strength (the log-likelihood ratio of the depth model, `llr`,
at LLR or more, and a depth factor of FACTOR or more). The bound was chosen on these same
assemblies, so its numbers are no test of it.

`list` writes a sample's stretches of excess depth with a column that says which pass the bound.
They are kept apart from the list of `the_list.py`.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

LLR, FACTOR = 40.0, 1.3
OWN = "the truth genome against its own reads"


def excess(run: Path) -> pd.DataFrame:
    a = pd.read_csv(run / "depth_anomalies.tsv", sep="\t", dtype={"contig": str})
    a = a[a["direction"] == "gain"].copy()
    a["passes_the_bound"] = (a["llr"] >= LLR) & (a["factor"] >= FACTOR)
    return a


def at_a_true_collapse(a: pd.DataFrame, truth: pd.DataFrame) -> pd.Series:
    by = {c: g for c, g in truth[truth["direction"] == "gain"].groupby("contig")}
    out = []
    for contig, start, end in zip(a["contig"], a["start"], a["end"]):
        g = by.get(contig)
        out.append(g is not None and bool(((g["start"] < end) & (g["end"] > start)).any()))
    return pd.Series(out, index=a.index, dtype=bool)


def measure(data: Path) -> list[dict]:
    rows = []
    folder = data / "work" / "hg002_assemblies"
    for run in sorted(p for p in folder.iterdir() if p.is_dir()):
        truth = folder / f"{run.name}.eval.truth_cn_segments.tsv"
        if not (run / "depth_anomalies.tsv").is_file() or not truth.is_file():
            continue
        a = excess(run)
        a["true"] = at_a_true_collapse(a, pd.read_csv(truth, sep="\t", dtype={"contig": str}))
        b = a[a["passes_the_bound"]]
        rows.append({"assembly": run.name, "stretches_of_excess_depth": len(a), "at_a_true_collapse": int(a["true"].sum()),
                     "passing_the_bound": len(b), "of_them_at_a_true_collapse": int(b["true"].sum())})
    own = excess(data / "work" / "hg002_v1.1" / "run35")
    rows.append({"assembly": OWN, "stretches_of_excess_depth": len(own), "at_a_true_collapse": 0, "passing_the_bound": int(own["passes_the_bound"].sum()),
                 "of_them_at_a_true_collapse": 0})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    m = sub.add_parser("measure")
    m.add_argument("data")
    m.add_argument("out")
    one = sub.add_parser("list")
    one.add_argument("sample")
    one.add_argument("sample_dir")
    one.add_argument("out")
    a = ap.parse_args()
    if a.what == "measure":
        rows = measure(Path(a.data))
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        scored = [r for r in rows if r["assembly"] != OWN]
        print(f"{len(scored)} assemblies with a truth: {sum(r['at_a_true_collapse'] for r in scored)} of {sum(r['stretches_of_excess_depth'] for r in scored)} "
              f"stretches of excess depth are at a true collapse; passing the bound, {sum(r['of_them_at_a_true_collapse'] for r in scored)} of "
              f"{sum(r['passing_the_bound'] for r in scored)}. {OWN}: {rows[-1]['stretches_of_excess_depth']} stretches, {rows[-1]['passing_the_bound']} passing")
        return 0
    e = excess(Path(a.sample_dir) / "short")
    e.insert(0, "sample", a.sample)
    e["passes_the_bound"] = e["passes_the_bound"].map({True: "yes", False: "no"})
    e.to_csv(a.out, sep="\t", index=False)
    print(f"{a.sample}: {len(e)} stretches of excess depth, {int((e['passes_the_bound'] == 'yes').sum())} pass the bound (llr of {LLR:g} or more, factor of {FACTOR:g} or more)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
