#!/usr/bin/env python3
"""Two failures of a sample's scored run that would otherwise pass unnoticed.

  checks_after_the_scored_run.py SAMPLE SAMPLE_DIR [--stop STOP_FILE] [--out TABLE.tsv]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), on a review of the
method that the maintainer asked for. The driver is a declared file and is left as it is: this
script stands beside it and reads what the scored run wrote (`short/summary.json`).

  the read cap    The step that looks for sequence missing from the release takes reads from the
                  sample's read file up to a cap (`missing.recruit_cap_reached`). The file is sorted
                  by position, so a run that reaches the cap has looked at the first part of the
                  genome only, and says so nowhere but in this field.
  the person      Nothing in the run checks that the reads and the release are of one person. The
                  share of the release's k-mers that no read holds does: it is about 2 in ten
                  thousand for the two rehearsal samples and their own reads (quality values of
                  50.95 and 52.03, `rehearsal/checks_after_the_scored_run.tsv`). Another person's
                  reads lack the k-mers over every variant that only the release's person carries,
                  which must be many times more; that case was not run here. A quality value under
                  QV_FLOOR fails, and the value is reported whatever it is.

A third line fails nothing and says how many runs of unread k-mers the run with long reads will
leave out: it asks the long reads at the 3,000 strongest (`long_run_every_place.py` asks the rest).

Exit 0 when both pass, 1 when one fails. With --stop, a failure also writes STOP_FILE, which makes
the driver stop before the sample's next stage (`DATA/work/pilot/STOP`; it is removed by hand).
Prints one line a check and, with --out, writes them as a table.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import pandas as pd

QV_FLOOR = 45.0  # the two rehearsal samples have 50.95 and 52.03
ASKED = 3000  # Config.max_points of the frozen package: the runs of unread k-mers asked of the long reads


def left_out(sample: str, clusters: pd.DataFrame) -> dict:
    """How many qualifying runs of unread k-mers the run with long reads does not ask about (the pipeline's rule, step S4)."""
    n = int(((clusters["unsupported"] >= clusters["tracked"]) & (clusters["flank_kmers"] >= 10) & (clusters["flank_copies"] >= 0.85)).sum())
    return {"sample": sample, "check": "the places asked of the long reads", "value": str(n), "beside": f"the run with long reads asks at {ASKED}",
            "passes": "yes", "in_words": "every qualifying run is asked" if n <= ASKED else f"{n - ASKED} qualifying runs, the weakest, are not asked"}


def checks(sample: str, summary: dict) -> list[dict]:
    missing = summary.get("missing") or {}
    cap, qv = missing.get("recruit_cap_reached"), (summary.get("kmer_support") or {}).get("qv")
    return [
        {"sample": sample, "check": "the read cap of the missing-sequence step", "value": "" if cap is None else str(bool(cap)).lower(),
         "beside": f"{missing.get('recruited_reads', '')} reads taken", "passes": "yes" if cap is False else "no",
         "in_words": "the cap was not reached: every read of the file was looked at" if cap is False else (
             "the cap was reached: reads from the first part of the genome only" if cap else "the run does not say whether the cap was reached")},
        {"sample": sample, "check": "reads and release of one person", "value": "" if qv is None else f"{qv:g}",
         "beside": f"a quality value of {QV_FLOOR:g} or more passes", "passes": "yes" if qv is not None and qv >= QV_FLOOR else "no",
         "in_words": "the run gives no quality value" if qv is None else (
             f"{(summary['kmer_support'].get('unsupported_fraction') or 0) * 1e4:.1f} in ten thousand of the release's k-mers are in no read"
             + ("" if qv >= QV_FLOOR else ": too many for a release and its own reads"))},
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("--stop", help="a file to write when a check fails: the driver stops before its next stage")
    ap.add_argument("--out", help="write the checks as a table")
    a = ap.parse_args()
    rows = checks(a.sample, json.loads((Path(a.sample_dir) / "short" / "summary.json").read_text()))
    clusters = Path(a.sample_dir) / "short" / "unsupported_clusters.tsv"
    if clusters.is_file():
        rows.append(left_out(a.sample, pd.read_csv(clusters, sep="\t")))
    for r in rows:
        print(f"{r['sample']}: {r['check']}: {'passes' if r['passes'] == 'yes' else 'FAILS'} ({r['value']}; {r['in_words']})")
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    failed = [r for r in rows if r["passes"] != "yes"]
    if failed and a.stop:
        Path(a.stop).write_text(f"{a.sample}: " + "; ".join(r["check"] + ": " + r["in_words"] for r in failed) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
