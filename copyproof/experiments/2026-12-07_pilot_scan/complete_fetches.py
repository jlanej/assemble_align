#!/usr/bin/env python3
"""Ask the long reads again at the places where a request to the alignment file failed.

  complete_fetches.py LONG_RUN --bam ADDRESS [--threads 4] [--rounds 6]

In a run with long reads, copyproof asks the alignment file about every run of assembly k-mers
that no short read holds, and about every copy-number loss, with one request per place: about
3,000 requests to a remote file. A request that fails marks its place `fetch_failed`, and the run
goes on without asking again (`copyproof.joins.audit_points`). The issue list then depends on which
requests happened to fail: at such a place no wrong base or false join is reported, and a
copy-number issue stays as the short reads left it. In the rehearsal 10 of 3,082 places failed on
NA19240, and 3 others had failed in the stored run of 14 November; the other 3,069 rows of the two
tables are the same cell by cell (PLAN.md, "What the rehearsal changed").

This script changes no rule and no code of the package. It reads the run's own table
(`unsupported_points.tsv`), asks the failed places again with the package's own function and the
k-mers the package would give it, and writes the rows back. The pipeline, run again on the same
folder, takes the completed table as it takes any table of the same places and the same file, and
makes the issue list from it. The first table is kept as `unsupported_points.first.tsv`; what was
asked again, and what came back, is in `fetches_asked_again.tsv`.

Before a row is replaced, the k-mers are made again for every place on the same sequences and their
number is compared with the table's for the places that had not failed: a difference stops the
script, because the package would then have asked about other k-mers.

Exit status: 0 when no place is left failed, 3 when some are after every round.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from copyproof.joins import audit_points, unread_kmers  # noqa: E402
from copyproof.track import Scan  # noqa: E402

FAILED = "fetch_failed"
PAUSES = [0, 30, 120, 300, 600, 1200]  # seconds before each round: a short outage passes, a long one stops the stage
PLACE = ["name", "contig", "start", "end"]


def sequences(fasta: Path) -> dict[str, str]:
    """The stretches the pipeline cut out for the audit, as `copyproof.joins.extract_regions` reads them."""
    out, name = {}, None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        elif name is not None:
            out[name] = line
    return out


def as_the_pipeline_writes(points: pd.DataFrame) -> pd.DataFrame:
    """`long_reads_over` is a whole number in every row that was fetched; pandas holds it as a float only
    while some row has none."""
    if "long_reads_over" in points.columns and points["long_reads_over"].notna().all():
        points["long_reads_over"] = points["long_reads_over"].astype(int)
    return points


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="the folder of a run with long reads")
    ap.add_argument("--bam", required=True, help="the alignment file the run was given (path or address)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--rounds", type=int, default=len(PAUSES))
    a = ap.parse_args()
    run = Path(a.run)
    ppath, first, log = run / "unsupported_points.tsv", run / "unsupported_points.first.tsv", run / "fetches_asked_again.tsv"
    if not ppath.is_file():
        print("the run asked the long reads about no place")
        return 0
    points = pd.read_csv(ppath, sep="\t", dtype={"name": str, "contig": str})
    failed = points["long_read_kmers"] == FAILED
    print(f"{len(points)} places asked; {int(failed.sum())} failed")
    if not failed.any():
        return 0
    if not first.is_file():
        shutil.copy2(ppath, first)

    # the k-mers the package asks about, made again from the run's own files
    cap = json.loads((run / "run.json").read_text())["parameters"]["cap"]
    sc = Scan(str(run / "scan"))
    seqs = sequences(run / "joins" / "points.regions.fa")
    near = points[points["contig"].isin(set(points.loc[failed, "contig"]))]
    kmers = unread_kmers(sc, near[PLACE], seqs, cap)
    fetched = near[~near["long_read_kmers"].isin([FAILED, "not_in_alignment_file"])]
    differ = [r.name for r in fetched.itertuples(index=False) if len(kmers.get(r.name, [])) != int(r.kmers)]
    print(f"k-mers made again for {len(near)} places on {near['contig'].nunique()} sequences; "
          f"{len(fetched) - len(differ)} of {len(fetched)} fetched places have the number of k-mers the table gives")
    if differ:
        print(f"not the k-mers of the run at {differ[:10]}: nothing is changed", file=sys.stderr)
        return 2

    rows = []
    todo = points.loc[failed, PLACE]
    for i in range(a.rounds):
        time.sleep(PAUSES[min(i, len(PAUSES) - 1)])
        try:
            again = audit_points(todo, a.bam, run / "joins", threads=a.threads, kmers_of={n: kmers[n] for n in todo["name"]})
        except subprocess.CalledProcessError:  # the file's header could not be read: nothing was asked in this round
            print(f"round {i + 1}: the alignment file could not be opened", flush=True)
            continue
        got = again[again["long_read_kmers"] != FAILED]
        for r in got.to_dict("records"):
            j = points.index[points["name"] == r["name"]][0]
            for col, value in r.items():
                points.at[j, col] = value
            rows.append({**{k: r[k] for k in PLACE}, "round": i + 1, "reads": r["reads"], "spanning": r["spanning"], "clipped": r["clipped"],
                         "kmers": r["kmers"], "kmers_carried": r["kmers_carried"], "verdict": r["verdict"], "long_read_kmers": r["long_read_kmers"]})
        todo = again.loc[again["long_read_kmers"] == FAILED, PLACE]
        print(f"round {i + 1}: {len(got)} places answered, {len(todo)} failed again", flush=True)
        if not len(todo):
            break
    for r in todo.to_dict("records"):
        rows.append({**r, "round": "", "reads": "", "spanning": "", "clipped": "", "kmers": "", "kmers_carried": "", "verdict": FAILED, "long_read_kmers": FAILED})
    old = pd.read_csv(log, sep="\t", dtype=str) if log.is_file() else pd.DataFrame()
    old = old[~old["name"].isin({r["name"] for r in rows})] if len(old) else old  # a place asked in an earlier call and again now: the last word
    pd.concat([old, pd.DataFrame(rows).astype(str)], ignore_index=True).to_csv(log, sep="\t", index=False)
    if len(rows) > len(todo):  # the table changes only when a place was answered: the pipeline then makes the issue list again
        as_the_pipeline_writes(points).to_csv(ppath, sep="\t", index=False)
    return 3 if len(todo) else 0


if __name__ == "__main__":
    raise SystemExit(main())
