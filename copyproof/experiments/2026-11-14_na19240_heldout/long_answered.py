#!/usr/bin/env python3
"""The run with long reads, with every request to the alignment file answered (added 2026-12-08).

In a run with long reads the pipeline asks the alignment file about every run of assembly k-mers
that no short read holds and about every copy-number loss, with one request per place. A request
that fails marks its place `fetch_failed`, and the run goes on without asking again
(`copyproof.joins.audit_points`). In the run of 14 November 3 of 3,082 requests failed. This
script completes a copy of that run's table and compares what the pipeline makes of it with the
stored run. `long_answered.sh` calls it twice and runs the pipeline in between. Nothing here
changes a rule, a threshold or the package; the stored run is only read.

  long_answered.py ask RUN --src SRC --bam ADDRESS [--threads 4] [--rounds 4]
  long_answered.py tables DATA ROOT AGAIN OUT_DIR

ask     RUN is a copy of the stored run. The places marked `fetch_failed` in its
        `unsupported_points.tsv` are asked again with the package's own function (the code under
        SRC, the frozen commit) and the k-mers the package asks about, and their rows are written
        back as the pipeline writes them. Before a row is replaced, the k-mers are made again for
        every place on the same sequences, and their number is compared with the table's at the
        places that had an answer: a difference stops the script. The table as it was is kept as
        `unsupported_points.first.tsv`; `asked_again.tsv` lists what was asked and what came back.
        Exit status 3 when a place is still without an answer after every round.

tables  DATA is the data root with the stored run, ROOT the stand-in data root with the copy that
        was run again, AGAIN the folder into which tables.py and after.py wrote this record's
        tables from ROOT, OUT_DIR this record. Writes
          long_answered_places.tsv    the places whose row differs, as stored and as answered
          long_answered_run.tsv       the tables of the two runs and of their scores, row by row
          long_answered_record.tsv    every file that tables.py and after.py write: the same as
                                      committed, or the number of cells that differ
          long_answered_cells.tsv     each of those cells, as committed and as made again
          summary_long_answered.json, run_long_answered.json
                                      the summary and the parameters of the run made again
        A whole number is the same number however it is written (8 and 8.0). In the copies of the
        runs' parameters the data root is named DATA before they are compared, as after.py names
        it. Exit status 1 when a table that does not describe the run with long reads differs.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from io import StringIO
from pathlib import Path

import pandas as pd

FAILED = "fetch_failed"
PLACE = ["name", "contig", "start", "end"]
ANSWER = ["reads", "long_reads_over", "spanning", "spanning_mapq", "clipped", "kmers", "kmers_carried", "verdict", "long_read_kmers"]
PAUSES = [0, 30, 120, 300]  # seconds before each round
CALL = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]
# the committed tables that describe the run with long reads; any other table must come out as committed
OF_THE_LONG_RUN = ("summary_long.json", "run_long.json", "runs.tsv", "issues_by_class.tsv", "issues_at_published_calls.tsv",
                   "published_calls_at_issues.tsv", "score1_counts.tsv")
ROW_KEY = {"runs.tsv": ["what"], "issues_by_class.tsv": ["class", "confidence", "role"],
           "issues_at_published_calls.tsv": ["run", "class", "confidence"]}
_WHOLE = re.compile(r"^(-?\d+)\.0$")


def number(x: str) -> str:
    """8.0 is 8: pandas writes a column of whole numbers with a decimal point when one row has none."""
    m = _WHOLE.match(x)
    return m.group(1) if m else x


def read_cells(path) -> pd.DataFrame:
    """A table as written: every cell as text, nothing read as missing."""
    try:
        t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()
    return t.apply(lambda column: column.map(number))


def rows_compared(a: pd.DataFrame, b: pd.DataFrame, columns=None) -> dict:
    """Two tables as bags of rows: how many rows are in both, and how many in one only."""
    columns = list(columns) if columns is not None else [c for c in a.columns if c in b.columns]
    ca = Counter(map(tuple, a[columns].itertuples(index=False, name=None))) if len(a) else Counter()
    cb = Counter(map(tuple, b[columns].itertuples(index=False, name=None))) if len(b) else Counter()
    same = sum((ca & cb).values())
    return {"rows_in_the_stored_run": len(a), "rows_with_every_request_answered": len(b), "the_same": same,
            "only_in_the_stored_run": len(a) - same, "only_with_every_request_answered": len(b) - same}


def leaves(x, path: str = ""):
    """Every value of a JSON document with the path that leads to it."""
    if isinstance(x, dict):
        for k, v in x.items():
            yield from leaves(v, f"{path}.{k}" if path else str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            key = str(i)
            if isinstance(v, dict) and {"class", "role", "confidence"} <= v.keys():
                key = ",".join(str(v[k]) for k in ("class", "role", "confidence"))
            elif isinstance(v, dict) and "label" in v:
                key = str(v["label"])
            yield from leaves(v, f"{path}[{key}]")
    else:
        yield path, number(str(x))


def kind_of(row: str, column: str) -> str:
    where = f"{row} {column}"
    if "seconds" in where or "timings" in where:
        return "time"
    return "date" if "finished" in where else "count"


def cells_compared(name: str, committed: str, again: str) -> tuple[int, list[dict]]:
    """The cells of one file as committed and as made again: their number, and those that differ."""
    if name.endswith(".json"):
        a, b = dict(leaves(json.loads(committed))), dict(leaves(json.loads(again)))
        keys = list(a) + [k for k in b if k not in a]
        cells = [(k, "", a.get(k, ""), b.get(k, "")) for k in keys]
    else:
        a, b = read_cells(StringIO(committed)), read_cells(StringIO(again))
        key = ROW_KEY.get(name)
        if key and all(k in a.columns and k in b.columns for k in key):
            a, b = (t.set_index(t[key].agg(", ".join, axis=1)).drop(columns=key) for t in (a, b))
        elif a.shape != b.shape or list(a.columns) != list(b.columns):
            return max(a.size, b.size), [{"file": name, "row": "", "column": "", "committed": f"{a.shape[0]} rows, {a.shape[1]} columns",
                                          "made_again": f"{b.shape[0]} rows, {b.shape[1]} columns", "kind": "shape"}]
        else:
            a.index = b.index = [f"row {i + 1}" for i in range(len(a))]
        rows = list(a.index) + [r for r in b.index if r not in a.index]
        columns = list(a.columns) + [c for c in b.columns if c not in a.columns]
        cells = [(r, c, a.at[r, c] if r in a.index and c in a.columns else "", b.at[r, c] if r in b.index and c in b.columns else "")
                 for r in rows for c in columns]
    differ = [{"file": name, "row": r, "column": c, "committed": x, "made_again": y, "kind": kind_of(str(r), str(c))}
              for r, c, x, y in cells if x != y]
    return len(cells), differ


# ---- ask -----------------------------------------------------------------------------------------

def sequences(fasta: Path) -> dict[str, str]:
    """The stretches the pipeline cut out for the audit, as `copyproof.joins.extract_regions` reads them."""
    out, name = {}, None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        elif name is not None:
            out[name] = line
    return out


def filled(points: pd.DataFrame, answers: list[dict]) -> pd.DataFrame:
    """The table with the answered rows put in place, as the pipeline writes it: `long_reads_over` is a
    whole number in every row that was fetched, and pandas holds it as a float only while a row has none."""
    points = points.copy()
    for r in answers:
        j = points.index[points["name"] == r["name"]][0]
        for column, value in r.items():
            points.at[j, column] = value
    if "long_reads_over" in points.columns and points["long_reads_over"].notna().all():
        points["long_reads_over"] = points["long_reads_over"].astype(int)
    return points


def ask(a) -> int:
    sys.path.insert(0, str(Path(a.src).resolve()))
    import copyproof
    from copyproof.joins import audit_points, unread_kmers
    from copyproof.track import Scan

    run = Path(a.run)
    ppath, first, log = run / "unsupported_points.tsv", run / "unsupported_points.first.tsv", run / "asked_again.tsv"
    points = pd.read_csv(ppath, sep="\t", dtype={"name": str, "contig": str})  # as the pipeline reads it
    failed = points["long_read_kmers"] == FAILED
    print(f"copyproof {copyproof.__version__} from {Path(copyproof.__file__).parent}")
    print(f"{len(points)} places asked; {int(failed.sum())} without an answer")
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
          f"{len(fetched) - len(differ)} of {len(fetched)} places with an answer have the number of k-mers the table gives")
    if differ:
        print(f"not the k-mers of the run at {differ[:10]}: nothing is changed", file=sys.stderr)
        return 2

    answers, rows = [], []
    todo = points.loc[failed, PLACE]
    for i in range(a.rounds):
        time.sleep(PAUSES[min(i, len(PAUSES) - 1)])
        try:
            again = audit_points(todo, a.bam, run / "joins", threads=a.threads, kmers_of={n: kmers[n] for n in todo["name"]})
        except subprocess.CalledProcessError:  # the file's header could not be read: nothing was asked in this round
            print(f"round {i + 1}: the alignment file could not be opened", flush=True)
            continue
        got = again[again["long_read_kmers"] != FAILED].to_dict("records")
        answers += got
        rows += [{**{k: r[k] for k in PLACE}, "round": i + 1, **{k: r[k] for k in ANSWER}} for r in got]
        todo = again.loc[again["long_read_kmers"] == FAILED, PLACE]
        print(f"round {i + 1}: {len(got)} places answered, {len(todo)} without an answer", flush=True)
        if not len(todo):
            break
    rows += [{**r, "round": "", **{k: "" for k in ANSWER}, "verdict": FAILED, "long_read_kmers": FAILED} for r in todo.to_dict("records")]
    pd.DataFrame(rows).to_csv(log, sep="\t", index=False)
    if answers:
        filled(points, answers).to_csv(ppath, sep="\t", index=False)
    return 3 if len(todo) else 0


# ---- tables --------------------------------------------------------------------------------------

def issue_at(issues: pd.DataFrame, contig: str, start: str, end: str) -> str:
    """The wrong base or false join that a run's issue list holds at exactly this place."""
    hit = issues[(issues["contig"] == contig) & (issues["start"] == start) & (issues["end"] == end)
                 & issues["class"].isin(["BASE_ERROR", "FALSE_JOIN"])]
    if not len(hit):
        return "none"
    return "; ".join(f"{r['class']}, {r['confidence']}, score {r['score']}, {r['channel']} ({r['id']})" for r in hit.to_dict("records"))


def tables(a) -> int:
    D, root, again, out = Path(a.data), Path(a.root), Path(a.again), Path(a.out)
    stored, answered = D / "work" / "rung6" / "NA19240_long", root / "work" / "rung6" / "NA19240_long"

    # 1. the places whose row differs between the two tables of long-read answers
    p0, p1 = read_cells(stored / "unsupported_points.tsv"), read_cells(answered / "unsupported_points.tsv")
    assert (p0[PLACE].values == p1[PLACE].values).all(), "the two runs did not ask about the same places"
    i0, i1 = read_cells(stored / "issues.tsv"), read_cells(answered / "issues.tsv")
    as_written = [pd.read_csv(r / "issues.tsv", sep="\t", dtype=str, keep_default_na=False) for r in (stored, answered)]
    rows = []
    for j in p0.index[(p0 != p1).any(axis=1)]:
        for table, p, issues in (("stored run", p0, as_written[0]), ("every request answered", p1, as_written[1])):
            r = p.loc[j]
            rows.append({**{k: r[k] for k in PLACE}, "table": table, **{k: r[k] for k in ANSWER},
                         "issue_at_this_place": issue_at(issues, r["contig"], r["start"], r["end"])})
    pd.DataFrame(rows).to_csv(out / "long_answered_places.tsv", sep="\t", index=False)

    # 2. the tables of the two runs and of their scores, as bags of rows
    rows = []

    def compare(name, t0, t1, compared, columns=None, same_file=None):
        rows.append({"table": name, "compared": compared, **rows_compared(t0, t1, columns), "the_same_file_byte_for_byte": same_file})

    def same_bytes(x: Path, y: Path) -> str:
        return "yes" if x.read_bytes() == y.read_bytes() else "no"

    compare("unsupported_points.tsv", p0, p1, "every column", same_file=same_bytes(stored / "unsupported_points.tsv", answered / "unsupported_points.tsv"))
    for name in ("joins.tsv", "cn_segments.tsv", "depth_anomalies.tsv", "hapmer_sequences.tsv", "hapmer_pieces.tsv", "hapmer_switches.tsv",
                 "missing_clusters.tsv"):
        compare(name, read_cells(stored / name), read_cells(answered / name), "every column", same_file=same_bytes(stored / name, answered / name))
    call = "the call: sequence, place, class, role, confidence, score and channel"
    same = same_bytes(stored / "issues.tsv", answered / "issues.tsv")
    compare("issues.tsv", i0, i1, call, CALL, same)
    for what, pick in (("of the missing-sequence channel (S2)", lambda t: t["channel"] == "S2"),
                       ("of the copy-number channel and the hapmer channel (S1, S3)", lambda t: t["channel"].isin(["S1", "S3"])),
                       ("made or changed with long reads (S4, S1+S4)", lambda t: t["channel"].isin(["S4", "S1+S4"]))):
        compare(f"issues.tsv, {what}", i0[pick(i0)], i1[pick(i1)], call, CALL, same)
    compare("issues.tsv", i0, i1, "the call and the text of summary and evidence", CALL + ["summary", "evidence"], same)
    for name in ("cn_scores", "missing_clusters", "unread_kmers", "segments"):
        x, y = Path(f"{stored}.eval.{name}.tsv"), Path(f"{answered}.eval.{name}.tsv")
        compare(f"NA19240_long.eval.{name}.tsv", read_cells(x), read_cells(y), "every column", same_file=same_bytes(x, y))
    x, y = Path(f"{stored}.eval.cn_issues.tsv"), Path(f"{answered}.eval.cn_issues.tsv")
    t0, t1 = read_cells(x), read_cells(y)
    compare("NA19240_long.eval.cn_issues.tsv", t0, t1, "every column but the issue's number in its list", [c for c in t0.columns if c != "id"],
            same_bytes(x, y))
    pd.DataFrame(rows).to_csv(out / "long_answered_run.tsv", sep="\t", index=False)

    # 3. every file that tables.py and after.py wrote from the stand-in root, beside the committed one
    files, cells, unexpected = [], [], []
    for f in sorted(again.iterdir()):
        if not f.is_file():
            continue
        text = f.read_text()
        if f.name.startswith("run_") and f.suffix == ".json":
            text = text.replace(str(root), "DATA").replace(str(D), "DATA")  # the stand-in root may lie under the data root
        c = out / f.name
        if not c.is_file():
            files.append({"file": f.name, "the_same_byte_for_byte": "not in the record", "cells": "", "cells_that_differ": "",
                          "of_them_counts": "", "of_them_times_and_dates": ""})
            unexpected.append(f.name)
            continue
        committed = c.read_text()
        n, differ = cells_compared(f.name, committed, text)
        counts = sum(d["kind"] not in ("time", "date") for d in differ)
        files.append({"file": f.name, "the_same_byte_for_byte": "yes" if committed == text else "no", "cells": n,
                      "cells_that_differ": len(differ), "of_them_counts": counts, "of_them_times_and_dates": len(differ) - counts})
        cells += differ
        of_long = f.name in OF_THE_LONG_RUN or f.name.startswith(("na19240_long_", "after_long_reads_"))
        if committed != text and not of_long:
            unexpected.append(f.name)
    pd.DataFrame(files).to_csv(out / "long_answered_record.tsv", sep="\t", index=False)
    pd.DataFrame(cells, columns=["file", "row", "column", "committed", "made_again", "kind"]).to_csv(out / "long_answered_cells.tsv", sep="\t", index=False)

    # 4. the summary and the parameters of the run made again, under their own names
    shutil.copyfile(again / "summary_long.json", out / "summary_long_answered.json")
    text = (again / "run_long.json").read_text().replace(str(root), "DATA").replace(str(D), "DATA")
    info = json.loads(text)
    inputs = [x["path"] for x in info.get("asm", [])] + list(info.get("databases", {}).values())
    assert all(p.startswith("DATA/") for p in inputs), "an input of the run made again is not named under DATA"
    (out / "run_long_answered.json").write_text(text)

    t = pd.DataFrame(files)
    print(f"{len(t)} files made again; {int((t['the_same_byte_for_byte'] == 'yes').sum())} the same byte for byte as committed")
    print(pd.DataFrame(cells).to_string(index=False) if cells else "no cell differs")
    if unexpected:
        print(f"differs, and does not describe the run with long reads: {unexpected}", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("ask")
    p.add_argument("run", help="a copy of the stored run with long reads")
    p.add_argument("--src", required=True, help="src/ of the code to ask with: the frozen commit")
    p.add_argument("--bam", required=True, help="the alignment file the run was given (path or address)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--rounds", type=int, default=len(PAUSES))
    p = sub.add_parser("tables")
    for name in ("data", "root", "again", "out"):
        p.add_argument(name)
    a = ap.parse_args()
    return ask(a) if a.command == "ask" else tables(a)


if __name__ == "__main__":
    raise SystemExit(main())
