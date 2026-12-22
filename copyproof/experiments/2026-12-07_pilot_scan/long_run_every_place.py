#!/usr/bin/env python3
"""The run with long reads once more, with every qualifying place asked of the long reads.

  long_run_every_place.py DATA SAMPLE [--samples T] [--downloads T] [--work pilot] [--threads 10] [--dry-run] [--even-if-none]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), on a review of the
method that the maintainer asked for. Nothing declared changes: the run with long reads of the
pre-registration stays in `long/` as the driver made it, and the declared tables are made from it.

Why. In a run with long reads the package asks the long reads at the runs of assembly k-mers that
no short read holds, the strongest first, and stops at 3,000 of them (`Config.max_points` in
`copyproof.pipeline`). NA19240 has 4,377 such runs, so the 1,377 weakest, of 4 or 5 unread k-mers
each, were never asked, and a wrong base there could not be found. The script that the driver
calls (`scripts/run_sample.py`) has no option for the number, and it is one of the frozen files:
the driver does not run when it differs from the tag.

What it does. Where a sample has more qualifying runs than 3,000 (`short/unsupported_clusters.tsv`,
by the pipeline's own rule), it runs the driver's command for the `long` stage once more, into
`long_every_place/`, through the frozen script itself: this file calls that script's `main` with
its call of the pipeline wrapped, so that the one setting is replaced and nothing else. The scan,
the windows and the recruited reads are shared with the scored run, as the driver shares them.
Then the declared `complete_fetches.py` asks again where a request failed, as in the `long` stage.
Every place is asked anew, since the package takes an earlier table of answers only for the same
places: about as many requests as there are places, 0.6 s each.

It needs the sample's track and its reads' databases, so it runs before the sample is cleaned, and
not while the driver runs this sample. Writes `long_every_place/` (an issue list among it),
`long_every_place/places_asked.tsv` and the marker `done/long_every_place`.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import importlib.util
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SCRIPTS = REPO / "scripts"
FOLDER = "long_every_place"
DECLARED = 3000  # Config.max_points of the frozen package
EVERY = 1_000_000  # more than any release has: every qualifying run is asked


def qualifying(clusters: pd.DataFrame) -> int:
    """The runs of unread k-mers that the pipeline would ask the long reads about, by its own rule (pipeline.py, step S4)."""
    return int(((clusters["unsupported"] >= clusters["tracked"]) & (clusters["flank_kmers"] >= 10) & (clusters["flank_copies"] >= 0.85)).sum())


def child(cap: int, argv: list[str]) -> None:
    """The frozen script's own main, with one field of its settings replaced."""
    sys.path.insert(0, str(SCRIPTS))
    import run_sample  # the frozen script: it puts the package on the path and builds the settings from its arguments

    frozen = run_sample.run
    run_sample.run = lambda cfg: frozen(dataclasses.replace(cfg, max_points=cap))
    sys.argv = [str(SCRIPTS / "run_sample.py")] + argv
    run_sample.main()


def now() -> str:
    return time.strftime("%F %T")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data", help="the data root")
    ap.add_argument("sample")
    ap.add_argument("--samples", default=str(HERE / "samples_as_run.tsv"))
    ap.add_argument("--downloads", default=str(HERE / "downloads_as_run.tsv"))
    ap.add_argument("--work", default="pilot", help="folder under DATA/work")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--dry-run", action="store_true", help="print the commands and run nothing")
    ap.add_argument("--even-if-none", action="store_true", help="run although no qualifying place was left out")
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("run_pilot", SCRIPTS / "run_pilot.py")
    run_pilot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run_pilot)
    d = run_pilot.Driver(argparse.Namespace(data=a.data, samples=a.samples, downloads=a.downloads, work=a.work, threads=a.threads, dry_run=True))
    s = next((x for x in d.samples if x["sample"] == a.sample), None)
    if s is None:
        raise SystemExit(f"{a.sample} is not in {a.samples}")
    w = d.w(s)
    out, log = w / FOLDER, w / "logs" / f"{FOLDER}.log"
    clusters = w / "short" / "unsupported_clusters.tsv"
    n = qualifying(pd.read_csv(clusters, sep="\t")) if clusters.is_file() else None
    if n is not None:
        print(f"{a.sample}: {n} runs of unread k-mers qualify; the declared run asks the long reads at {min(n, DECLARED)}, and {max(0, n - DECLARED)} are left out")
    cmd = ([sys.executable, Path(__file__).resolve(), "--child", EVERY, "--out", out] + d.run_args(s, labels=d.named(s) and d.trio(s))
           + ["--long-read-bam", d.bam(s), "--cards", 0])
    again = [sys.executable, HERE / "complete_fetches.py", out, "--bam", d.bam(s)]
    if a.dry_run:
        for c in (cmd, again):
            print("    $ " + " ".join(shlex.quote(str(x)) for x in c))
        print("    (the first command once more, when a place was asked again)")
        return 0
    if not (w / "done" / "long").is_file():
        print(f"{a.sample}: its declared run with long reads is not done ({w / 'done' / 'long'}): not running")
        return 3
    if n is not None and n <= DECLARED and not a.even_if_none:
        print(f"{a.sample}: no qualifying place was left out: nothing to run")
        return 0
    if (w / "done" / FOLDER).is_file():
        print(f"{a.sample}: done already ({w / 'done' / FOLDER})")
        return 0
    out.mkdir(exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    # the scan, the windows and the recruited reads do not depend on the long reads: shared, as the driver shares them
    for f in list((w / "short").glob("scan.*")) + list((w / "short").glob("windows.*")) + [w / "short" / "unsupported_clusters.tsv", w / "short" / "missing"]:
        link = out / f.name
        if f.exists() and not link.exists():
            link.symlink_to(f)

    def run(c: list, stdout: Path | None = None, tries: int = 1) -> int:
        for attempt in range(1, tries + 1):
            with open(log, "a") as err:
                err.write(f"[{now()}] $ " + " ".join(shlex.quote(str(x)) for x in c) + "\n")
                err.flush()
                with (open(stdout, "w") if stdout else open(os.devnull, "w")) as so:
                    code = subprocess.run([str(x) for x in c], stdout=so if stdout else err, stderr=err, env=d.env).returncode
            if code == 0 or attempt == tries:
                return code
            time.sleep(120)
        return code

    t0 = time.time()
    print(f"[{now()}] {a.sample}: the run with long reads, every qualifying place, into {out}", flush=True)
    if run(cmd, tries=3) != 0:
        print(f"{a.sample}: the run failed; see {log}")
        return 2
    points, issues = out / "unsupported_points.tsv", out / "issues.tsv"
    code = run(again, stdout=w / "logs" / f"{FOLDER}.complete_fetches.out")
    if code != 0:  # 3: places are left without an answer after every round. As in the driver, the run is not taken as done
        print(f"{a.sample}: asking again ended with status {code}; see {log}. Run this script again to go on")
        return code
    if points.is_file() and points.stat().st_mtime > issues.stat().st_mtime:
        print(f"[{now()}] {a.sample}: places were asked again; the issue list is made from the completed table", flush=True)
        if run(cmd, tries=3) != 0:
            print(f"{a.sample}: the run after asking again failed; see {log}")
            return 2
    # what the second pass asked and found, beside the declared run
    rows = []
    for name, folder in (("the declared run", "long"), ("every qualifying place", FOLDER)):
        p = pd.read_csv(w / folder / "unsupported_points.tsv", sep="\t", dtype={"name": str})
        i = pd.read_csv(w / folder / "issues.tsv", sep="\t")
        asked = p[p["name"].str.startswith("run")]
        rows.append({"sample": a.sample, "run": name, "folder": folder, "runs_that_qualify": n if n is not None else "", "runs_asked": len(asked),
                     "requests_that_failed": int((asked["long_read_kmers"] == "fetch_failed").sum()),
                     **{f"{cls.lower()}_{conf}": int(((i["class"] == cls) & (i["confidence"] == conf) & (i["channel"] == "S1+S4")).sum())
                        for cls in ("BASE_ERROR", "FALSE_JOIN") for conf in ("high", "low")}, "issues": len(i)})
    with open(out / "places_asked.tsv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    (w / "done").mkdir(exist_ok=True)
    (w / "done" / FOLDER).write_text(f"{now()}\t{time.time() - t0:.0f}\n")
    print(f"[{now()}] {a.sample}: done in {time.time() - t0:.0f} s; asked at {rows[1]['runs_asked']} runs, the declared run at {rows[0]['runs_asked']}", flush=True)
    return 0


# Worker processes of the package re-import this file; without the guard each of them would start the run again.
if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--child":
        child(int(sys.argv[2]), sys.argv[3:])
    else:
        raise SystemExit(main())
