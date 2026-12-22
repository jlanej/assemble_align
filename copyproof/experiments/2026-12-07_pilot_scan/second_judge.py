#!/usr/bin/env python3
"""A second judge for the two chosen samples: their assemblies from other reads, by the frozen scorer.

  second_judge.py DATA SAMPLE [--dry-run] [--threads 10] [--keep-track]

Added on 2026-12-21, after the pre-registration was pushed and before any pilot sample was run
(PREREGISTRATION.md, section 7). It changes no call and no declared file, and no prediction is
attached to what it reports.

HG01258 and HG02615 were chosen for part 1 because other assemblies of them exist, made from other
reads (`judges.tsv`). The driver takes the two as it takes a drawn sample. This script does for them,
outside the driver, what the driver's stages `labels`, `labelscan` and `score` do for a sample with
HGSVC3 assemblies, with the same commands:

  fetch    the assemblies' files (stage `judges` of downloads_as_run.tsv), each held against the size the
           server gave when the table was made; its SHA-256 is written down, no checksum being published
  count    the exact k-mers of each assembly (`cpk count --exact true`)
  scan     the release once more, with the sample's reads and every judge as a read set
  score    `scripts/eval_assemblies.py` on the scored run, and on the run with long reads also with every
           channel counted, for each pair of judges; a sample with one judge is scored with it alone
  tables   second_judge.tsv: per run and pair, the high-confidence copy-number issues confirmed by each
           judge, by both and by either, and the assessable discordances found
  clean    the scan's track is removed

It must run after the sample's stages and before the sample is cleaned: it reads the sample's read
database, which the driver removes when the sample after it has finished. It does not start while
the driver runs, because the drive takes one heavy job at a time.

`--with NAME=EXACT_DB ...` takes exact databases that exist already as the judges, and `--out` another
folder: for trying the script on a named sample, whose scores the driver has made by its own stages.
With `--beside-the-driver` the step `tables` also sets every table of the scorer beside the one the
driver made for the same run and the same two judges (beside_the_driver.tsv). Tried so on NA19240 on
2026-12-21, with her two HGSVC3 assemblies: `rehearsal/second_judge_on_NA19240*.tsv`.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SCRIPTS = REPO / "scripts"
STEPS = ["fetch", "count", "scan", "score", "tables", "clean"]


def now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


class Judge:
    def __init__(self, a: argparse.Namespace) -> None:
        self.a, self.data, self.dry = a, Path(a.data), a.dry_run
        self.w = self.data / "work" / a.work / a.sample
        self.out = Path(a.out) if a.out else self.w / "judges"
        self.py, self.cpk = sys.executable, REPO / "engine" / "target" / "release" / "cpk"
        self.rows = [r for r in csv.DictReader(open(a.downloads), delimiter="\t") if r["sample"] == a.sample]
        if a.with_:
            self.judges = {x.split("=", 1)[0]: Path(x.split("=", 1)[1]) for x in a.with_}
            self.files = {}
        else:
            self.files = {}
            for r in self.rows:
                if r["stage"] == "judges":
                    self.files.setdefault(r["path_under_DATA"].split("/")[2], []).append(r)
            self.judges = {name: self.data / "kmerdb" / f"{a.sample}.judge_{name}.exact.cpkdb" for name in self.files}
        if not self.judges:
            raise SystemExit(f"{a.sample} has no other assembly in {a.downloads}")
        names = list(self.judges)
        self.pairs = list(itertools.combinations(names, 2)) or [(names[0], names[0])]

    def say(self, msg: str) -> None:
        line = f"[{now()}] {msg}"
        print(line, flush=True)
        if not self.dry:
            self.out.mkdir(parents=True, exist_ok=True)
            with open(self.out / "second_judge.log", "a") as f:
                f.write(line + "\n")

    def sh(self, step: str, cmd: list, stdout: Path | None = None) -> None:
        shown = " ".join(shlex.quote(str(c)) for c in cmd)
        if self.dry:
            print(f"    $ {shown}" + (f" > {stdout}" if stdout else ""))
            return
        log = self.out / "logs" / f"{step}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a") as err:
            err.write(f"[{now()}] $ {shown}\n")
            err.flush()
            out = open(stdout, "w") if stdout else err
            try:
                r = subprocess.run([str(c) for c in cmd], stdout=out, stderr=err)
            finally:
                if stdout:
                    out.close()
        if r.returncode != 0:
            self.say(f"{self.a.sample}: step {step} failed (exit {r.returncode}); see {log}")
            raise SystemExit(2)

    def release(self) -> list[tuple[str, Path]]:
        """(group label, FASTA) of the release's two haplotypes, as the driver names them."""
        out = [(Path(r["path_under_DATA"]).name.split("_")[1], self.data / r["path_under_DATA"]) for r in self.rows
               if r["stage"] == "fetch" and r["path_under_DATA"].startswith("hprc_r2/") and r["path_under_DATA"].endswith(".fa.gz")]
        assert len(out) == 2 and len({label for label, _ in out}) == 2, (self.a.sample, out)
        return out

    # ---- the steps ----------------------------------------------------------------------------------
    def fetch(self) -> None:
        rows = [r for rs in self.files.values() for r in rs]
        if not rows:
            return
        manifest = self.out / "manifest.tsv"
        if not self.dry:
            self.out.mkdir(parents=True, exist_ok=True)
            manifest.write_text("".join(f"{r['url']}\t{r['path_under_DATA']}\n" for r in rows))
        self.sh("fetch", [SCRIPTS / "fetch_manifest.sh", manifest, self.data])
        if self.dry:
            print("    size of every file against the table's, and its sha256 written down")
            return
        lines = ["path_under_DATA\tbytes\tbytes_listed\tsha256\n"]
        for r in rows:
            p = self.data / r["path_under_DATA"]
            h = hashlib.sha256()
            with open(p, "rb") as f:
                for block in iter(lambda: f.read(1 << 24), b""):
                    h.update(block)
            if p.stat().st_size != int(r["bytes"]):
                self.say(f"{r['path_under_DATA']} has {p.stat().st_size} bytes, the table lists {r['bytes']}")
                raise SystemExit(2)
            lines.append(f"{r['path_under_DATA']}\t{p.stat().st_size}\t{r['bytes']}\t{h.hexdigest()}\n")
        (self.out / "inputs.sha256.tsv").write_text("".join(lines))

    def count(self) -> None:
        for name, rows in self.files.items():
            db = self.judges[name]
            if db.is_file() and not self.dry:
                continue
            tmp = str(db)[:-len(".cpkdb")] + ".tmp"
            self.sh("count", [self.cpk, "count", "--exact", "true", "--out", tmp, "--threads", self.a.threads] + [self.data / r["path_under_DATA"] for r in rows])
            if not self.dry:
                for ext in (".cpkdb", ".hist.tsv", ".json"):
                    Path(tmp + ext).rename(str(db)[:-len(".cpkdb")] + ext)

    def scan(self) -> None:
        cmd = [self.cpk, "scan", "--out", self.out / "scan", "--k", 31, "--sample", 4, "--threads", self.a.threads, "--high-copy", 8]
        for label, fa in self.release():
            cmd += ["--asm", f"{label}={fa}"]
        cmd += ["--reads", f"sample={self.data / 'kmerdb' / (self.a.sample + '.nygc.cpkdb')}"]
        for name, db in self.judges.items():
            cmd += ["--reads", f"{name}={db}"]
        self.sh("scan", cmd)

    def score(self) -> None:
        for a, b in self.pairs:
            for run, scripts in (("short", ["eval_assemblies.py"]), ("long", ["eval_assemblies.py", "eval_assemblies_all_channels.py"])):
                for script in scripts:
                    self.sh("score", [self.py, SCRIPTS / script, "--run", self.w / run, "--refs", a, b, "--out", self.out / f"{run}.{a}.{b}",
                                      "--scan", self.out / "scan"], stdout=self.out / "logs" / f"{run}.{a}.{b}.{script[:-3]}.out")

    def tables(self) -> None:
        if self.dry:
            print("    second_judge.tsv, from the scorer's summaries")
            return
        rows = []
        for a, b in self.pairs:
            for run, what in (("short", "the scored run"), ("long", "the run with long reads"), ("long", "the run with long reads, every channel counted")):
                f = self.out / (f"{run}.{a}.{b}" + (".all_channels" if "every channel" in what else "") + ".json")
                j = json.loads(f.read_text())  # the step before wrote one for every run and pair, or it stopped
                only = a == b
                rows.append({"sample": self.a.sample, "run": what, "judge_a": a, "judge_b": "" if only else b,
                             "high_confidence_copy_number_issues": j["high_confidence_cn_issues"],
                             "confirmed_by_a": j["high_confirmed"][a], "confirmed_by_b": "" if only else j["high_confirmed"][b],
                             "confirmed_by_both": "" if only else j["high_confirmed"]["both"], "confirmed_by_either": "" if only else j["high_confirmed"]["either"],
                             "assessable_discordances_of_a": j["assessable_discordances"][a], "found_of_a": j["found"][a],
                             "assessable_discordances_of_b": "" if only else j["assessable_discordances"][b], "found_of_b": "" if only else j["found"][b],
                             "assessable_discordances_of_both": "" if only else j["assessable_discordances"]["both"], "found_of_both": "" if only else j["found"]["both"]})
        with open(self.out / "second_judge.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        if self.a.beside_the_driver:
            beside = []
            for a, b in self.pairs:
                for run, mine, theirs in (("short", f"short.{a}.{b}", "short.eval"), ("long", f"long.{a}.{b}", "long.eval"),
                                          ("long, every channel counted", f"long.{a}.{b}.all_channels", "long.eval.all_channels")):
                    for table in ("cn_scores", "cn_issues", "segments", "missing_clusters", "unread_kmers"):
                        x, y = self.out / f"{mine}.{table}.tsv", self.w.parent / self.a.sample / f"{theirs}.{table}.tsv"
                        if x.is_file() and y.is_file():
                            lines_x, lines_y = x.read_text().split("\n"), y.read_text().split("\n")
                            beside.append({"sample": self.a.sample, "run": run, "judges": f"{a}, {b}", "table": table, "lines": len(lines_x) - 1,
                                           "the_same_as_the_drivers_line_for_line": "yes" if lines_x == lines_y else "no"})
            with open(self.out / "beside_the_driver.tsv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=["sample", "run", "judges", "table", "lines", "the_same_as_the_drivers_line_for_line"], delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(beside)

    def clean(self) -> None:
        track = self.out / "scan.track.bin"
        if self.dry or self.a.keep_track:
            print(f"    remove {track}" if self.dry else f"kept {track}")
            return
        if track.is_file():
            size = track.stat().st_size
            track.unlink()
            self.say(f"{self.a.sample}: removed the second judge's track ({size / 2**30:.1f} GiB)")

    def run(self) -> int:
        for lock in sorted((self.data / "work").glob("*/driver.lock")) if not self.dry else []:  # the pilot's driver and a rehearsal's
            try:
                os.kill(int(lock.read_text().strip()), 0)
                print(f"the driver is running ({lock}): the drive takes one heavy job at a time")
                return 4
            except (ProcessLookupError, ValueError):
                pass
        missing = [run for run in ("short", "long") if not (self.w / run / "issues.tsv").is_file()]
        if missing and not self.dry:  # the scorer needs both runs: nothing is fetched, scanned or marked as done without them
            print(f"{self.a.sample} has no issues of the run{'s' if len(missing) > 1 else ''} {' and '.join(missing)} in {self.w}: its stages have not all run")
            return 3
        self.say(f"{self.a.sample}: judges {', '.join(self.judges)}; pairs {', '.join(a if a == b else a + ' and ' + b for a, b in self.pairs)}; into {self.out}")
        for step in STEPS:
            done = self.out / "done" / step
            if not self.dry and done.is_file():
                continue
            self.say(f"{self.a.sample}: {step} starts")
            t0 = time.time()
            getattr(self, step)()
            if not self.dry:
                done.parent.mkdir(parents=True, exist_ok=True)
                done.write_text(f"{now()}\t{time.time() - t0:.0f}\n")
                self.say(f"{self.a.sample}: {step} finished in {time.time() - t0:.0f} s")
        return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data", help="the data root")
    ap.add_argument("sample")
    ap.add_argument("--downloads", default=str(HERE / "downloads_as_run.tsv"))
    ap.add_argument("--work", default="pilot", help="folder under DATA/work")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--dry-run", action="store_true", help="print every command and run nothing")
    ap.add_argument("--keep-track", action="store_true", help="do not remove the scan's track at the end")
    ap.add_argument("--with", dest="with_", nargs="*", default=[], metavar="NAME=EXACT_DB", help="judges given as exact databases that exist already")
    ap.add_argument("--out", help="another folder than DATA/work/pilot/SAMPLE/judges")
    ap.add_argument("--beside-the-driver", action="store_true", help="also compare the scorer's tables with those the driver made for the sample")
    return Judge(ap.parse_args()).run()


if __name__ == "__main__":
    sys.exit(main())
