#!/usr/bin/env python3
"""Run copyproof on a list of samples, one heavy job at a time, and leave small tables behind.

  run_pilot.py DATA [--samples samples.tsv] [--downloads downloads.tsv] [--work pilot] [--threads 10]
               [--first N] [--only SAMPLE ...] [--stages STAGE ...] [--dry-run] [--floor-gib 150]
               [--rehearsal] [--clean-last] [--final-clean]

The driver of the pilot scan (experiments/2026-12-07_pilot_scan; PLAN.md there says what each
stage is for). It takes the samples in the order of the list and, for each, the stages below in
this order. A stage that has finished leaves a marker and is not run again, so the driver can be
stopped at any time (kill it, or `touch DATA/work/pilot/STOP` to stop after the running stage) and
started again with the same command.

  fetch       the release, the reads (and, for a sample with HGSVC3 assemblies, those assemblies)
  check       every FASTA and CRAM against its published MD5
  count       the reads' k-mers, each person once; a parent's CRAM goes when its database is written
  labels      [named] exact k-mer counts of the two HGSVC3 assemblies
  short       the scored run: the child's reads and, where there are parents, both parents'
  labelscan   [named, no parents] the release scanned once more with the two label sets
  score       [named] scripts/eval_assemblies.py against the two HGSVC3 assemblies
  long        the same run with the release's own long reads (--long-read-bam); places at which a request
              to the alignment file failed are asked again, and the issue list is made from the completed table
  score_long  [named] the same scores for that run, as scored and with every channel counted
  adjudicate  what the release's own long reads hold at every high-confidence issue of `short`
  review      the cards that the blind review may be drawn from
  plant       [named] errors planted in the release, run and scored (HPRC's own calls are fetched here)
  verkko      [named, with parents] the hapmer audit on the HGSVC3 Verkko assembly
  tables      the sample's small tables
  clean       what a command makes again goes: the child's CRAM, the tracks, the planted genome and,
              for a drawn sample, the read databases. Run for a sample when the next one has finished.

The driver refuses to run when the code under test differs from the tag in FROZEN_TAG, and, unless
--rehearsal is given, when the pre-registration has not been pushed (DATA/work/pilot/prereg_pushed).
It removes only files that it fetched or made itself (DATA/work/<work>/<sample>/owned.tsv).
It waits while another copyproof job runs on the machine, and stops when the drive has less free
space than the floor. A stage that reads a remote file (fetch, long, adjudicate, plant's fetch) is
tried three times before its failure stops the driver. Exit status: 0 done, 2 a stage failed, 3 the drive is short of space,
4 stopped on request, 5 refused (code or pre-registration).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
E = REPO / "experiments" / "2026-12-07_pilot_scan"
HELDOUT = REPO / "experiments" / "2026-11-14_na19240_heldout"
STAGES = ["fetch", "check", "count", "labels", "short", "labelscan", "score", "long", "score_long", "adjudicate", "review", "plant",
          "verkko", "tables", "clean"]
# what must be as in the tag: the code under test, and every script whose rule was fixed by an earlier record
FROZEN = ["src", "engine/src", "engine/Cargo.toml", "engine/Cargo.lock", "scripts/run_sample.py", "scripts/eval_assemblies.py",
          "scripts/eval_assemblies_all_channels.py", "scripts/eval_planted.py", "scripts/plant_errors.py", "scripts/paf_to_chain.py",
          "scripts/fetch_manifest.sh", "experiments/2026-11-14_missing_alleles_long_reads/placements.py",
          "experiments/2026-11-14_na19240_heldout/hapmers_against_hprc.py"]
VERKKO_FILES = [("hap1", "vrk-ps-sseq.asm-hap1"), ("hap2", "vrk-ps-sseq.asm-hap2"), ("other", "vrk-ps-sseq.asm-unassigned"),
                ("other", "vrk-ps-sseq.asm-disconnected"), ("other", "vrk-ps-sseq.asm-rdna"), ("other", "ps-sseq.exemplar-ebv"),
                ("other", "ps-sseq.exemplar-mito")]
OTHERS = r"/cp[k] |run_sampl[e]\.py|fetch_manifes[t]\.sh|eval_assemblie[s]|eval_trut[h]\.py|minima[p]2 "  # cannot match this command line


class Stop(Exception):
    def __init__(self, status: int, message: str):
        super().__init__(message)
        self.status = status


def now() -> str:
    return time.strftime("%F %T")


class Driver:
    def __init__(self, a: argparse.Namespace):
        self.a = a
        self.data = Path(a.data)
        self.root = self.data / "work" / a.work
        self.kmerdb = self.data / "kmerdb"
        self.ref = self.data / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
        self.cpk = REPO / "engine" / "target" / "release" / "cpk"
        self.py = sys.executable
        self.dry = a.dry_run
        self.samples = list(csv.DictReader(open(a.samples), delimiter="\t"))
        self.downloads = list(csv.DictReader(open(a.downloads), delimiter="\t"))
        self.env = dict(os.environ, COPYPROOF_ENGINE=str(self.cpk), PYTHONPATH=str(REPO / "src"))

    # ---- small things ---------------------------------------------------------------------------
    def say(self, msg: str) -> None:
        line = f"[{now()}] {msg}"
        print(line, flush=True)
        if not self.dry:
            self.root.mkdir(parents=True, exist_ok=True)
            with open(self.root / "driver.log", "a") as f:
                f.write(line + "\n")

    def w(self, s: dict) -> Path:
        return self.root / s["sample"]

    def free_gib(self) -> float:
        return shutil.disk_usage(self.data).free / 2**30 if self.data.is_dir() else float("nan")

    def sh(self, s: dict, stage: str, cmd, stdout: Path | None = None, shell: bool = False) -> None:
        """One command of a stage. Its output goes to the stage's log; a failure stops the driver."""
        shown = cmd if shell else " ".join(shlex.quote(str(c)) for c in cmd)
        if self.dry:
            print(f"    $ {shown}" + (f" > {stdout}" if stdout else ""))
            return
        log = self.w(s) / "logs" / f"{stage}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a") as err:
            err.write(f"[{now()}] $ {shown}\n")
            err.flush()
            out = open(stdout, "w") if stdout else err
            try:
                r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd] if shell else [str(c) for c in cmd], stdout=out, stderr=err, env=self.env)
            finally:
                if stdout:
                    out.close()
        if r.returncode != 0:
            raise Stop(2, f"{s['sample']}: stage {stage} failed (exit {r.returncode}); see {log}")

    def again(self, s: dict, stage: str, cmd, tries: int = 3, pause: int = 120, **kw) -> None:
        """A command that reads a remote file and takes up where it stopped: a failure is tried again
        before it stops the driver."""
        for i in range(1, tries + 1):
            try:
                return self.sh(s, stage, cmd, **kw)
            except Stop as stop:
                if i == tries:
                    raise
                self.say(f"{stop}; trying again in {pause} s (attempt {i + 1} of {tries})")
                time.sleep(pause)

    def own(self, s: dict, path: Path) -> None:
        """Note a file that this driver fetched or made: only such files are ever removed."""
        if self.dry:
            return
        with open(self.w(s) / "owned.tsv", "a") as f:
            f.write(f"{path.relative_to(self.data)}\n")

    def remove(self, s: dict, path: Path) -> None:
        owned = self.w(s) / "owned.tsv"
        mine = set(owned.read_text().split("\n")) if owned.is_file() else set()
        if self.dry:
            print(f"    remove {path}")
            return
        rel = str(path.resolve().relative_to(self.data.resolve()))
        if rel in mine and path.is_file() and not path.is_symlink():
            size = path.stat().st_size
            path.unlink()
            self.say(f"{s['sample']}: removed {rel} ({size / 2**30:.1f} GiB)")
        elif path.exists():
            self.say(f"{s['sample']}: kept {rel} (not fetched or made by this driver)")

    # ---- what a sample is -------------------------------------------------------------------------
    def trio(self, s: dict) -> bool:
        return s["both_parents_in_nygc_30x"] == "yes"

    def named(self, s: dict) -> bool:
        return s["hgsvc3_assemblies"] == "yes"

    def rows(self, s: dict, stage: str) -> list[dict]:
        return [r for r in self.downloads if r["sample"] == s["sample"] and r["stage"] == stage and r["path_under_DATA"]
                and not r["path_under_DATA"].endswith("/")]

    def release(self, s: dict) -> list[tuple[str, Path]]:
        """(group label, FASTA) of the release's haplotypes: pat and mat, or hap1 and hap2."""
        out = []
        for r in self.rows(s, "fetch"):
            p = r["path_under_DATA"]
            if p.startswith("hprc_r2/") and p.endswith(".fa.gz"):
                out.append((Path(p).name.split("_")[1], self.data / p))
        assert len(out) == 2 and len({l for l, _ in out}) == 2, (s["sample"], out)
        return out

    def people(self, s: dict) -> list[tuple[str, str]]:
        return [("sample", s["sample"])] + ([("mother", s["mother"]), ("father", s["father"])] if self.trio(s) else [])

    def bam(self, s: dict) -> str:
        return next(r["url"] for r in self.downloads if r["sample"] == s["sample"] and r["what"].startswith("the release's own long reads: HiFi"))

    def db(self, person: str) -> Path:
        return self.kmerdb / f"{person}.nygc.cpkdb"

    def exact(self, s: dict, name: str) -> Path:
        return self.kmerdb / f"{s['sample']}.{name}.exact.cpkdb"

    def hgsvc3(self, s: dict) -> tuple[list[tuple[str, Path]], list[Path]]:
        d = self.data / "hgsvc3" / s["sample"]
        verkko = [(label, d / "verkko" / f"{s['sample']}.{kind}.fasta.gz") for label, kind in VERKKO_FILES]
        hifiasm = [d / "hifiasm" / f"{s['sample']}-hifiasm-{h}.fasta.gz" for h in ("hap1", "hap2")]
        return verkko, hifiasm

    def run_args(self, s: dict, labels: bool) -> list:
        args = []
        for label, fa in self.release(s):
            args += ["--asm", f"{label}={fa}"]
        for role, person in self.people(s):
            args += ["--db", f"{role}={self.db(person)}"]
        if labels:  # the label sets ride along: the scoring reads them, the calls do not
            args += ["--db", f"verkko={self.exact(s, 'hgsvc3_verkko')}", "--db", f"hifiasm={self.exact(s, 'hgsvc3_hifiasm')}"]
        return args + ["--reads", self.data / "nygc" / f"{s['sample']}.final.cram", "--reference", self.ref, "--threads", self.a.threads]

    def applies(self, s: dict, stage: str) -> bool:
        if stage in ("labels", "score", "score_long", "plant"):
            return self.named(s)
        if stage == "labelscan":
            return self.named(s) and not self.trio(s)
        if stage == "verkko":
            return self.named(s) and self.trio(s)
        return True

    # ---- the stages -----------------------------------------------------------------------------
    def fetch_rows(self, s: dict, stage: str, rows: list[dict]) -> None:
        w = self.w(s)
        manifest = w / f"manifest.{stage}.tsv"
        new = [r for r in rows if not (self.data / r["path_under_DATA"]).exists()]
        if not self.dry:
            w.mkdir(parents=True, exist_ok=True)
            manifest.write_text("".join(f"{r['url']}\t{r['path_under_DATA']}\n" for r in rows))
        self.again(s, stage, [HERE / "fetch_manifest.sh", manifest, self.data])
        for r in new:
            self.own(s, self.data / r["path_under_DATA"])

    def fetch(self, s: dict) -> None:
        self.fetch_rows(s, "fetch", self.rows(s, "fetch"))

    def check(self, s: dict) -> None:
        if self.dry:
            print("    md5 of every FASTA and CRAM against the published sum")
            return
        rows, bad = [], 0
        for r in self.rows(s, "fetch"):
            p = self.data / r["path_under_DATA"]
            want = r["md5_published"]
            if not want and str(p).endswith(".fa.gz") and Path(str(p) + ".md5").is_file():
                want = Path(str(p) + ".md5").read_text().split()[0]
            if not want:
                continue
            h = hashlib.md5()
            with open(p, "rb") as f:
                for block in iter(lambda: f.read(1 << 24), b""):
                    h.update(block)
            ok = h.hexdigest() == want
            bad += not ok
            rows.append(f"{r['path_under_DATA']}\t{h.hexdigest()}\t{want}\t{'ok' if ok else 'MISMATCH'}\n")
        (self.w(s) / "inputs.md5.tsv").write_text("path_under_DATA\tmd5\tpublished\tsame\n" + "".join(rows))
        if bad or not rows:
            raise Stop(2, f"{s['sample']}: {bad} of {len(rows)} inputs do not match their published MD5")

    def count(self, s: dict) -> None:
        for role, person in self.people(s):
            db, cram = self.db(person), self.data / "nygc" / f"{person}.final.cram"
            if not db.is_file():
                tmp = str(db)[:-len(".cpkdb")] + ".tmp"
                # the command `copyproof run` itself uses for a CRAM, into a database that every run of the sample shares
                self.sh(s, "count", f"samtools fastq -@ 4 -F 0x900 --reference {shlex.quote(str(self.ref))} {shlex.quote(str(cram))} 2>/dev/null"
                        f" | {shlex.quote(str(self.cpk))} count --out {shlex.quote(tmp)} --k 31 --sample 4 --threads {self.a.threads} --genome-size 3.1g -",
                        shell=True)
                if not self.dry:
                    for ext in (".cpkdb", ".hist.tsv", ".json"):
                        Path(tmp + ext).rename(str(db)[:-len(".cpkdb")] + ext)
                        self.own(s, Path(str(db)[:-len(".cpkdb")] + ext))
            if not self.dry:
                header = json.loads(Path(str(db)[:-len(".cpkdb")] + ".json").read_text())["header"]
                want = next((r.get("reads_published", "") for r in self.rows(s, "fetch") if r["path_under_DATA"] == f"nygc/{person}.final.cram"), "")
                if want and int(want) != int(header["records"]):
                    raise Stop(2, f"{s['sample']}: {person} has {header['records']} reads in its database, the index lists {want}")
            if role != "sample":  # a parent's reads are read once
                self.remove(s, cram)

    def count_exact(self, s: dict, stage: str, name: str, fastas: list[Path]) -> None:
        db = self.exact(s, name)
        if db.is_file():
            return
        tmp = str(db)[:-len(".cpkdb")] + ".tmp"
        self.sh(s, stage, [self.cpk, "count", "--exact", "true", "--out", tmp, "--threads", self.a.threads] + fastas)
        if not self.dry:
            for ext in (".cpkdb", ".hist.tsv", ".json"):
                Path(tmp + ext).rename(str(db)[:-len(".cpkdb")] + ext)
                self.own(s, Path(str(db)[:-len(".cpkdb")] + ext))

    def labels(self, s: dict) -> None:
        verkko, hifiasm = self.hgsvc3(s)
        self.count_exact(s, "labels", "hgsvc3_verkko", [p for _, p in verkko])
        self.count_exact(s, "labels", "hgsvc3_hifiasm", hifiasm)

    def short(self, s: dict) -> None:
        out = self.w(s) / "short"
        self.sh(s, "short", [self.py, HERE / "run_sample.py", "--out", out] + self.run_args(s, labels=self.named(s) and self.trio(s)))
        self.own(s, out / "scan.track.bin")

    def labelscan(self, s: dict) -> None:
        # Without parents the pipeline would read two label sets as the parents, so they cannot ride along:
        # the release is scanned once more, with the sample's reads and the two label sets, for the scoring alone.
        prefix = self.w(s) / "labels" / "scan"
        if not self.dry:
            prefix.parent.mkdir(parents=True, exist_ok=True)
        cmd = [self.cpk, "scan", "--out", prefix, "--k", 31, "--sample", 4, "--threads", self.a.threads, "--high-copy", 8]
        for label, fa in self.release(s):
            cmd += ["--asm", f"{label}={fa}"]
        cmd += ["--reads", f"sample={self.db(s['sample'])}", "--reads", f"verkko={self.exact(s, 'hgsvc3_verkko')}",
                "--reads", f"hifiasm={self.exact(s, 'hgsvc3_hifiasm')}"]
        self.sh(s, "labelscan", cmd)
        self.own(s, Path(str(prefix) + ".track.bin"))

    def score_run(self, s: dict, stage: str, run: str, all_channels: bool) -> None:
        w = self.w(s)
        scan = [] if self.trio(s) else ["--scan", w / "labels" / "scan"]
        for script in ["eval_assemblies.py"] + (["eval_assemblies_all_channels.py"] if all_channels else []):
            self.sh(s, stage, [self.py, HERE / script, "--run", w / run, "--refs", "verkko", "hifiasm", "--out", w / f"{run}.eval"] + scan,
                    stdout=w / "logs" / f"{run}.{script[:-3]}.out")

    def score(self, s: dict) -> None:
        self.score_run(s, "score", "short", all_channels=False)

    def long(self, s: dict) -> None:
        w = self.w(s)
        if not self.dry:
            # the scan, the windows and the recruited reads do not depend on the long reads: share them
            (w / "long").mkdir(exist_ok=True)
            for f in list((w / "short").glob("scan.*")) + list((w / "short").glob("windows.*")) + [w / "short" / "unsupported_clusters.tsv", w / "short" / "missing"]:
                link = w / "long" / f.name
                if f.exists() and not link.exists():
                    link.symlink_to(f)
        cmd = ([self.py, HERE / "run_sample.py", "--out", w / "long"] + self.run_args(s, labels=self.named(s) and self.trio(s))
               + ["--long-read-bam", self.bam(s), "--cards", 150])
        self.again(s, "long", cmd)
        # The package asks the alignment file about some 3,000 places, one request each, and does not ask again where a
        # request failed. Those places are asked again here, with the package's own function, and the pipeline then makes
        # the issue list from the completed table (complete_fetches.py says why, and what it checks first).
        points, issues = w / "long" / "unsupported_points.tsv", w / "long" / "issues.tsv"
        self.sh(s, "long", [self.py, E / "complete_fetches.py", w / "long", "--bam", self.bam(s)], stdout=w / "logs" / "long.complete_fetches.out")
        if self.dry:
            print("    (the first command once more, when a place was asked again)")
        elif points.is_file() and points.stat().st_mtime > issues.stat().st_mtime:
            first = w / "long" / "issues.before_asking_again.tsv"  # kept, so that the record can say what the asking changed
            if not first.is_file():
                shutil.copy2(issues, first)
            self.say(f"{s['sample']}: places of the long-read audit were asked again; the issue list is made from the completed table")
            self.again(s, "long", cmd)

    def score_long(self, s: dict) -> None:
        self.score_run(s, "score_long", "long", all_channels=True)

    def adjudicate(self, s: dict) -> None:
        w = self.w(s)
        self.again(s, "adjudicate", [self.py, E / "adjudicate.py", w / "short", w / "adjudication", "--bam", self.bam(s), "--data", self.data,
                                     "--long-run", w / "long"], stdout=w / "logs" / "adjudicate.out")

    def review(self, s: dict) -> None:
        w = self.w(s)
        self.sh(s, "review", [self.py, E / "review.py", "candidates", s["sample"], w, w / "review"])
        for run in ("short", "long"):
            ids = w / "review" / f"ids.{run}.txt"
            if self.dry or (ids.is_file() and ids.read_text().split()):
                self.sh(s, "review", f"{shlex.quote(self.py)} -m copyproof.cli cards --run {shlex.quote(str(w / run))} --out {shlex.quote(str(w / 'review' / ('cards_' + run)))}"
                        f" --id $(cat {shlex.quote(str(ids))})", shell=True)

    def plant(self, s: dict) -> None:
        w, p = self.w(s), self.w(s) / "plant"
        self.fetch_rows(s, "plant", self.rows(s, "plant"))  # HPRC's annotation and its own calls: only now, after the scored run
        (l1, f1), (l2, f2) = self.release(s)
        a = self.data / "hprc_r2" / s["sample"]
        if not self.dry:
            p.mkdir(exist_ok=True)
        self.sh(s, "plant", f"[ -s {shlex.quote(str(p / 'hap_to_hap.paf'))} ] || {{ minimap2 -cx asm5 -t {self.a.threads} {shlex.quote(str(f1))} {shlex.quote(str(f2))}"
                f" > {shlex.quote(str(p / 'hap_to_hap.paf.tmp'))} && mv {shlex.quote(str(p / 'hap_to_hap.paf.tmp'))} {shlex.quote(str(p / 'hap_to_hap.paf'))}; }}", shell=True)
        self.sh(s, "plant", [self.py, HERE / "paf_to_chain.py", p / "hap_to_hap.paf"], stdout=p / "hap_to_hap.chain")
        self.sh(s, "plant", f"cat {shlex.quote(str(a))}/annot/*segdups*.bed > {shlex.quote(str(p / 'segdups.bed'))}", shell=True)
        # the design of rung 2 (seed, spacing and number per cell are the script's defaults), kept away from satellites,
        # from HPRC's own Flagger and NucFlag calls and from what the scored run could not assess
        self.sh(s, "plant", f"{shlex.quote(self.py)} {shlex.quote(str(HERE / 'plant_errors.py'))} --fasta {shlex.quote(str(f1))} {shlex.quote(str(f2))}"
                f" --chain {shlex.quote(str(p / 'hap_to_hap.chain'))} --sd {shlex.quote(str(p / 'segdups.bed'))}"
                f" --avoid {shlex.quote(str(a))}/annot/*[cC]en[sS]at*.bed {shlex.quote(str(a))}/qc/*.bed --assessable {shlex.quote(str(w / 'short' / 'cannot_assess.bed'))}"
                f" --min-length 12000000 --group '{l1}=#1#' --group '{l2}=#2#' --out {shlex.quote(str(p / 'plant1'))}", shell=True, stdout=p / "plant1.log")
        self.own(s, p / "plant1.fa")
        args = ["--asm", f"{l2}={p / 'plant1.fa'}", "--group-map", p / "plant1.groups.tsv"]
        for role, person in self.people(s):
            args += ["--db", f"{role}={self.db(person)}"]
        self.sh(s, "plant", [self.py, HERE / "run_sample.py", "--out", p / "run"] + args
                + ["--reads", self.data / "nygc" / f"{s['sample']}.final.cram", "--reference", self.ref, "--threads", self.a.threads])
        self.own(s, p / "run" / "scan.track.bin")
        self.sh(s, "plant", [self.py, HERE / "eval_planted.py", "--expected", p / "plant1.expected.bed", "--edits", p / "plant1.edits.tsv",
                             "--run", p / "run", "--baseline", w / "short", "--out", p / "run.eval"], stdout=w / "logs" / "plant.eval.out")

    def verkko(self, s: dict) -> None:
        w = self.w(s)
        verkko, _ = self.hgsvc3(s)
        for label, fa in self.release(s):
            self.count_exact(s, "verkko", f"hprc_r2_{label}", [fa])
        args = []
        for label, fa in verkko:
            args += ["--asm", f"{label}={fa}"]
        for role, person in self.people(s):
            args += ["--db", f"{role}={self.db(person)}"]
        args += ["--db", f"hprc_pat={self.exact(s, 'hprc_r2_pat')}", "--db", f"hprc_mat={self.exact(s, 'hprc_r2_mat')}"]
        self.sh(s, "verkko", [self.py, HERE / "run_sample.py", "--out", w / "verkko"] + args + ["--no-missing", "--threads", self.a.threads])
        self.own(s, w / "verkko" / "scan.track.bin")
        self.sh(s, "verkko", [self.py, HELDOUT / "hapmers_against_hprc.py", w / "verkko", w / "verkko.hapmers", "--labels", "mother=hprc_mat",
                              "father=hprc_pat"], stdout=w / "logs" / "verkko.hapmers.out")

    def tables(self, s: dict) -> None:
        self.sh(s, "tables", [self.py, E / "tables.py", "sample", s["sample"], self.w(s)])

    def clean(self, s: dict) -> None:
        w = self.w(s)
        cram = self.data / "nygc" / f"{s['sample']}.final.cram"
        gone = [cram, w / "short" / "scan.track.bin", w / "labels" / "scan.track.bin",
                w / "plant" / "run" / "scan.track.bin", w / "plant" / "plant1.fa", w / "verkko" / "scan.track.bin"]
        if not self.named(s) or self.a.final_clean:  # a named sample keeps its databases until the record is accepted
            for _, person in self.people(s):
                gone += [self.db(person)]
            gone += [self.exact(s, n) for n in ("hgsvc3_verkko", "hgsvc3_hifiasm", "hprc_r2_pat", "hprc_r2_mat")]
        for p in gone:
            self.remove(s, p)

    # ---- the loop -----------------------------------------------------------------------------------
    def guard(self) -> None:
        tag = (E / "FROZEN_TAG").read_text().split()[0]
        diff = subprocess.run(["git", "-C", str(REPO), "diff", "--quiet", tag, "--"] + FROZEN).returncode
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--"] + FROZEN, capture_output=True, text=True).stdout.strip()
        version = (REPO / "src" / "copyproof" / "__init__.py").read_text()
        if diff or dirty or f'"{tag.split("-")[-1]}"' not in version:
            raise Stop(5, f"the code differs from the tag {tag}: not running")
        if not self.cpk.is_file():
            raise Stop(5, f"the engine is not built: {self.cpk}")
        pushed = self.data / "work" / "pilot" / "prereg_pushed"
        if not self.a.rehearsal and not pushed.is_file():
            raise Stop(5, f"the pre-registration is not marked as pushed ({pushed}): not running a pilot sample")
        sha = hashlib.sha256(self.cpk.read_bytes()).hexdigest()
        self.say(f"code is at the tag {tag}; engine sha256 {sha}; {'rehearsal' if self.a.rehearsal else 'pilot'}; work in {self.root}")

    def wait_for_others(self) -> None:
        told = False
        while not self.dry and not self.a.no_wait and subprocess.run(["pgrep", "-f", OTHERS], capture_output=True).returncode == 0:
            if not told:
                self.say("another copyproof job is running on this machine: waiting")
                told = True
            time.sleep(30)

    def is_done(self, s: dict, stage: str) -> bool:
        return (self.w(s) / "done" / stage).is_file()

    def one(self, s: dict, stage: str) -> None:
        if not self.applies(s, stage) or (not self.dry and self.is_done(s, stage)):
            return
        if (self.root / "STOP").is_file():
            raise Stop(4, f"stopped on request before {s['sample']}: {stage} (remove {self.root / 'STOP'} to go on)")
        free = self.free_gib()
        if not self.dry and stage != "clean" and free < self.a.floor_gib:
            raise Stop(3, f"{free:.0f} GiB free on the drive, under the floor of {self.a.floor_gib}: stopped before {s['sample']}: {stage}")
        self.wait_for_others()
        self.say(f"{s['sample']}: {stage} starts ({free:.0f} GiB free)")
        t0 = time.time()
        getattr(self, stage)(s)
        if not self.dry:
            done = self.w(s) / "done"
            done.mkdir(parents=True, exist_ok=True)
            (done / stage).write_text(json.dumps({"finished": now(), "seconds": round(time.time() - t0, 1), "free_gib_after": round(self.free_gib(), 1)}) + "\n")
            with open(self.root / "progress.tsv", "a") as f:
                f.write(f"{now()}\t{s['sample']}\t{stage}\t{time.time() - t0:.0f}\t{self.free_gib():.1f}\n")
        self.say(f"{s['sample']}: {stage} finished in {time.time() - t0:.0f} s")

    def run(self) -> int:
        todo = [s for s in self.samples[:self.a.first or None] if not self.a.only or s["sample"] in self.a.only]
        stages = self.a.stages or STAGES
        try:
            if not self.dry:
                self.guard()
                self.root.mkdir(parents=True, exist_ok=True)
                lock = self.root / "driver.lock"
                if lock.is_file() and subprocess.run(["kill", "-0", lock.read_text().strip() or "0"], capture_output=True).returncode == 0:
                    raise Stop(5, f"another driver is running (pid {lock.read_text().strip()})")
                lock.write_text(str(os.getpid()))
            previous = None
            for s in todo:
                for stage in stages:
                    if stage != "clean":
                        self.one(s, stage)
                # a sample's large files go when the sample after it has finished: its tables can be looked over first
                if "clean" in stages and previous is not None:
                    self.one(previous, "clean")
                previous = s
            if "clean" in stages and previous is not None and (self.a.clean_last or self.a.final_clean):
                self.one(previous, "clean")
            self.say("the list is done")
            return 0
        except Stop as stop:
            self.say(str(stop))
            return stop.status
        finally:
            if not self.dry and (self.root / "driver.lock").is_file() and (self.root / "driver.lock").read_text().strip() == str(os.getpid()):
                (self.root / "driver.lock").unlink()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", help="the data root")
    ap.add_argument("--samples", default=str(E / "samples.tsv"))
    ap.add_argument("--downloads", default=str(E / "downloads.tsv"))
    ap.add_argument("--work", default="pilot", help="folder under DATA/work")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--first", type=int, default=0, help="the first N samples of the list only (part 1 of the pilot is --first 5)")
    ap.add_argument("--only", nargs="*", default=[], help="these samples only")
    ap.add_argument("--stages", nargs="*", default=[], help="these stages only")
    ap.add_argument("--floor-gib", type=float, default=150.0, help="stop when the drive has less free space than this")
    ap.add_argument("--dry-run", action="store_true", help="print every command and run nothing")
    ap.add_argument("--rehearsal", action="store_true", help="a sample that is not a pilot sample: the pre-registration need not be pushed")
    ap.add_argument("--no-wait", action="store_true", help="do not wait for other copyproof jobs on the machine")
    ap.add_argument("--clean-last", action="store_true", help="also clean the last sample of the list")
    ap.add_argument("--final-clean", action="store_true", help="with --stages clean: remove the named samples' databases as well")
    a = ap.parse_args()
    if a.final_clean and a.stages != ["clean"]:
        ap.error("--final-clean goes with --stages clean")
    d = Driver(a)
    if a.final_clean:
        code = 0
        for s in [s for s in d.samples[:a.first or None] if not a.only or s["sample"] in a.only]:
            d.clean(s)
        return code
    return d.run()


if __name__ == "__main__":
    raise SystemExit(main())
