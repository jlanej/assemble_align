#!/usr/bin/env python3
"""What is made of a sample when the driver has finished its stages: one command, in a fixed order.

  after_a_sample.py DATA SAMPLE [--work pilot] [--only STEP ...] [--dry-run]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7). It adds nothing of
its own: it calls the scripts that section 7 names, in the order of PLAN.md ("Part 1 as it is
run"), each once, and writes down that a step is done (SAMPLE_DIR/done_after/STEP). Every step's
output goes to SAMPLE_DIR/logs/after.STEP.log.

  cards       the card of every high-confidence issue                       cards_for_every_issue.py
  witness     what the parents' reads hold at the places asked of the
              long reads                                                    parents_as_a_witness.py
  list        the places that the release's own reads do not support        the_list.py
  mito        whether the sequence of 16 to 17 kb is the mitochondrial one  mitochondrial.py
  depth       the stretches of excess depth, apart from the list            collapse_candidates.py
  sheets      the long reads at each listed place, and the corrections      evidence_sheet.py
  support     the listed wrong bases with every witness, step by step       wrong_bases_by_their_support.py
  every       the run with long reads once more, every place asked          long_run_every_place.py
  again       cards, witness, list, sheets and support once more from that
              run, into folders of their own (only where `every` made a run)
  asked       the long reads read by read at every place that the fullest
              run asked about (the second pass where there is one), and the
              release's bases that only part of its long reads hold         reads_at_every_place_asked.py
  counted     the list once more, and that of the second pass where there
              is one: each wrong base with the long reads that its sheet
              counted. Nothing else of a list changes by it                 the_list.py --evidence
  alleles     each list once more, into a folder of its own, with a missing
              allele as one row and its position from the sheets' table of
              corrections. The first list stays as it is                    an_allele_a_row.py

The steps `support` and `asked` were added on 2026-12-21 after the first pilot sample's results had
been seen; what they make was looked at afterwards. The step `counted` was added on 2026-12-22,
after the results of all five samples of part 1 and a review of the method (the_list.py, "The long
reads at a wrong base"). The step `alleles` was added on 2026-12-24, after the record of part 1,
by a rule that was written before a row was made by it (PREREGISTRATION.md, section 7).

HPRC's own calls and its annotation of the release are given to the list where their folders are on
the drive (DATA/hprc_r2/SAMPLE/qc and annot): a named sample's are, after its stages; a chosen
sample's are fetched by hand when they may be opened (section 5, and the maintainer's word).

A chosen sample's other assemblies are in the second judge's scan (`judges/scan`). Where that scan
is on the drive, the witness step also asks it about the assemblies of which `judges.tsv` says
that they can judge bases, and sets what they hold beside the parents (added on 2026-12-22, after
HG01258 had finished its declared stages and before a list of it was made). So the second judge is
run before this script, and its scan kept until this script is done.

The steps read the sample's track and its reads' databases, so they run before the sample is
cleaned. They may run while the driver works on the next sample. Only the second pass starts the
engine, for the moment it takes to cut the places' sequences out of the release; the driver, which
waits for other engine jobs, may wait that long before a stage.
"""

from __future__ import annotations

import argparse
import csv
import shlex
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EVERY = "long_every_place"
STEPS = ["cards", "witness", "list", "mito", "depth", "sheets", "support", "every", "again", "asked", "counted", "alleles"]
ANEW = "_an_allele_a_row"  # what the folder of a list with an allele a row adds to the name of the folder of its first list
FOR_BASES = "copies and bases"  # how judges.tsv starts what an assembly can judge when it can judge bases


def judges_for_bases(sample: str, table: Path = HERE / "judges.tsv") -> list[str]:
    """The other assemblies of a chosen sample of which judges.tsv says that they can judge bases and not copies alone."""
    with open(table, newline="") as f:
        return [r["judge"] for r in csv.DictReader(f, delimiter="\t") if r["sample"] == sample and r["what_it_can_judge"].startswith(FOR_BASES)]


def commands(data: Path, sample: str, work: str) -> dict[str, list[list]]:
    """Each step's commands. Those of `again` are run only when the second pass has made its run; `asked` reads at the
    places of the second pass when it has, and of the declared run when not."""
    py, w, release = sys.executable, data / "work" / work / sample, data / "hprc_r2" / sample
    reference = data / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"

    def listing(out: Path, long_run: str, sheets_of: Path | None = None) -> list:
        cmd = [py, HERE / "the_list.py", sample, w, out, "--witness", out / f"{sample}.parents_as_a_witness.tsv", "--long-run", long_run]
        for flag, folder in (("--qc", release / "qc"), ("--annot", release / "annot")):
            if folder.is_dir():
                cmd += [flag, folder]
        return cmd + (["--evidence", sheets_of / f"{sample}.evidence.tsv"] if sheets_of else [])

    def sheets(out: Path, of: Path) -> list:
        return [py, HERE / "evidence_sheet.py", sample, w, release, of / f"{sample}.not_supported_by_its_reads.tsv", out, "--fetch"]

    def support(of: Path, sheets_of: Path) -> list:
        return [py, HERE / "wrong_bases_by_their_support.py", sample, of, sheets_of, of]

    def anew(of: Path, sheets_of: Path) -> list:  # HPRC's calls are read at an allele's new position where the first list read them
        cmd = [py, HERE / "an_allele_a_row.py", sample, of / f"{sample}.not_supported_by_its_reads.tsv", sheets_of / f"{sample}.corrections.tsv",
               of.with_name(of.name + ANEW)]
        return cmd + (["--qc", release / "qc"] if (release / "qc").is_dir() else [])

    first, second = w / "list", w / "list_every_place"
    # a named sample without parents: its two other assemblies are in a scan of their own, made for the scoring
    of_labels = ["--scan", w / "labels" / "scan"] if (w / "labels" / "scan.track.bin").is_file() else []
    # a chosen sample: its other assemblies are in the second judge's scan. Those that judges.tsv says can judge bases are a witness
    fit = judges_for_bases(sample)
    if fit and (w / "judges" / "scan.track.bin").is_file():
        of_labels += ["--others-from", w / "judges" / "scan", "--others"] + fit
    fullest = (w / "done" / EVERY).is_file()  # the second pass has made its run
    asked = [py, HERE / "reads_at_every_place_asked.py", sample, w, release, w / ("asked_every_place" if fullest else "asked"),
             "--long-run", EVERY if fullest else "long", "--witness", (second if fullest else first) / f"{sample}.parents_as_a_witness.tsv"]
    for flag, folder in (("--qc", release / "qc"), ("--annot", release / "annot")):
        if folder.is_dir():
            asked += [flag, folder]
    return {
        "cards": [[py, HERE / "cards_for_every_issue.py", w]],
        "witness": [[py, HERE / "parents_as_a_witness.py", sample, w, first / f"{sample}.parents_as_a_witness.tsv"] + of_labels],
        "list": [listing(first, "long")],
        "mito": [[py, HERE / "mitochondrial.py", sample, w, release, reference, first / f"{sample}.mitochondrial_sequence.tsv"]],
        "depth": [[py, HERE / "collapse_candidates.py", "list", sample, w, first / f"{sample}.collapse_candidates.tsv"]],
        "sheets": [sheets(w / "evidence", first)],
        "support": [support(first, w / "evidence")],
        "every": [[py, HERE / "long_run_every_place.py", data, sample, "--work", work]],
        "again": [[py, HERE / "cards_for_every_issue.py", w, "--long-run", EVERY],
                  [py, HERE / "parents_as_a_witness.py", sample, w, second / f"{sample}.parents_as_a_witness.tsv", "--long-run", EVERY] + of_labels,
                  listing(second, EVERY), sheets(w / "evidence_every_place", second), support(second, w / "evidence_every_place")],
        "asked": [asked],
        "counted": [listing(first, "long", w / "evidence")] + ([listing(second, EVERY, w / "evidence_every_place")] if fullest else []),
        "alleles": [anew(first, w / "evidence")] + ([anew(second, w / "evidence_every_place")] if fullest else []),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data", help="the data root")
    ap.add_argument("sample")
    ap.add_argument("--work", default="pilot", help="folder under DATA/work")
    ap.add_argument("--only", nargs="*", default=[], help="these steps only")
    ap.add_argument("--dry-run", action="store_true", help="print the commands and run nothing")
    a = ap.parse_args()
    data = Path(a.data)
    w = data / "work" / a.work / a.sample
    if not a.dry_run and not (w / "done" / "tables").is_file():
        print(f"{a.sample}: the driver has not finished its stages ({w / 'done' / 'tables'}): not running")
        return 3
    for step in [s for s in STEPS if not a.only or s in a.only]:
        done = w / "done_after" / step
        todo = commands(data, a.sample, a.work)  # made anew before each step: `asked` goes by what `every` has made
        if a.dry_run:
            for cmd in todo[step]:
                print(f"    {step}: $ " + " ".join(shlex.quote(str(c)) for c in cmd))
            continue
        if done.is_file():
            continue
        if step == "again" and not (w / "done" / EVERY).is_file():
            print(f"[{time.strftime('%F %T')}] {a.sample}: no second pass was needed or made: nothing to make again", flush=True)
            continue
        t0 = time.time()
        print(f"[{time.strftime('%F %T')}] {a.sample}: {step} starts", flush=True)
        (w / "logs").mkdir(exist_ok=True)
        with open(w / "logs" / f"after.{step}.log", "a") as log:
            for cmd in todo[step]:
                log.write(f"[{time.strftime('%F %T')}] $ " + " ".join(shlex.quote(str(c)) for c in cmd) + "\n")
                log.flush()
                code = subprocess.run([str(c) for c in cmd], stdout=log, stderr=log).returncode
                if code != 0:
                    print(f"[{time.strftime('%F %T')}] {a.sample}: {step} failed (exit {code}); see {w / 'logs' / f'after.{step}.log'}", flush=True)
                    return 2
        done.parent.mkdir(exist_ok=True)
        done.write_text(f"{time.strftime('%F %T')}\t{time.time() - t0:.0f}\n")
        print(f"[{time.strftime('%F %T')}] {a.sample}: {step} finished in {time.time() - t0:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
