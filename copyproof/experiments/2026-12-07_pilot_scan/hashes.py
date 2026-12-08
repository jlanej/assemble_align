#!/usr/bin/env python3
"""One block of prereg.sha256: the SHA-256 of every declared file as it stands, under a line that
says when and why the block was added.

  hashes.py "WHEN AND WHY" >> prereg.sha256

Declared files are the documents, tables and scripts of this folder (the rehearsal's tables among
them), the driver and its test, and the files of earlier records that the pilot runs or reads
unchanged. The notebook entry of the held-out
test, which must not change, is hashed as its record hashed it: the text from its heading up to
the next heading. The engine is named by the checksum of the binary when it is built.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OWN = ["PREREGISTRATION.md", "PLAN.md", "FROZEN_TAG", "draw.py", "draw.tsv", "samples.tsv", "downloads.py", "downloads.tsv", "downloads_by_sample.tsv",
       "budget.py", "disk_budget.tsv", "predictions.py", "predictions.tsv", "adjudicate.py", "complete_fetches.py", "review.py", "tables.py",
       "hashes.py", "rehearsal.py", "rehearsal_samples.tsv", "rehearsal_downloads.tsv"]
OTHERS = ["scripts/run_pilot.py", "tests/test_pilot.py", "scripts/run_sample.py", "scripts/eval_assemblies.py", "scripts/eval_assemblies_all_channels.py",
          "scripts/eval_planted.py", "scripts/plant_errors.py", "scripts/paf_to_chain.py", "scripts/fetch_manifest.sh",
          "experiments/2026-11-14_missing_alleles_long_reads/placements.py", "experiments/2026-11-14_na19240_heldout/hapmers_against_hprc.py",
          "experiments/2026-11-14_na19240_heldout/predictions.tsv", "experiments/2026-11-14_na19240_heldout/verkko_hapmers_summary.tsv",
          "experiments/2026-11-14_na19240_heldout/verkko_hapmers_sequences.tsv",
          "experiments/2026-12-04_part_of_cells_label/events_by_long_reads.tsv",
          "experiments/2026-12-04_part_of_cells_label/issues_with_and_without.tsv", "../data/sample_overlap.tsv"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    print(f"# {sys.argv[1]}")
    for name in OWN + sorted(f"rehearsal/{f.name}" for f in (HERE / "rehearsal").glob("*.tsv")):  # the rehearsal's tables hold the anchors
        print(f"{sha(HERE / name)}  experiments/{HERE.name}/{name}")
    for name in OTHERS:
        print(f"{sha(REPO / name)}  {name}")
    lines = (REPO / "NOTEBOOK.md").read_text().split("\n")
    i = next(k for k, line in enumerate(lines) if line.startswith("### 2026-11-14 (p)"))
    j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("### "))
    entry = "\n".join(lines[i:j]) + "\n"
    print(f"{hashlib.sha256(entry.encode()).hexdigest()}  NOTEBOOK.md entry p (unchanged since 2026-11-14)")
    cpk = REPO / "engine" / "target" / "release" / "cpk"
    if cpk.is_file():
        print(f"{sha(cpk)}  engine/target/release/cpk (built from the tag; not in git)")


if __name__ == "__main__":
    main()
