#!/usr/bin/env python3
"""The evidence card of every high-confidence issue of a sample, drawn while the sample's track is there.

  cards_for_every_issue.py SAMPLE_DIR [--long-run FOLDER] [--dry-run]

Added on 2026-12-21, after the pre-registration was pushed (2026-12-08) and before the first pilot
sample was run. It changes no call, no rule and no declared file.

Why. The list that the pilot is to give per release names every place that the release's own reads
do not support, and each place should come with its picture. As declared, the driver draws cards for
the candidates of the review and for the 150 best-scoring issues of the run with long reads: 29 of
the 708 listed places of NA19240 in the rehearsal (`rehearsal/the_list_counts.tsv`, `with_a_card`).
`copyproof cards` reads the run's track, and the
driver removes a sample's track when the sample after it has finished. So the cards are drawn in
between, by this script, with the package's own command:

  SAMPLE_DIR/cards/short   every high-confidence issue of the scored run
  SAMPLE_DIR/cards/long    the high-confidence issues that only the run with long reads has: its
                           joins, and the wrong bases that neither kind of read holds

A card of the same issue from an earlier call is drawn again. About 0.14 s and 90 kB a card in the
rehearsal, so some 2,000 cards, 5 minutes and 0.2 GiB a sample.

With --long-run, the places of another run with long reads are drawn, into a folder of its name:
`long_every_place`, the second pass that asks the long reads at every qualifying place
(`long_run_every_place.py`). Its issues are numbered anew, so its cards are not those of `long`.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PLACE = ["contig", "start", "end", "class"]


def high(run: Path) -> pd.DataFrame:
    issues = pd.read_csv(run / "issues.tsv", sep="\t", dtype={"contig": str})
    return issues[issues["confidence"] == "high"]


def chosen(sample_dir: Path, long_run: str = "long") -> dict[str, list[str]]:
    """The ids whose cards are drawn, run by run."""
    short, long_ = high(sample_dir / "short"), high(sample_dir / long_run)
    in_short = set(map(tuple, short[PLACE].itertuples(index=False)))
    only_long = long_.loc[np.array([tuple(r) not in in_short for r in long_[PLACE].itertuples(index=False)], dtype=bool)]
    return {"short": list(short["id"]), long_run: list(only_long["id"])}


def main() -> int:
    args = [a for a in sys.argv[1:] if a != "--dry-run"]
    long_run = args.pop(args.index("--long-run") + 1) if "--long-run" in args else "long"
    w = Path([a for a in args if a != "--long-run"][0])
    for run, ids in chosen(w, long_run).items():
        out = w / "cards" / run
        print(f"{run}: {len(ids)} cards into {out}")
        if "--dry-run" in sys.argv or not ids:
            continue
        if not (w / run / "scan.track.bin").exists():
            print(f"the track of the run is gone ({w / run / 'scan.track.bin'}): no card can be drawn")
            return 2
        env = dict(os.environ, PYTHONPATH=str(REPO / "src"))  # the package as the tag has it, not an installed copy
        subprocess.run([sys.executable, "-m", "copyproof.cli", "cards", "--run", str(w / run), "--out", str(out), "--id"] + ids, check=True, env=env)
        drawn = len(list(out.glob("*.png")))
        if drawn < len(ids):
            print(f"{run}: {drawn} of {len(ids)} cards were drawn")
            return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
