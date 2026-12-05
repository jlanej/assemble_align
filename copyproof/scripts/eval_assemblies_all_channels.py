#!/usr/bin/env python3
"""The scores of eval_assemblies.py with every channel counted.

scripts/eval_assemblies.py was frozen for the held-out test on NA19240
(experiments/2026-11-14_na19240_heldout) and scores the copy-number issues whose channel is
exactly S1. In a run with long reads the audit marks the issues it looked at S1+S4, so the frozen
script leaves them out, both from the issues it counts and from what it counts as found. This
script runs the frozen script's own code, unchanged, with those issues counted as well.

It takes the same arguments and writes the same tables under PREFIX.all_channels, so the two sets
lie side by side and neither overwrites the other:

  eval_assemblies.py              --run RUN_DIR --refs A B --out PREFIX
  eval_assemblies_all_channels.py --run RUN_DIR --refs A B --out PREFIX

On a run without long reads no issue is marked, and the two write the same tables.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eval_assemblies  # noqa: E402  (the frozen script; it is not changed)

_read_csv = pd.read_csv


def read_issues_as_one_channel(path, *args, **kwargs):
    """pandas.read_csv, except that the channel S1+S4 of an issue table is read as S1. The frozen
    script reads a run's issues with this call and keeps those whose channel is S1."""
    table = _read_csv(path, *args, **kwargs)
    if Path(str(path)).name == "issues.tsv":
        table["channel"] = table["channel"].replace("S1+S4", "S1")
    return table


def main() -> None:
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--out")
    known, rest = ap.parse_known_args()
    if known.out:
        sys.argv = [sys.argv[0], *rest, "--out", known.out + ".all_channels"]
    pd.read_csv = read_issues_as_one_channel
    eval_assemblies.main()


if __name__ == "__main__":
    main()
