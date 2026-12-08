#!/usr/bin/env python3
"""The samples of the pilot scan: three that are named and 17 drawn at random.

  draw.py [OUT_DIR]          (default: the folder of this script)

The draw is made from `data/sample_overlap.tsv` of this repository and from nothing else, so that
anyone gets the same 17 from the same table.

  eligible   HPRC release-2 samples with both parents in the NYGC 30x set, without the two people
             copyproof has already been run on and without the named samples
  seed       SEED below, the day the pilot was asked for; fixed before this script first ran
  draw       every eligible sample gets the SHA-256 of "SEED:SAMPLE"; the samples are put in the
             order of that number, and the first 17 are drawn

A hash is used and not a random-number generator so that the order does not depend on a language,
a library or its version: `printf '20261207:HG00408' | shasum -a 256` gives the number of one
sample. The order of all eligible samples is written out. It is also the order of the reserves:
if a drawn sample cannot be run for a reason that has nothing to do with its results (a file that
is not public or does not match its checksum), the next one in the order takes its place.

Writes draw.tsv (every eligible sample in the order of the draw) and samples.tsv (the 20 samples
of the pilot in the order they are run).
"""

from __future__ import annotations

import csv
import hashlib
import sys
from pathlib import Path

SEED = "20261207"
N_DRAWN = 17
NAMED = ["HG00733", "HG02818", "NA19036"]  # rung 5 of the guide; run first, in this order
ALREADY_RUN = ["HG01943", "NA19240"]  # copyproof has been run on these two people's releases

HERE = Path(__file__).resolve().parent
TABLE = HERE.parents[2] / "data" / "sample_overlap.tsv"
# what the table held when the draw was made; the script stops if the table has changed
TABLE_SHA256 = "e056a99dc83ed905091c8f19e4c02aa692d0ca005db800cdb25b622c63e31dea"
N_RELEASE2, N_BOTH_PARENTS, N_ELIGIBLE = 223, 121, 117


def key(sample: str) -> str:
    return hashlib.sha256(f"{SEED}:{sample}".encode()).hexdigest()


def main() -> None:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    raw = TABLE.read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    if got != TABLE_SHA256:
        sys.exit(f"draw.py: {TABLE.name} has SHA-256 {got}, not the {TABLE_SHA256} the draw was made from")
    rows = list(csv.DictReader(raw.decode().splitlines(), delimiter="\t"))
    by_name = {r["sample"]: r for r in rows}
    release2 = [r for r in rows if r["HPRC_R2"] == "True"]
    both = [r for r in release2 if r["parents_in_NYGC30x"] == "True"]
    left_out = set(NAMED) | set(ALREADY_RUN)
    eligible = sorted(r["sample"] for r in both if r["sample"] not in left_out)
    assert (len(release2), len(both), len(eligible)) == (N_RELEASE2, N_BOTH_PARENTS, N_ELIGIBLE), (len(release2), len(both), len(eligible))
    assert all(n in by_name and by_name[n]["HPRC_R2"] == "True" for n in NAMED)
    order = sorted(eligible, key=key)
    assert len({key(s) for s in eligible}) == len(eligible)

    def describe(s: str) -> dict:
        r = by_name[s]
        trio = r["parents_in_NYGC30x"] == "True"
        return {
            "population": r["population"], "superpopulation": r["superpopulation"], "sex": r["sex"],
            "father": r["father"] if trio else "", "mother": r["mother"] if trio else "",
            "both_parents_in_nygc_30x": "yes" if trio else "no", "nygc_set": r["NYGC30x"],
            "hprc_assembly": r["HPRC_asm"], "hgsvc3_assemblies": "yes" if r["HGSVC3"] == "True" else "no",
        }

    with open(out / "draw.tsv", "w", newline="") as f:
        cols = ["rank", "sample", "drawn", "sha256_of_seed_and_sample", "population", "superpopulation", "sex", "father", "mother",
                "both_parents_in_nygc_30x", "nygc_set", "hprc_assembly", "hgsvc3_assemblies"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i, s in enumerate(order, 1):
            w.writerow({"rank": i, "sample": s, "drawn": "yes" if i <= N_DRAWN else "reserve", "sha256_of_seed_and_sample": key(s),
                        **describe(s)})
    with open(out / "samples.tsv", "w", newline="") as f:
        cols = ["order", "sample", "chosen", "rank_in_the_draw", "population", "superpopulation", "sex", "father", "mother",
                "both_parents_in_nygc_30x", "nygc_set", "hprc_assembly", "hgsvc3_assemblies"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i, s in enumerate(NAMED + order[:N_DRAWN], 1):
            named = s in NAMED
            w.writerow({"order": i, "sample": s, "chosen": "named" if named else "drawn",
                        "rank_in_the_draw": "" if named else order.index(s) + 1, **describe(s)})
    print(f"seed {SEED}; {len(eligible)} eligible; drawn: {' '.join(order[:N_DRAWN])}")
    print(f"first reserves: {' '.join(order[N_DRAWN:N_DRAWN + 5])}")


if __name__ == "__main__":
    main()
