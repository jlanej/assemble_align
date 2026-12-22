#!/usr/bin/env python3
"""Is a release's sequence of 16 to 17 kb the mitochondrial genome?

  mitochondrial.py SAMPLE SAMPLE_DIR RELEASE_DIR REFERENCE.fa OUT.tsv [--name chrM]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7). `the_list.py`
leaves out every place on a sequence of 16 to 17 kb, because a cell holds many copies of the
mitochondrial genome and more reads than one copy is what is expected there. That rule goes by
length alone. This script checks it for a sample: for
every sequence of that length (`short/scan.contigs.tsv`) it gives the share of the sequence's
31-mers that the mitochondrial sequence of a reference holds, on either strand and around the
circle. Two people's mitochondrial genomes differ at some tens of positions, and each such position
changes up to 31 k-mers, so a share of nine tenths is what the same genome of another person gives.

REFERENCE.fa is a plain FASTA with its index (.fai) that names a mitochondrial sequence (`--name`,
chrM by default). The release's files are read through, and nothing is written beside them or the
reference. Writes one row per sequence of that length; no row when the release has none.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path

K = 31
LENGTH = (16_000, 17_000)  # the same as MITOCHONDRIAL in the_list.py
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def kmers(seq: str) -> set[str]:
    """The k-mers of a circular sequence, each as the smaller of itself and its reverse complement."""
    around = seq + seq[:K - 1]
    out = set()
    for i in range(len(seq)):
        x = around[i:i + K]
        if len(x) == K and set(x) <= set("ACGT"):
            out.add(min(x, x.translate(COMPLEMENT)[::-1]))
    return out


def one_sequence(fasta: Path, name: str) -> str:
    """A sequence of a FASTA. Nothing is written beside the file: a plain file is read at the place its index
    (.fai) gives, a compressed one is read through from its start."""
    if not str(fasta).endswith(".gz"):
        for line in open(str(fasta) + ".fai"):
            f = line.rstrip("\n").split("\t")
            if f[0] == name:
                length, offset, line_bases, line_width = (int(x) for x in f[1:5])
                with open(fasta, "rb") as fh:
                    fh.seek(offset)
                    raw = fh.read(length + (length // line_bases + 1) * (line_width - line_bases))
                return "".join(raw.decode().split())[:length].upper()
        return ""
    found, lines = False, []
    with gzip.open(fasta, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if found:
                    break
                found = line[1:].split()[0] == name
            elif found:
                lines.append(line.strip())
    return "".join(lines).upper()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("release_dir")
    ap.add_argument("reference")
    ap.add_argument("out")
    ap.add_argument("--name", default="chrM", help="the mitochondrial sequence's name in the reference")
    a = ap.parse_args()
    reference = one_sequence(Path(a.reference), a.name)
    if not reference:
        raise SystemExit(f"{a.reference} has no sequence {a.name}")
    known = kmers(reference)
    rows = []
    for r in csv.DictReader(open(Path(a.sample_dir) / "short" / "scan.contigs.tsv"), delimiter="\t"):
        if not LENGTH[0] <= int(r["length"]) <= LENGTH[1]:
            continue
        for fa in sorted(Path(a.release_dir).glob("*.fa.gz")):
            if r["name"] in {line.split("\t")[0] for line in open(str(fa) + ".fai")}:
                own = kmers(one_sequence(fa, r["name"]))
                rows.append({"sample": a.sample, "sequence": r["name"], "bases": r["length"], "reference": f"{Path(a.reference).name}, {a.name}",
                             "bases_of_the_reference": len(reference), "its_31mers": len(own), "of_them_in_the_reference": len(own & known),
                             "share": f"{len(own & known) / len(own):.3f}" if own else ""})
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "sequence", "bases", "reference", "bases_of_the_reference", "its_31mers", "of_them_in_the_reference", "share"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['sample']}: {r['sequence']}, {int(r['bases']):,} bases: {r['share']} of its 31-mers are in {r['reference']}")
    if not rows:
        print(f"{a.sample}: no sequence of {LENGTH[0]:,} to {LENGTH[1]:,} bases")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
