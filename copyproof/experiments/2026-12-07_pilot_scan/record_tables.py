#!/usr/bin/env python3
"""The tables of a part's record that the declared script does not copy: taken from the drive as they are.

  record_tables.py DATA OUT_DIR [--samples samples_as_run.tsv] [--first N] [--work pilot]

Added on 2026-12-22 for the record of part 1. `tables.py pilot` copies the declared tables into
the record. What was added since 2026-12-21 (PREREGISTRATION.md, section 7) writes its tables into
each sample's folder on the data drive, and the record cites numbers from them. This script copies
those tables into the repository, byte for byte, so that every number of the record has its table
beside it. It computes nothing.

For each sample, in the order of the list as run, it takes the files named below from
DATA/work/pilot/SAMPLE. Where a sample has a second pass, the tables of the list, of the sheets
and of the long reads read by read are those of the second pass (`list_every_place`,
`evidence_every_place`, `asked_every_place`), and the counts of the list from the declared run's
places are copied beside them. The list with a missing allele as one row (`an_allele_a_row.py`,
since 2026-12-24) lies in a folder of its own beside the first list, and its files carry the names
of the first list's: in the record they are named `...an_allele_a_row...`, beside the first. A file that a sample does not have is left out and named in
FILES.tsv as missing; a file that holds a local path is not copied, and the script ends with an
error: the repository holds none.

Writes OUT_DIR/SAMPLE.* and OUT_DIR/FILES.tsv: a row a file with the sample, where it lay under the
sample's folder, the script that made it, its bytes and its SHA-256.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCAL = re.compile(b"|".join(b"/" + top + b"/" for top in (b"Users", b"Volumes", b"home", b"private", b"tmp")))  # a path that starts at a machine's root
# (the folder, by what it holds; the file under it, with {s} for the sample; the name in the record; the script that made it)
TABLES = [
    ("", "inputs.md5.tsv", "{s}.inputs.md5.tsv", "scripts/run_pilot.py, stage check"),
    ("", "checks_after_the_scored_run.tsv", "{s}.checks_after_the_scored_run.tsv", "checks_after_the_scored_run.py"),
    ("", "tables/issues_by_class.tsv", "{s}.issues_by_class.tsv", "tables.py sample, the driver's stage tables"),
    ("", "short.eval.missing_clusters.tsv", "{s}.short.eval.missing_clusters.tsv", "scripts/eval_assemblies.py, the driver's stage score"),
    ("", "short.eval.unread_kmers.tsv", "{s}.short.eval.unread_kmers.tsv", "scripts/eval_assemblies.py, the driver's stage score"),
    ("", "long.eval.cn_scores.tsv", "{s}.long.eval.cn_scores.tsv", "scripts/eval_assemblies.py, the driver's stage score_long"),
    ("", "long.eval.all_channels.cn_scores.tsv", "{s}.long.eval.all_channels.cn_scores.tsv", "scripts/eval_assemblies_all_channels.py, the driver's stage score_long"),
    ("list", "{s}.not_supported_by_its_reads.tsv", "{s}.not_supported_by_its_reads.tsv", "the_list.py"),
    ("list", "{s}.not_supported_by_its_reads.bed", "{s}.not_supported_by_its_reads.bed", "the_list.py"),
    ("list", "{s}.counts.tsv", "{s}.counts.tsv", "the_list.py"),
    ("list", "{s}.where.tsv", "{s}.where.tsv", "the_list.py"),
    ("list", "{s}.wrong_bases_by_their_support.tsv", "{s}.wrong_bases_by_their_support.tsv", "wrong_bases_by_their_support.py"),
    ("list", "{s}.wrong_bases_by_their_support.counts.tsv", "{s}.wrong_bases_by_their_support.counts.tsv", "wrong_bases_by_their_support.py"),
    ("list", "{s}.parents_as_a_witness.by_the_long_reads.tsv", "{s}.parents_as_a_witness.by_the_long_reads.tsv", "parents_as_a_witness.py"),
    ("declared list", "{s}.counts.tsv", "{s}.counts.of_the_declared_runs_places.tsv", "the_list.py"),
    ("declared list", "{s}.wrong_bases_by_their_support.counts.tsv", "{s}.wrong_bases_by_their_support.counts.of_the_declared_runs_places.tsv",
     "wrong_bases_by_their_support.py"),
    ("first list", "{s}.mitochondrial_sequence.tsv", "{s}.mitochondrial_sequence.tsv", "mitochondrial.py"),
    ("first list", "{s}.collapse_candidates.tsv", "{s}.collapse_candidates.tsv", "collapse_candidates.py"),
    ("sheets", "{s}.corrections.tsv", "{s}.corrections.tsv", "evidence_sheet.py"),
    ("asked", "{s}.reads_at_every_place_asked.by_group.tsv", "{s}.reads_at_every_place_asked.by_group.tsv", "reads_at_every_place_asked.py"),
    ("asked", "{s}.held_by_part_of_its_long_reads.tsv", "{s}.held_by_part_of_its_long_reads.tsv", "reads_at_every_place_asked.py"),
    ("asked", "{s}.held_by_part_of_its_long_reads.counts.tsv", "{s}.held_by_part_of_its_long_reads.counts.tsv", "reads_at_every_place_asked.py"),
    ("asked", "{s}.held_by_part_of_its_long_reads.by_sequencing_run.tsv", "{s}.held_by_part_of_its_long_reads.by_sequencing_run.tsv",
     "reads_at_every_place_asked.py"),
    ("nanopore", "{s}.nanopore_beside_hifi.tsv", "{s}.nanopore_beside_hifi.tsv", "nanopore_trial.py"),
    ("nanopore", "{s}.nanopore_as_a_second_witness.tsv", "{s}.nanopore_as_a_second_witness.tsv", "nanopore_as_a_second_witness.py"),
    ("discordances", "{s}.discordances_by_the_reads.tsv", "{s}.discordances_by_the_reads.tsv", "discordances_by_the_reads.py"),
    ("discordances", "{s}.discordances_by_the_reads.counts.tsv", "{s}.discordances_by_the_reads.counts.tsv", "discordances_by_the_reads.py"),
    ("judges", "second_judge.tsv", "{s}.second_judge.tsv", "second_judge.py"),
    ("judges", "inputs.sha256.tsv", "{s}.second_judge.inputs.sha256.tsv", "second_judge.py"),
    ("logs", "published_calls.fetch.tsv", "{s}.published_calls.fetch.tsv", "fetched by hand on 2026-12-22 (PREREGISTRATION.md, section 5)"),
    ("list", "{s}.missing_alleles_by_their_places.tsv", "{s}.missing_alleles_by_their_places.tsv", "missing_alleles_by_their_places.py"),
    ("list", "{s}.missing_alleles_by_their_places.counts.tsv", "{s}.missing_alleles_by_their_places.counts.tsv", "missing_alleles_by_their_places.py"),
    ("logs", "other_call_sets.fetch.tsv", "{s}.other_call_sets.fetch.tsv", "hprcs_call_sets.py fetch"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.tsv", "{s}.listed_places_by_hprcs_calls.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.counts.tsv", "{s}.listed_places_by_hprcs_calls.counts.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.runs.tsv", "{s}.listed_places_by_hprcs_calls.runs.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.by_run.tsv", "{s}.listed_places_by_hprcs_calls.by_run.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.by_kind_of_change.tsv", "{s}.listed_places_by_hprcs_calls.by_kind_of_change.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.listed_places_by_hprcs_calls.moved.tsv", "{s}.listed_places_by_hprcs_calls.moved.tsv", "hprcs_call_sets.py count"),
    ("call sets", "{s}.nucflag_v0.3.3_as_reissued.tsv", "{s}.nucflag_v0.3.3_as_reissued.tsv", "hprcs_call_sets.py count"),
    ("list anew", "{s}.not_supported_by_its_reads.tsv", "{s}.not_supported_by_its_reads.an_allele_a_row.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.not_supported_by_its_reads.bed", "{s}.not_supported_by_its_reads.an_allele_a_row.bed", "an_allele_a_row.py"),
    ("list anew", "{s}.counts.tsv", "{s}.counts.an_allele_a_row.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.where.tsv", "{s}.where.an_allele_a_row.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.corrections.tsv", "{s}.corrections.an_allele_a_row.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.missing_alleles.tsv", "{s}.missing_alleles.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.missing_alleles.set_apart.tsv", "{s}.missing_alleles.set_apart.tsv", "an_allele_a_row.py"),
    ("list anew", "{s}.missing_alleles.counts.tsv", "{s}.missing_alleles.counts.tsv", "an_allele_a_row.py"),
    ("call sets anew", "{s}.listed_places_by_hprcs_calls.counts.tsv", "{s}.listed_places_by_hprcs_calls.counts.an_allele_a_row.tsv",
     "hprcs_call_sets.py count, on the list with an allele a row"),
    ("call sets anew", "{s}.listed_places_by_hprcs_calls.by_kind_of_change.tsv", "{s}.listed_places_by_hprcs_calls.by_kind_of_change.an_allele_a_row.tsv",
     "hprcs_call_sets.py count, on the list with an allele a row"),
]


def folders(w: Path) -> dict[str, list[Path]]:
    """Where each kind of table lies for a sample: the second pass's folders where it has one. A chosen sample's
    discordances lie in a folder a pair of its other assemblies; each is taken, with the pair in the file's name."""
    second = (w / "done" / "long_every_place").is_file()
    of_record = "list_every_place" if second else "list"
    return {"": [w], "list": [w / of_record], "declared list": [w / "list"] if second else [], "first list": [w / "list"],
            "list anew": [w / (of_record + "_an_allele_a_row")], "call sets anew": [w / "call_sets_an_allele_a_row"],
            "sheets": [w / ("evidence_every_place" if second else "evidence")], "asked": [w / ("asked_every_place" if second else "asked")],
            "nanopore": [w / "nanopore"], "judges": [w / "judges"], "logs": [w / "logs"], "call sets": [w / "call_sets"],
            "discordances": [w / "discordances"] + sorted(p for p in (w / "discordances").glob("*") if p.is_dir())}


def gather(data: Path, out: Path, samples: list[str], work: str = "pilot") -> list[dict]:
    rows, local = [], []
    out.mkdir(parents=True, exist_ok=True)
    for s in samples:
        w = data / "work" / work / s
        where = folders(w)
        for kind, name, to, made_by in TABLES:
            for folder in where[kind]:
                src = folder / name.format(s=s)
                pair = folder.name if kind == "discordances" and folder != w / "discordances" else ""
                target = to.format(s=s) if not pair else to.format(s=s).replace(f"{s}.", f"{s}.{pair}.", 1)
                row = {"sample": s, "file": target, "from": str(src.relative_to(w)), "made_by": made_by}
                if not src.is_file():
                    if kind != "discordances" or len(where[kind]) == 1:  # a chosen sample has no table of its own beside its pairs'
                        rows.append(row | {"bytes": "", "sha256": "", "copied": "no: the sample has no such file"})
                    continue
                content = src.read_bytes()
                if LOCAL.search(content):
                    local.append(str(src))
                    continue
                (out / target).write_bytes(content)
                rows.append(row | {"bytes": len(content), "sha256": hashlib.sha256(content).hexdigest(), "copied": "yes"})
    if local:
        raise SystemExit("a local path in: " + ", ".join(local))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data", type=Path, help="the data root")
    ap.add_argument("out", type=Path)
    ap.add_argument("--samples", type=Path, default=HERE / "samples_as_run.tsv")
    ap.add_argument("--first", type=int, default=5, help="the first N samples of the list")
    ap.add_argument("--work", default="pilot")
    a = ap.parse_args()
    with open(a.samples, newline="") as f:
        samples = [r["sample"] for r in csv.DictReader(f, delimiter="\t")][:a.first]
    rows = gather(a.data, a.out, samples, a.work)
    with open(a.out / "FILES.tsv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["sample", "file", "from", "made_by", "bytes", "sha256", "copied"], delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    copied = [r for r in rows if r["copied"] == "yes"]
    print(f"{len(copied)} files of {len(samples)} samples copied into {a.out}, {sum(int(r['bytes']) for r in copied) / 1e6:.1f} MB; "
          f"{len(rows) - len(copied)} that a sample does not have")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
