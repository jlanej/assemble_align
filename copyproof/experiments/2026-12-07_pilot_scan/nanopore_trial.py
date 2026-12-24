#!/usr/bin/env python3
"""A trial: the release's nanopore reads asked what its HiFi reads were asked.

  nanopore_trial.py probe ADDRESS LONG_RUN [--places 20]
  nanopore_trial.py ask SAMPLE LONG_RUN OUT_DIR --bam ADDRESS [--scan PREFIX] [--witness TABLE] [--first N] [--threads 4]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7), at the maintainer's
word after a review of the method. A trial on a sample that is no pilot sample: it makes no call
and changes no list.

Why. The run with long reads asks the release's HiFi reads whether they hold the release's k-mers
at every run of k-mers that no short read holds. Where fewer than five HiFi reads lie over a place
it cannot say, and that is most places: 1,975 of NA19240's 3,000, with a median of one read. HPRC
publishes a second alignment of each release, of its nanopore reads. If those reads answer as the
HiFi reads do where the HiFi reads can answer, they can be asked where the HiFi reads cannot.

`ask` takes the places of a finished run with long reads (`LONG_RUN/unsupported_points.tsv`), makes
their k-mers again as the package made them (from the run's scan and the stretches the run cut
out, `joins/points.regions.fa`; `complete_fetches.py` does the same), checks that their number is
the table's at every place that was answered, and asks the nanopore alignment with the package's
own function and rule (`copyproof.joins.audit_points`: a k-mer is held when two reads hold it; a
place's k-mers are carried from 80% and not carried up to 20%, with five reads or more). A place
whose request fails is asked again, twice. Writes OUT_DIR/SAMPLE.nanopore_points.tsv, a row a place
with both answers, and SAMPLE.nanopore_beside_hifi.tsv: the places by the two answers, and, with
--witness (the table of `parents_as_a_witness.py`), at how many of them all further sets of k-mers
of that table (other assemblies of the same person) hold the k-mers and at how many none does.

A nanopore read has more errors than a HiFi read, and they are not spread evenly: the trial is to
say whether the package's rule holds for such reads, before any use of them.

`probe` says what `ask` would fetch: for some places spread over the table, the bytes of the
records that the alignment file returns, and from them an estimate for all places.

After the trial (added 2026-12-22). It ran on NA19240 on 2026-12-21, on reads of the R10.4.1
chemistry: where both kinds of read answered they gave the same answer at 925 of 986 places
(`rehearsal/NA19240.nanopore_beside_hifi.tsv`). `ask` is since run on the pilot samples as it
stands, each into a folder of its own, and what it gives stays in its two tables beside the list:
it enters no list. For a sample whose nanopore reads are of the older R9.4.1 chemistry (HG00733,
HG01258 and HG02615 of part 1) the rule is not tried by that trial, and the sample's own table of
the two kinds of read, where its HiFi reads can answer, is the trial for it.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

PLACE = ["name", "contig", "start", "end"]
FAILED = "fetch_failed"
REACH = 2000  # audit_points asks for the records within this many bases of a place


def sequences(fasta: Path) -> dict[str, str]:
    """The stretches the pipeline cut out for the audit, as `copyproof.joins.extract_regions` reads them."""
    out, name = {}, None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        elif name is not None:
            out[name] = line
    return out


def runs_of(long_run: Path) -> pd.DataFrame:
    points = pd.read_csv(long_run / "unsupported_points.tsv", sep="\t", dtype={"name": str, "contig": str})
    return points[points["name"].str.startswith("run")].reset_index(drop=True)


def beside(points: pd.DataFrame, witness: pd.DataFrame | None) -> list[dict]:
    """The places by what the HiFi reads said and what the nanopore reads say; with a witness table that has further sets
    of k-mers, at how many places all of them hold the place's k-mers and at how many none does (its bounds: 0.8, 0.2)."""
    others = [c for c in (witness.columns if witness is not None else []) if c.startswith("held_by_")]
    if others:
        w = witness.set_index("name")
        n = w["unread_kmers"].reindex(points["name"]).to_numpy()
        held = [w[c].reindex(points["name"]).to_numpy() for c in others]
        points = points.assign(all_hold=[bool(k > 0 and all(h[i] >= 0.8 * k for h in held)) for i, k in enumerate(n)],
                               none_holds=[bool(k > 0 and all(h[i] <= 0.2 * k for h in held)) for i, k in enumerate(n)])
    rows = []
    for (hifi, ont), g in points.groupby(["hifi_reads", "nanopore_reads"], sort=True):
        row = {"sample": g["sample"].iloc[0], "hifi_reads": hifi, "nanopore_reads": ont, "places": len(g),
               "median_hifi_reads_over": float(g["hifi_reads_over"].median()), "median_nanopore_reads_over": float(g["nanopore_reads_over"].median())}
        if others:
            row.update(all_the_other_sets_hold_them=int(g["all_hold"].sum()), no_other_set_holds_them=int(g["none_holds"].sum()))
        rows.append(row)
    return rows


def ask(a: argparse.Namespace) -> int:
    from copyproof.joins import audit_points, unread_kmers
    from copyproof.track import Scan

    run, out = Path(a.long_run), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    points = runs_of(run)
    cap = json.loads((run / "run.json").read_text())["parameters"]["cap"]
    kmers = unread_kmers(Scan(a.scan or str(run / "scan")), points[PLACE], sequences(run / "joins" / "points.regions.fa"), cap)
    answered = points[~points["long_read_kmers"].isin([FAILED, "not_in_alignment_file"])]
    differ = [r.name for r in answered.itertuples(index=False) if len(kmers.get(r.name, [])) != int(r.kmers)]
    print(f"{a.sample}: k-mers made again for {len(points)} places; {len(answered) - len(differ)} of {len(answered)} answered places have the number the run's table gives")
    if differ:
        print(f"not the k-mers of the run at {differ[:10]}: nothing is asked", file=sys.stderr)
        return 2
    todo = points[PLACE].iloc[::max(1, len(points) // a.first)].head(a.first) if a.first else points[PLACE]
    got: dict[str, dict] = {}
    for attempt in range(3):  # a request to a remote file fails now and then
        ask_now = todo[~todo["name"].isin(got)]
        if not len(ask_now):
            break
        again = audit_points(ask_now, a.bam, out / "joins", threads=a.threads, kmers_of={n: kmers[n] for n in ask_now["name"]})
        got.update({r["name"]: r for r in again.to_dict("records") if r["long_read_kmers"] != FAILED})
        print(f"{a.sample}: round {attempt + 1}: {len(again)} places asked, {len(got)} of {len(todo)} answered so far", flush=True)
    hifi = points.set_index("name")
    rows = []
    for name in todo["name"]:
        r, h = got.get(name), hifi.loc[name]
        rows.append({"sample": a.sample, "name": name, "contig": h["contig"], "start": int(h["start"]), "end": int(h["end"]), "kmers": int(h["kmers"]),
                     "hifi_reads": h["long_read_kmers"], "hifi_reads_over": int(h["long_reads_over"]), "hifi_kmers_carried": int(h["kmers_carried"]),
                     "hifi_spanning": int(h["spanning"]), "hifi_clipped": int(h["clipped"]),
                     "nanopore_reads": r["long_read_kmers"] if r else FAILED, "nanopore_reads_over": int(r["long_reads_over"]) if r else 0,
                     "nanopore_kmers_carried": int(r["kmers_carried"]) if r else 0, "nanopore_spanning": int(r["spanning"]) if r else 0,
                     "nanopore_clipped": int(r["clipped"]) if r else 0})
    table = pd.DataFrame(rows)
    table.to_csv(out / f"{a.sample}.nanopore_points.tsv", sep="\t", index=False)
    summary = beside(table, pd.read_csv(a.witness, sep="\t", dtype={"name": str}) if a.witness else None)
    with open(out / f"{a.sample}.nanopore_beside_hifi.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    for r in summary:
        print(f"{a.sample}: HiFi reads {r['hifi_reads']}, nanopore reads {r['nanopore_reads']}: {r['places']} places")
    return 0 if len(got) == len(todo) else 3


def probe(a: argparse.Namespace) -> int:
    points = runs_of(Path(a.long_run))
    some = points.iloc[::max(1, len(points) // a.places)].head(a.places)
    sizes = []
    for r in some.itertuples(index=False):
        region = f"{r.contig}:{max(int(r.start) - REACH, 0) + 1}-{int(r.end) + REACH}"
        got = subprocess.run(["samtools", "view", "-b", "-F", "0x4", a.address, region], capture_output=True, cwd=a.cache)
        if got.returncode == 0:
            sizes.append(len(got.stdout))
    if not sizes:
        print("no place could be read")
        return 2
    mean = sum(sizes) / len(sizes)
    print(f"{len(sizes)} of {len(some)} places read: {mean / 2**20:.2f} MiB of records a place on average (the most {max(sizes) / 2**20:.2f}); "
          f"for all {len(points)} places about {mean * len(points) / 2**30:.1f} GiB")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    p = sub.add_parser("probe")
    p.add_argument("address")
    p.add_argument("long_run")
    p.add_argument("--places", type=int, default=20)
    p.add_argument("--cache", default=".", help="the folder in which samtools keeps the alignment's index")
    q = sub.add_parser("ask")
    q.add_argument("sample")
    q.add_argument("long_run")
    q.add_argument("out_dir")
    q.add_argument("--bam", required=True, help="the address of the nanopore alignment of the release")
    q.add_argument("--scan", help="the scan of the run, as a prefix (default LONG_RUN/scan)")
    q.add_argument("--witness", help="the table of parents_as_a_witness.py for the same places")
    q.add_argument("--first", type=int, default=0, help="this many places only, spread over the table")
    q.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    return probe(a) if a.what == "probe" else ask(a)


if __name__ == "__main__":
    raise SystemExit(main())
