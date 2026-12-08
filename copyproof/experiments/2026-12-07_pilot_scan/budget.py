#!/usr/bin/env python3
"""The disk budget of the pilot, sample by sample: disk_budget.tsv.

  budget.py FREE_GIB [OUT_DIR]        FREE_GIB: free space on the data drive before the pilot

The pilot runs in two parts: the first PART_ONE samples of the list, and the others on the
maintainer's word. The column `part` says which a sample is in, and the summary is printed for each.

The driver's stages are walked through in the order it runs them, with the size of every download
from downloads.tsv and the sizes below for what the runs write. Sizes are in GiB, as `df -h` and
`du -sh` give them. A sample's large files go when the sample after it has finished (the driver's
stage `clean`), so two samples' files are on the drive at the fullest moment.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
G = 2**30
PART_ONE = 5  # the first part of the pilot: the first five samples of the list
# measured on the runs of the held-out test (kmer_databases.tsv of that record) and in the rehearsal of 2026-12-07
# (PLAN.md, "Time and disk, as measured"), in GiB
READ_DB = 6.5  # one person's read database: 6.3 to 6.6 (6.7 to 7.1 GB)
EXACT_DB = 6.0  # exact k-mer counts of one assembly: 5.8 to 6.0 (6.2 to 6.5 GB)
TRACK = {1: 7.1, 3: 12.7, 5: 18.4}  # a scan's track by its number of read sets: 12.5 and 18.4 were measured; 5, 9 and 13 bytes a record
PLANTED_TRACK = {1: 8.5, 3: 14.1}  # the planted genome's track has a byte more a record: 14.1 was measured with three read sets
RUN_REST = 2.5  # a run directory without its track: 2.1 to 2.9
PLANTED_FASTA = 5.7  # 5.65
LONG_AND_ADJUDICATION = 0.9  # the run with long reads, the reads fetched for the adjudication and the cards: 0.9 on HG01943


def main() -> None:
    free0 = float(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
    samples = list(csv.DictReader(open(HERE / "samples.tsv"), delimiter="\t"))
    dl = list(csv.DictReader(open(HERE / "downloads.tsv"), delimiter="\t"))
    used, peak_all, rows, pending = 0.0, 0.0, [], None
    for s in samples:
        name, trio, named = s["sample"], s["both_parents_in_nygc_30x"] == "yes", s["hgsvc3_assemblies"] == "yes"
        mine = [r for r in dl if r["sample"] == name and r["path_under_DATA"] and not r["path_under_DATA"].endswith("/")]
        size = lambda sel: sum(int(r["bytes"]) for r in mine if sel(r)) / G  # noqa: E731
        fetched = size(lambda r: r["stage"] == "fetch")
        child = size(lambda r: r["what"].startswith("reads of the child"))
        parents = size(lambda r: r["what"].startswith(("reads of the mother", "reads of the father")))
        start = used
        peak = used = used + fetched                                    # fetch
        used += READ_DB * (3 if trio else 1) - parents                  # count; each parent's CRAM goes with its database
        peak = max(peak, used + parents / 2 if trio else used)
        if named:
            used += 2 * EXACT_DB                                        # labels
        sets = (5 if named else 3) if trio else 1
        used += TRACK[sets] + RUN_REST                                  # short
        tracks = TRACK[sets]
        if named and not trio:
            used += TRACK[3]                                            # labelscan
            tracks += TRACK[3]
        used += LONG_AND_ADJUDICATION                                   # long, adjudicate, review
        planted = 0.0
        if named:
            planted_track = PLANTED_TRACK[3 if trio else 1]
            used += size(lambda r: r["stage"] == "plant") + PLANTED_FASTA + planted_track + RUN_REST  # plant
            tracks += planted_track
            planted = PLANTED_FASTA
            if trio:
                used += 2 * EXACT_DB + TRACK[5] + RUN_REST              # verkko
                tracks += TRACK[5]
        peak = max(peak, used)
        peak_all = max(peak_all, peak)
        goes = child + tracks + planted + (0 if named else READ_DB * 3)
        rows.append({"order": s["order"], "part": 1 if int(s["order"]) <= PART_ONE else 2, "sample": name, "chosen": s["chosen"], "fetched_gib": round(fetched, 1),
                     "written_by_the_runs_gib": round(used - start - fetched + parents, 1), "parents_reads_removed_after_counting_gib": round(parents, 1),
                     "fullest_gib_above_the_start": round(peak, 1), "least_free_gib": round(free0 - peak, 1),
                     "removed_when_the_next_sample_is_done_gib": round(goes, 1), "kept_gib": round(used - start - goes, 1)})
        if pending is not None:
            used -= pending                                             # clean of the sample before
        pending = goes
        rows[-1]["on_the_drive_when_it_has_finished_gib"] = round(used, 1)  # its own large files still there
    used -= pending
    for r in rows:
        r["kept_until"] = "the record is accepted" if r["chosen"] == "drawn" else "the record is accepted; its databases go then (see PLAN.md)"
    cols = list(rows[0])
    with open(out / "disk_budget.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # the downloads, sample by sample
    by = []
    for s in samples:
        mine = [r for r in dl if r["sample"] == s["sample"]]
        gib = lambda sel: round(sum(int(r["bytes"]) for r in mine if sel(r)) / G, 2)  # noqa: E731
        on_drive = lambda r: bool(r["path_under_DATA"]) and not r["path_under_DATA"].endswith("/")  # noqa: E731
        by.append({"order": s["order"], "part": 1 if int(s["order"]) <= PART_ONE else 2, "sample": s["sample"], "chosen": s["chosen"],
                   "reads_of_the_child_gib": gib(lambda r: r["what"].startswith("reads of the child")),
                   "reads_of_the_mother_gib": gib(lambda r: r["what"].startswith("reads of the mother")),
                   "reads_of_the_father_gib": gib(lambda r: r["what"].startswith("reads of the father")),
                   "release_gib": gib(lambda r: r["what"].startswith("release")), "hgsvc3_assemblies_gib": gib(lambda r: "HGSVC3" in r["what"]),
                   "annotation_and_published_calls_gib": gib(lambda r: on_drive(r) and r["what"].startswith("HPRC")),
                   "to_the_drive_gib": gib(on_drive),
                   "long_read_alignment_read_remotely_gib": gib(lambda r: r["what"].startswith("the release's own long reads: HiFi"))})
    with open(out / "downloads_by_sample.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(by[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(by)
    one = [r for r in rows if r["part"] == 1]
    print(f"part 1, {len(one)} samples: fetched {sum(float(b['to_the_drive_gib']) for b in by if b['part'] == 1):.1f} GiB; "
          f"fullest {max(r['fullest_gib_above_the_start'] for r in one):.0f} GiB above the start "
          f"({min(r['least_free_gib'] for r in one):.0f} GiB free); on the drive at the pause: {one[-1]['on_the_drive_when_it_has_finished_gib']:.0f} GiB "
          f"({free0 - one[-1]['on_the_drive_when_it_has_finished_gib']:.0f} GiB free)")
    print(f"part 2, {len(rows) - len(one)} samples: fetched {sum(float(b['to_the_drive_gib']) for b in by if b['part'] == 2):.1f} GiB")
    total_fetch = sum(r["fetched_gib"] for r in rows)
    print(f"free before: {free0:.0f} GiB; fetched in all: {total_fetch:.0f} GiB; fullest: {peak_all:.0f} GiB above the start "
          f"({free0 - peak_all:.0f} GiB free); kept at the end: {used:.0f} GiB ({free0 - used:.0f} GiB free)")


if __name__ == "__main__":
    main()
