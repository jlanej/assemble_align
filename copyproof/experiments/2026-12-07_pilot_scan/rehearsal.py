#!/usr/bin/env python3
"""The rehearsal before the push: what the pilot's scripts give on the people already run.

  rehearsal.py DATA [OUT_DIR] [--trials] [--databases]      (default: the folder `rehearsal` beside this script)

With --trials the long-read check is first run on the truth genome's own run and on the truth genome
with planted errors (below); without it their tables are read as they are. With --databases the read
databases that the rehearsal counted again are compared k-mer by k-mer with those of 13 November (41 GB
read, about 30 GB of memory); without it that table is left as it is.

The driver was run on NA19240 and HG01943 into DATA/work/pilot_rehearsal, and `adjudicate.py`'s copy
check on the truth genome's own run. None of this is a test of copyproof: all three genomes were
run before, and every threshold and rule was made or tested on them. It tests the driver and the
scripts of this folder, gives 0.1.1 its first runs on real data, and gives the pre-registration
its in-sample anchors.

Writes, into OUT_DIR:

  checks.tsv            every number an earlier record gives for these runs, beside the rehearsal's
  issues_made_again.tsv the issue lists of the rehearsal against the stored ones, call by call
  places_asked_of_the_long_reads.tsv   the places a run with long reads asked the alignment file about: the requests
                        that failed, in the rehearsal and in the stored run, and the two tables row by row
  places_asked_again.tsv   the places whose request failed in the rehearsal, with the answer they got when asked again
  issues_that_failed_requests_changed.tsv   the issues of a run with long reads that are not the same call in the
                        rehearsal's first list, in the list made from the completed table, and in the stored run
  remote_fetches.tsv    the long reads fetched for the long-read check: regions, records, seconds
  per_haplotype.tsv     high-confidence issues per haplotype, 0.1.1 (the anchors of section 3.1)
  adjudication.tsv      the answers of the long-read check, class by class (anchors of section 4)
  label_events.tsv      labelled events by what the long reads hold
  controls_as_calls.tsv ordinary sequence put to the copy check
  copy_check_on_the_truth_genome.tsv   the copy check where every call is on a genome taken as right:
                        the copy-number issues of the truth genome's own run, of either confidence
  copy_check_at_planted_errors.tsv     the copy check where the calls are true: the high-confidence
                        copy-number issues at errors planted in the truth genome
  copy_check_trials.tsv the two, counted by answer, with both measures and with the first alone
  copy_check_beside_the_other_assemblies.tsv   NA19240's high-confidence copy-number issues: the answer of the
                        copy check against what the two HGSVC3 assemblies hold (the frozen scorer's table)
  collapses_by_the_two_measures.tsv   the high-confidence collapses of the scored run by the answer of the copy
                        check: at how many the long reads hold the stretch's k-mers at fewer copies than the release does
  base_errors_by_two_checks.tsv   the high-confidence base errors of the scored run: the long reads at the
                        allele beside it (the declared check) against the run with long reads' own audit
  haplotype_check_at_planted_errors.tsv   the high-confidence missing haplotypes of the planted genome,
                        each with the planted error it lies at and what the long reads hold
  haplotype_check_on_the_truth_genome.tsv   the high-confidence missing haplotypes of the truth genome's own
                        run, each with what the long reads hold and with the nearest interval of the truth
                        genome's own list of known issues (DATA/hg002/annot/hg002v1.1_issues.v4.bed)
  allele_check_trials.tsv  missing haplotypes, missing alleles and base errors where the answer is known,
                        counted by answer: at planted errors, and on the genome taken as right
  read_databases.tsv    HG01943's reads counted again, beside the count of 13 November
  read_databases_compared.tsv, read_databases_kmers_that_differ.tsv   (--databases) the two counts k-mer by
                        k-mer: how many k-mers only one database holds or the two count differently, and each of them
  timings.tsv           seconds per stage, the last time each ran
  removed_by_the_clean.tsv   the large files that the driver's stage `clean` removed, with their sizes (from its log)
  stages_as_they_ran.tsv   the driver's own list: every stage it finished in the rehearsal, in order, with its seconds
                        and the free space on the data drive afterwards (some stages ran twice)
"""

from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
CALL = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]
SHOWS, NOT, CANNOT = "the long reads show it", "the long reads do not show it", "cannot say"
GROUPS = ["no long read holds the allele", "a minority do", "about half do", "nearly all do", "too few reads to say"]
CN = ["COLLAPSE", "EXPANSION", "UNSUPPORTED"]
HG002_HIFI = ("https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/polishing/HG002/v1.1/mapping/"
              "hifi_revio_pbmay24/hg002v1.1_hifi_revio_pbmay24.bam")  # resources.tsv: hg002_q100_hifi_bam
NEAR, FAR = 2 / 3, 1 / 3
FETCH_FAILED = "fetch_failed"  # copyproof.joins.audit_points: the request to the alignment file failed


def by_the_first_measure_alone(t: pd.DataFrame) -> pd.Series:
    """The answer that the count of one copy in ordinary sequence gives by itself: the rule as first written."""
    x = pd.to_numeric(t["towards_the_call"], errors="coerce")
    return pd.Series([CANNOT if pd.isna(v) else (SHOWS if v >= NEAR else (NOT if v <= FAR else CANNOT)) for v in x], index=t.index)


def run_trials(data: Path, R: Path) -> None:
    """The long-read check on the truth genome's own run (the public alignment, read by region; a fetch that
    is whole is kept) and on the truth genome with planted errors (HiFi reads aligned to it for the record of
    2026-11-13, which lie within 50 kb of an edit; ordinary sequence there: 10 kb, 30 to 40 kb before an edit)."""
    adj = [sys.executable, str(HERE / "adjudicate.py")]
    subprocess.run(adj + [str(data / "work/hg002_v1.1/run35"), str(R / "hg002_truth" / "adjudication"), "--bam", HG002_HIFI, "--data", str(data),
                          "--parts", "alleles,copies", "--every-confidence"], check=True, stdout=subprocess.DEVNULL)
    plant = data / "work" / "plant"
    out = R / "planted" / "adjudication"
    out.mkdir(parents=True, exist_ok=True)
    e = pd.read_csv(plant / "plant1.edits.tsv", sep="\t")
    u = e[(e["stratum"] == "unique") & (e["new_start"] > 45_000)]
    (out / "controls.bed").write_text("".join(f"{c}\t{int(s) - 40_000}\t{int(s) - 30_000}\n" for c, s in zip(u["contig"], u["new_start"])))
    subprocess.run(adj + [str(plant / "run35"), str(out), "--bam", "none", "--data", str(data), "--parts", "alleles,copies",
                          "--reads-at-placements", str(plant / "hifi" / "plant1.hifi.bam"),
                          "--reads-at-copies", str(plant / "hifi" / "plant1.hifi.bam"), "--controls", str(out / "controls.bed")],
                   check=True, stdout=subprocess.DEVNULL)


TRIO_OF_HG01943 = (("HG01943", "reads.sample"), ("HG01942", "reads.mother"), ("HG01941", "reads.father"))


def databases_k_mer_by_k_mer(data: Path, R: Path, out: Path, step: int = 1 << 22) -> None:
    """Two counts of one read file, k-mer by k-mer: the databases of HG01943 and its parents as the rehearsal
    counted them, beside those of 13 November.

    A database of `cpk count` is a header and then, for each k-mer kept, a hash of 8 bytes and a count of 2 bytes
    in the order of the engine's table (`engine/src/count.rs`). Each database is read whole and put in the order
    of the hash; the two lists are then walked side by side, `step` k-mers of the first at a time."""
    entry = np.dtype([("key", "<u8"), ("count", "<u2")])

    def entries(path: Path):
        with open(path, "rb") as f:
            if f.read(8) != b"CPKDB001":
                raise SystemExit(f"{path}: not a database of cpk count")
            length = int.from_bytes(f.read(4), "little")
            header = json.loads(f.read(length))
            raw = np.fromfile(f, dtype=entry)
        if len(raw) != header["n_entries"]:
            raise SystemExit(f"{path}: {len(raw)} entries read, the header gives {header['n_entries']}")
        order = np.argsort(raw["key"], kind="stable")
        keys, counts = raw["key"][order], raw["count"][order]
        if not (keys[1:] > keys[:-1]).all():
            raise SystemExit(f"{path}: a k-mer is in the database twice")
        return keys, counts

    def threads(log: Path, nth: int) -> str:
        found = re.findall(r"count: k=\d+ sample=\S+ threads=(\d+)", log.read_text()) if log.is_file() else []
        return found[nth] if len(found) > nth else ""

    def tally(counts) -> str:
        counts = list(counts)
        return "; ".join(f"{c}: {counts.count(c)}" for c in sorted(set(counts)))

    rows, differ = [], []
    for nth, (person, old_name) in enumerate(TRIO_OF_HG01943):
        new_db, old_db = data / "kmerdb" / f"{person}.nygc.cpkdb", data / "work/hprc_r2/HG01943" / f"{old_name}.cpkdb"
        if not (new_db.is_file() and old_db.is_file()):
            continue
        ka, ca = entries(new_db)
        kb, cb = entries(old_db)
        same, mine = 0, []
        for i0 in range(0, len(ka), step):
            i1 = min(i0 + step, len(ka))
            j0 = 0 if i0 == 0 else int(np.searchsorted(kb, ka[i0]))
            j1 = len(kb) if i1 == len(ka) else int(np.searchsorted(kb, ka[i1]))
            xa, ya, xb, yb = ka[i0:i1], ca[i0:i1], kb[j0:j1], cb[j0:j1]
            in_b = np.zeros(len(xa), bool)
            in_a = np.zeros(len(xb), bool)
            if len(xb):
                at = np.minimum(np.searchsorted(xb, xa), len(xb) - 1)
                in_b = xb[at] == xa
                in_a[at[in_b]] = True
                other = in_b & (yb[at] != ya)
                same += int((in_b & ~other).sum())
                mine += [(int(k), int(x), int(y)) for k, x, y in zip(xa[other], ya[other], yb[at][other])]
            mine += [(int(k), int(x), None) for k, x in zip(xa[~in_b], ya[~in_b])]
            mine += [(int(k), None, int(y)) for k, y in zip(xb[~in_a], yb[~in_a])]
        both = [(x, y) for _, x, y in mine if x is not None and y is not None]
        rows.append({"person": person,
                     "threads_of_the_count_of_the_rehearsal": threads(R / "HG01943" / "logs" / "count.log", nth),
                     "threads_of_the_count_of_13_november": threads(data / "work/hprc_r2/HG01943" / f"{old_name}.count.log", 0),
                     "kmers_in_the_database_of_the_rehearsal": len(ka), "kmers_in_the_database_of_13_november": len(kb),
                     "in_both_with_the_same_count": same, "in_both_with_another_count": len(both),
                     "of_them_apart_by_one": sum(abs(x - y) == 1 for x, y in both),
                     "of_them_higher_in_the_rehearsal": sum(x > y for x, y in both),
                     "only_in_the_database_of_the_rehearsal": sum(y is None for _, _, y in mine),
                     "their_counts_in_the_rehearsal": tally(x for _, x, y in mine if y is None),
                     "only_in_the_database_of_13_november": sum(x is None for _, x, _ in mine),
                     "their_counts_on_13_november": tally(y for _, x, y in mine if x is None)})
        differ += [{"person": person, "hash_of_the_kmer": f"{k:016x}", "count_in_the_rehearsal": x, "count_on_13_november": y} for k, x, y in sorted(mine)]
        del ka, ca, kb, cb
    if rows:
        pd.DataFrame(rows).to_csv(out / "read_databases_compared.tsv", sep="\t", index=False)
        pd.DataFrame(differ).astype({"count_in_the_rehearsal": "Int64", "count_on_13_november": "Int64"}).to_csv(
            out / "read_databases_kmers_that_differ.tsv", sep="\t", index=False)
        print(pd.DataFrame(rows).T.to_string())


def load_tables_module():
    spec = importlib.util.spec_from_file_location("pilot_tables", HERE / "tables.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read(path, **kw) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t", **kw)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


def same_calls(new: pd.DataFrame, old: pd.DataFrame) -> dict:
    """How many issues of two lists are the same call: sequence, place, class, role, confidence, score, channel."""
    key = lambda t: set(map(tuple, t[CALL].astype({"score": float}).round({"score": 2}).itertuples(index=False)))  # noqa: E731
    a, b = key(new), key(old)
    return {"issues_in_the_rehearsal": len(new), "issues_in_the_stored_run": len(old), "the_same_call": len(a & b),
            "only_in_the_rehearsal": len(a - b), "only_in_the_stored_run": len(b - a)}


def cells(t: pd.DataFrame) -> pd.Series:
    """Every row of a table as one string, with numbers written one way (6 and 6.0 are the same cell)."""
    def one(v) -> str:
        if pd.isna(v):
            return ""
        try:
            f = float(v)
            return repr(int(f)) if f == int(f) else repr(f)
        except (TypeError, ValueError):
            return str(v)
    return t.apply(lambda r: "\t".join(one(v) for v in r), axis=1)


def places_beside(sample: str, first: pd.DataFrame, now: pd.DataFrame, old: pd.DataFrame) -> dict:
    """The places a run with long reads asked the alignment file about (`unsupported_points.tsv`): as the rehearsal
    first had them, as it had them after asking again, and as the stored run has them."""
    place = ["contig", "start", "end"]
    f, n, o = (t.set_index(place).sort_index() for t in (first, now, old))
    if not (f.index.is_unique and f.index.equals(n.index) and f.index.equals(o.index)):
        return {"sample": sample, "places_asked": len(n), "the_same_places_as_the_stored_run": "no"}
    failed_first, failed_old = (f["long_read_kmers"] == FETCH_FAILED).values, (o["long_read_kmers"] == FETCH_FAILED).values
    cf, cn, co = cells(f).values, cells(n).values, cells(o).values
    in_both = ~failed_first & ~failed_old
    return {"sample": sample, "places_asked": len(n), "the_same_places_as_the_stored_run": "yes",
            "requests_that_failed_in_the_rehearsal": int(failed_first.sum()), "requests_that_failed_in_the_stored_run": int(failed_old.sum()),
            "failed_in_both": int((failed_first & failed_old).sum()),
            "answered_at_once_in_both": int(in_both.sum()), "of_them_the_same_cell_by_cell": int((cf[in_both] == co[in_both]).sum()),
            "left_without_an_answer_after_asking_again": int((n["long_read_kmers"] == FETCH_FAILED).sum()),
            "answered_in_the_stored_run": int((~failed_old).sum()),
            "of_them_the_same_in_the_completed_table": int((cn[~failed_old] == co[~failed_old]).sum())}


def main() -> None:
    args = [a for a in sys.argv[1:] if a not in ("--trials", "--databases")]
    data = Path(args[0])
    out = Path(args[1]) if len(args) > 1 else HERE / "rehearsal"
    out.mkdir(parents=True, exist_ok=True)
    R = data / "work" / "pilot_rehearsal"
    if "--trials" in sys.argv:
        run_trials(data, R)
    if "--databases" in sys.argv:
        databases_k_mer_by_k_mer(data, R, out)
    T = load_tables_module()
    checks, made, per_hap, adj, events, controls, timings, beside, bases, asked, collapses = [], [], [], [], [], [], [], [], [], [], []
    again, changed, fetches = [], [], []

    def check(sample, what, expected, found, source):
        checks.append({"sample": sample, "what": what, "an_earlier_record_gives": expected, "the_rehearsal_gives": found,
                       "same": "yes" if str(expected) == str(found) else "no", "source": source})

    stored = {"NA19240": {"short": data / "work/rung6/NA19240_short", "long": data / "work/rung6/NA19240_long"},
              "HG01943": {"long": data / "work/hprc_r2/HG01943"}}
    for sample in ("NA19240", "HG01943"):
        w = R / sample
        if not (w / "short" / "issues.tsv").is_file():
            continue
        runs = {run: read(w / run / "issues.tsv", dtype={"contig": str, "label": str}) for run in ("short", "long")}
        summary = json.loads((w / "short" / "summary.json").read_text())
        check(sample, "copyproof version of the run", "0.1.1", summary["copyproof"], "FROZEN_TAG")

        # the places asked of the long reads
        places = {name: read(path, dtype={"name": str, "contig": str}) for name, path in
                  (("now", w / "long" / "unsupported_points.tsv"), ("first", w / "long" / "unsupported_points.first.tsv"),
                   ("old", stored[sample]["long"] / "unsupported_points.tsv"))}
        if len(places["now"]) and len(places["old"]):
            asked.append(places_beside(sample, places["first"] if len(places["first"]) else places["now"], places["now"], places["old"]))

        t = read(w / "long" / "fetches_asked_again.tsv", dtype={"name": str, "contig": str})
        if len(t):
            again.append(t.assign(sample=sample)[["sample"] + list(t.columns)])
        # the issues that the failed requests changed: the first list, the list from the completed table, the stored run's
        lists = {"in_the_first_list": read(w / "long" / "issues.before_asking_again.tsv", dtype={"contig": str, "label": str}),
                 "in_the_list_from_the_completed_table": runs["long"],
                 "in_the_stored_run": read(stored[sample]["long"] / "issues.tsv", dtype={"contig": str})}
        if all(len(t) for t in lists.values()):
            place = ["contig", "start", "end", "class", "role"]
            call = pd.concat({name: t.assign(call=t["confidence"] + ", " + t["channel"] + ", score " + t["score"].astype(float).round(2).astype(str)).set_index(place)["call"]
                              for name, t in lists.items()}, axis=1).fillna("no such issue")
            differ = call[(call.nunique(axis=1) > 1)].reset_index()
            changed.append(differ.assign(sample=sample)[["sample"] + list(differ.columns)])
        for genome, folder in ((sample, w / "adjudication"),):
            for f in sorted(folder.glob("*.fetch.json")):
                j = json.loads(f.read_text())
                fetches.append({"genome": genome, "reads": f.name.replace(".fetch.json", ""), "regions": j.get("regions"), "bases_asked_for": j.get("bases_asked_for"),
                                "records": j.get("records"), "seconds": j.get("seconds"), "started": j.get("started")})

        # the issue lists, made again
        for run, new in runs.items():
            old_dir = stored[sample].get(run)
            if not len(new) or old_dir is None:
                continue
            old = read(old_dir / "issues.tsv", dtype={"contig": str})
            row = {"sample": sample, "run": run, "stored_run": f"DATA/{old_dir.relative_to(data)}", "issues": "every issue", **same_calls(new, old)}
            made.append(row)
            for name, sel in (("of the missing-sequence channel (S2)", lambda t: t["channel"] == "S2"),
                              ("of the copy-number channel and the hapmer channel (S1, S3)", lambda t: t["channel"].isin(["S1", "S3"])),
                              ("made or changed with long reads (S4, S1+S4)", lambda t: t["channel"].isin(["S4", "S1+S4"]))):
                made.append({"sample": sample, "run": run, "stored_run": row["stored_run"], "issues": name, **same_calls(new[sel(new)], old[sel(old)])})
        if sample == "HG01943" and len(runs["short"]):  # no run without long reads is stored: the missing-sequence channel does not depend on them
            old = read(stored[sample]["long"] / "issues.tsv", dtype={"contig": str})
            new = runs["short"]
            made.append({"sample": sample, "run": "short", "stored_run": "DATA/work/hprc_r2/HG01943 (with long reads)",
                         "issues": "of the missing-sequence channel (S2)", **same_calls(new[new["channel"] == "S2"], old[old["channel"] == "S2"])})

        # the label, as its record counted it on the stored tables
        short = runs["short"]
        lab = short[short["label"] == "part_of_cells"]
        want = {"NA19240": (884, 1167, 1258), "HG01943": (535, 726, 1085)}[sample]
        hi_ma = short[(short["class"] == "MISSING_ALLELE") & (short["confidence"] == "high")]
        src = "2026-12-04_part_of_cells_label/issues_with_and_without.tsv"
        check(sample, "high-confidence MISSING_ALLELE issues", want[2], len(hi_ma), src)
        check(sample, "... of them labelled part_of_cells", want[0], int((hi_ma["label"] == "part_of_cells").sum()), src)
        check(sample, "labelled issues in the whole list", want[1], len(lab), src)
        check(sample, "labelled issues of another class than MISSING_ALLELE", 0, int((lab["class"] != "MISSING_ALLELE").sum()), "2026-12-04_part_of_cells_label/checks.tsv")
        check(sample, "labelled issues in summary.json", len(lab), summary.get("part_of_cells", {}).get("labelled"), "the run's own issue list")
        ev = read(w / "adjudication" / "events.tsv")
        if len(ev):
            rec = read(EXP / "2026-12-04_part_of_cells_label" / "events_by_long_reads.tsv")
            rec = rec[rec["run"] == f"{sample}_release"]
            for par, name in (("no", "in neither parent's reads"), ("yes", "in a parent's reads")):
                e = ev[ev["in_a_parents_reads"] == par]
                r = rec[rec["events_are"] == name].set_index("long_reads")
                for g in GROUPS:
                    x = e[e["event_group"] == g]
                    check(sample, f"events {name}: {g}", int(r.at[g, "events"]), len(x), "2026-12-04_part_of_cells_label/events_by_long_reads.tsv")
                    check(sample, f"... of them labelled", int(r.at[g, "labelled"]), int((x["labelled_placements"] > 0).sum()),
                          "2026-12-04_part_of_cells_label/events_by_long_reads.tsv")
                    events.append({"sample": sample, "events_are": name, "long_reads": g, "events": len(x), "labelled": int((x["labelled_placements"] > 0).sum())})
        info = json.loads((w / "adjudication" / "adjudication.json").read_text()) if (w / "adjudication" / "adjudication.json").is_file() else {}
        if info:
            check(sample, "rows of the cluster table recovered the same", info.get("cluster_rows"), info.get("cluster_rows_recovered_the_same"),
                  "2026-11-14_missing_alleles_long_reads/checks.tsv (all rows)")

        # the long-read check, class by class
        v = read(w / "adjudication" / "verdicts.tsv", dtype={"label": str})
        if len(v):
            v["label"] = v["label"].fillna("")
            v["labelled"] = v["label"] == "part_of_cells"
            groups = [((cls, lab, "every role"), g) for (cls, lab), g in v.groupby(["class", "labelled"])]
            # a missing allele or haplotype is named at two places when two haplotypes could hold it: the answers place by place
            groups += [(key, g) for key, g in v[v["class"].isin(["MISSING_ALLELE", "MISSING_HAPLOTYPE"])].groupby(["class", "labelled", "role"])]
            for (cls, labelled, role), g in sorted(groups, key=lambda x: (x[0][0], x[0][1], x[0][2])):
                n = {a: int((g["answer"] == a).sum()) for a in (SHOWS, NOT, CANNOT, "not checked")}
                adj.append({"sample": sample, "class": cls, "labelled_part_of_cells": "yes" if labelled else "no", "role": role,
                            "high_confidence_issues": len(g), **n, "long_read_count_of_one_copy": info.get("long_read_count_of_one_copy", "")})
        be, pl = read(w / "adjudication" / "base_errors.tsv"), read(w / "adjudication" / "placements.tsv")
        if len(be):
            def reads_there(r: dict) -> tuple:
                """The long reads at the allele that gives the base error its group: how many hold the allele's k-mers,
                and how many the release's k-mers there and none of the allele's."""
                near = pl[(pl["sequence"] == r["sequence"]) & (pl["end"] >= r["start"] - 60) & (pl["start"] <= r["end"] + 60)
                          & (pl["long_read_group"] == r["long_reads_at_the_allele"])] if len(pl) else pl
                if not len(near):
                    return (np.nan, np.nan)
                top = near.sort_values("share_with_the_allele", ascending=False).iloc[0]
                return (top["long_reads_hold_the_allele"], top["long_reads_hold_the_release"] - top["long_reads_hold_both"])

            def span(x: pd.Series) -> str:
                return "" if x.isna().all() else (f"{int(x.min())}" if x.min() == x.max() else f"{int(x.min())} to {int(x.max())}")

            there = pd.DataFrame([reads_there(r) for r in be.to_dict("records")], columns=["allele", "release"], index=be.index)
            for (group, own), g in be.groupby(["long_reads_at_the_allele", "the_runs_own_audit"]):
                bases.append({"sample": sample, "long_reads_at_the_allele": group, "answer": g["answer"].iloc[0],
                              "the_run_with_long_reads_by_its_own_rule": own, "high_confidence_base_errors": len(g),
                              "with_an_allele_of_that_group_beside_them": int(there.loc[g.index, "allele"].notna().sum()),
                              "long_reads_that_hold_the_allele": span(there.loc[g.index, "allele"]),
                              "long_reads_that_hold_the_releases_sequence_and_not_the_allele": span(there.loc[g.index, "release"])})
        c = read(w / "tables" / "controls_as_calls.tsv")
        if len(c):
            controls.append(c)
        t = read(w / "tables" / "timings.tsv")
        if len(t):
            timings.append(t)

        # issues per haplotype, 0.1.1
        ic = read(w / "tables" / "issues_by_class.tsv", dtype={"label": str})
        if len(ic):
            ic["label"] = ic["label"].fillna("")
            hi = ic[ic["confidence"] == "high"]
            # the haplotypes of the release, from every issue of the run: one without an issue of the class counts as 0 (as tables.py pilot)
            of_the_run = {run: sorted(h for h in ic.loc[ic["run"] == run, "haplotype"].dropna().unique() if h != "other") for run in ("short", "long")}
            for (run, cls), g in hi.groupby(["run", "class"]):
                if (run == "long") != (cls in ("UNSUPPORTED_JOIN", "FALSE_JOIN")):
                    continue  # the scored run's classes from the scored run; the two classes of the long reads from that run
                haps = of_the_run[run]
                per = {h: int(g.loc[g["haplotype"] == h, "issues"].sum()) for h in haps}
                lab_n = int(g.loc[g["label"] == "part_of_cells", "issues"].sum())
                per_hap.append({"sample": sample, "run": run, "class": cls, "issues": sum(per.values()), "per_haplotype": sum(per.values()) / max(len(haps), 1),
                                "labelled_part_of_cells": lab_n, "on_each_haplotype": ";".join(f"{h}={n}" for h, n in per.items())})

        # the collapses by the two measures of the copy check: each puts the long reads between the release's number of copies (0)
        # and the call's (1); below 0 the long reads hold the stretch's k-mers at fewer copies than the release does
        cn = read(w / "adjudication" / "copy_number.tsv")
        if len(cn):
            for answer, g in cn[cn["class"] == "COLLAPSE"].groupby("answer"):
                first = pd.to_numeric(g["towards_the_call"], errors="coerce")
                second = pd.to_numeric(g["towards_the_call_by_the_depth_of_the_locus"], errors="coerce")
                collapses.append({"sample": sample, "answer": answer, "high_confidence_collapses": len(g),
                                  "below_the_release_by_the_whole_release": int((first < 0).sum()),
                                  "with_a_depth_of_the_locus": int(second.notna().sum()),
                                  "below_the_release_by_the_depth_of_the_locus": int((second < 0).sum())})

        # the seven comparisons and the audit on the Verkko assembly (NA19240 only)
        if sample == "NA19240":
            ver = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "verdicts.tsv", sep="\t", dtype={"score": str}).set_index("score")
            cs = read(w / "short.eval.cn_scores.tsv")
            got = {}
            if len(cs):
                pick = lambda labels, d, size: cs[(cs["labels"] == labels) & (cs["direction"] == d) & (cs["size"] == size)].iloc[0]  # noqa: E731
                r = pick("both", "both directions", "all")
                got["1"] = f"{int(r['high_confirmed'])} of {int(r['high'])}"
                for d in ("gain", "loss"):
                    r = pick("both", d, "5 kb and more")
                    got[f"2 {d}"] = f"{int(r['found'])} of {int(r['assessable'])}"
                old = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "na19240_short_cn_scores.tsv", sep="\t")
                check(sample, "the scorer's table of the scored run, cell by cell", "the stored table",
                      "the stored table" if cs.astype(str).equals(old.astype(str)) else "another table", "2026-11-14_na19240_heldout/na19240_short_cn_scores.tsv")
            # the copy check beside the two other assemblies: the first data the two-measure rule was not changed on
            cn, per_issue = read(w / "adjudication" / "copy_number.tsv"), read(w / "short.eval.cn_issues.tsv")
            if len(cn) and len(per_issue):
                m = cn.merge(per_issue[["id", "confirmed_both", "confirmed_either"]], on="id", how="left")
                m["others"] = np.where(m["confirmed_both"].astype(bool), "both confirm it", np.where(m["confirmed_either"].astype(bool), "one confirms it", "neither confirms it"))
                for rule, answers in (("both measures", m["answer"]), ("the first measure alone", by_the_first_measure_alone(m))):
                    for cls in ["every class"] + [c for c in CN if (m["class"] == c).any()]:
                        for others in ("both confirm it", "one confirms it", "neither confirms it"):
                            x = answers[(m["others"] == others) & ((m["class"] == cls) | (cls == "every class"))]
                            beside.append({"sample": sample, "rule": rule, "class": cls, "the_two_other_assemblies": others,
                                           "high_confidence_copy_number_issues": len(x), SHOWS: int((x == SHOWS).sum()),
                                           NOT: int((x == NOT).sum()), CANNOT: int((x == CANNOT).sum())})
            ps = read(w / "plant" / "run.eval.sensitivity.tsv")
            if len(ps):
                got.update({k: f"{a} of {b}" for k, (a, b) in T.planted_sums(ps).items()})
                old = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "planted_sensitivity.tsv", sep="\t")
                check(sample, "the planted errors' table, cell by cell", "the stored table",
                      "the stored table" if ps.astype(str).equals(old.astype(str)) else "another table", "2026-11-14_na19240_heldout/planted_sensitivity.tsv")
            for score, found in got.items():
                check(sample, f"score {score}: {ver.at[score, 'what']}", ver.at[score, "NA19240"], found, "2026-11-14_na19240_heldout/verdicts.tsv")
            la = read(w / "long.eval.all_channels.cn_scores.tsv")
            if len(la):
                pick = lambda labels: la[(la["labels"] == labels) & (la["direction"] == "both directions") & (la["size"] == "all")].iloc[0]  # noqa: E731
                check(sample, "run with long reads, every channel counted: high-confidence copy-number issues; confirmed by both; by the Verkko assembly",
                      "79; 44; 72", f"{int(pick('both')['high'])}; {int(pick('both')['high_confirmed'])}; {int(pick('verkko')['high_confirmed'])}",
                      "2026-11-14_na19240_heldout/after_long_reads_score1.tsv")
            sm = read(w / "verkko.hapmers.summary.tsv")
            if len(sm):
                old = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "verkko_hapmers_summary.tsv", sep="\t")
                for a, b in zip(old.itertuples(index=False), sm.itertuples(index=False)):
                    check(sample, f"the audit on the Verkko assembly: {a.what.lstrip('. ')}", int(a.n), int(b.n), "2026-11-14_na19240_heldout/verkko_hapmers_summary.tsv")

    # HG01943's reads counted again
    rows = []
    for person, old_name in TRIO_OF_HG01943:
        new_json, old_json = data / "kmerdb" / f"{person}.nygc.json", data / "work/hprc_r2/HG01943" / f"{old_name}.json"
        if new_json.is_file() and old_json.is_file():
            a, b = json.loads(new_json.read_text()), json.loads(old_json.read_text())
            rows.append({"person": person, "reads_in_the_count_of_the_rehearsal": a["header"]["records"], "reads_in_the_count_of_13_november": b["header"]["records"],
                         "tracked_kmers_kept_rehearsal": a["header"]["n_entries"], "tracked_kmers_kept_13_november": b["header"]["n_entries"],
                         "seconds_rehearsal": a["seconds"], "seconds_13_november": b["seconds"]})
    if rows:  # once the rehearsal is cleaned its databases are gone: the table stays as it was made
        pd.DataFrame(rows).to_csv(out / "read_databases.tsv", sep="\t", index=False)

    # the copy check where the answer is known: calls on a genome taken as right, and calls at planted errors
    trials = []
    for name, folder, what in (("HG002, the truth genome's own run", "hg002_truth", "copy-number issues of either confidence: calls on a genome taken as right"),
                               ("HG002, the truth genome with planted errors", "planted", "high-confidence copy-number issues at planted errors: true calls")):
        t = R / folder / "adjudication"
        cn = read(t / "copy_number.tsv")
        if not len(cn):
            continue
        info = json.loads((t / "adjudication.json").read_text())
        if folder == "planted":  # the issues at an edit, all of whose k-mers lie where reads had been fetched
            ex = pd.read_csv(data / "work/plant/plant1.expected.bed", sep="\t", names=["contig", "start", "end", "signal", "tag"])
            st = pd.read_csv(t / "copies.stretches.bed", sep="\t", names=["contig", "start", "end", "id"])
            zones = {}
            for r in ex.itertuples(index=False):
                zones.setdefault(r.contig, []).append((r.start - 30_000, r.end + 30_000))
            inside = lambda c, x, y: any(a <= x and y <= b for a, b in zones.get(c, []))  # noqa: E731
            covered = {i: all(inside(c, x, y) for c, x, y in zip(g["contig"], g["start"], g["end"])) for i, g in st.groupby("id")}
            cn["planted"] = [";".join(sorted(set(ex.loc[(ex["contig"] == r.sequence) & (ex["start"] < r.end + 5000) & (ex["end"] > r.start - 5000), "tag"])))
                             for r in cn.itertuples(index=False)]
            cn["reads_fetched_at_every_place"] = cn["id"].map(covered).fillna(False)
            cn.to_csv(out / "copy_check_at_planted_errors.tsv", sep="\t", index=False)
            cn = cn[(cn["planted"] != "") & cn["reads_fetched_at_every_place"]]
        else:
            cn.to_csv(out / "copy_check_on_the_truth_genome.tsv", sep="\t", index=False)
        for rule, answers in (("both measures", cn["answer"]), ("the first measure alone", by_the_first_measure_alone(cn))):
            for scope, sel in [("every call", cn["class"].notna())] + [(f"{c} confidence", cn["confidence"] == c) for c in sorted(cn["confidence"].unique())]:
                a = answers[sel]
                trials.append({"genome": name, "calls": what, "of": scope, "rule": rule, "asked": len(a), SHOWS: int((a == SHOWS).sum()),
                               NOT: int((a == NOT).sum()), CANNOT: int((a == CANNOT).sum()), "long_read_count_of_one_copy": info.get("long_read_count_of_one_copy", "")})
        ctl = read(t / "controls.tsv")
        one = info.get("long_read_count_of_one_copy")
        c = pd.to_numeric(ctl["median_count_in_the_long_reads"], errors="coerce")
        c = c[(ctl["kmers_held_once"] >= 50) & c.notna()] / one
        for call, x in (("one copy fewer than the release holds", 1 - c), ("one copy more than the release holds", c - 1)):
            controls.append(pd.DataFrame([{"sample": name, "windows_taken_as_a_call_of": call, "windows": len(x),
                                           SHOWS: int((x >= NEAR).sum()), NOT: int((x <= FAR).sum()), CANNOT: int(((x > FAR) & (x < NEAR)).sum()),
                                           "long_read_count_of_one_copy": one}]))
    pd.DataFrame(trials).to_csv(out / "copy_check_trials.tsv", sep="\t", index=False)

    # missing haplotypes, missing alleles and base errors where the answer is known
    known = []

    def counted(genome, calls, answers):
        known.append({"genome": genome, "calls": calls, "asked": len(answers), SHOWS: int((answers == SHOWS).sum()),
                      NOT: int((answers == NOT).sum()), CANNOT: int((answers == CANNOT).sum())})

    mh = read(R / "planted" / "adjudication" / "missing_haplotypes.tsv")
    if len(mh):
        name = "HG002, the truth genome with planted errors"
        ex = pd.read_csv(data / "work/plant/plant1.expected.bed", sep="\t", names=["contig", "start", "end", "signal", "tag"])
        ed = pd.read_csv(data / "work/plant/plant1.edits.tsv", sep="\t")
        ex = ex[ex["signal"] == "MISSING_HAPLOTYPE"]

        def planted_here(r) -> str:  # the planted error whose missing haplotype is expected within 5 kb of the issue
            x = ex[(ex["contig"] == r.sequence) & (ex["start"] < r.end + 5000) & (ex["end"] > r.start - 5000)]
            return ";".join(sorted(set(x["tag"])))

        def planted(c: str, pos: int) -> int:
            """A place of the truth genome in the coordinates of the planted one: the edits before it on its sequence move it."""
            e = ed[(ed["contig"] == c) & (ed["end"] <= pos)]
            return int(pos + ((e["new_end"] - e["new_start"]) - (e["end"] - e["start"])).sum())

        homologous = [(e.hom_contig, planted(e.hom_contig, int(e.hom_start)), planted(e.hom_contig, int(e.hom_end)), f"{e.id}|{e.kind}|{e.size}|{e.stratum}")
                      for e in ed[ed["kind"] == "swap"].itertuples(index=False)]

        def homologue_of(r) -> str:  # the overwritten stretch at whose homologous place the issue lies
            return ";".join(sorted({tag for c, s, y, tag in homologous if c == r.sequence and s < r.end + 5000 and y > r.start - 5000}))

        hi = mh[mh["confidence"] == "high"].copy()
        hi["planted_missing_haplotype_here"] = [planted_here(r) for r in hi.itertuples(index=False)]
        hi["homologous_place_of_an_overwritten_stretch"] = [homologue_of(r) for r in hi.itertuples(index=False)]
        # long reads were aligned to the planted genome within 50 kb of an edit only
        hi["where"] = np.where(hi["planted_missing_haplotype_here"] != "", "at a planted deletion or overwritten stretch",
                               np.where(hi["homologous_place_of_an_overwritten_stretch"] != "", "at the homologous place of an overwritten stretch",
                                        np.where(hi["alleles_sorted"] > 0, "elsewhere, with long reads there",
                                                 "elsewhere, where no long read was fetched: the truth genome's own calls")))
        hi.drop(columns=["run_of_alleles"], errors="ignore").to_csv(out / "haplotype_check_at_planted_errors.tsv", sep="\t", index=False)
        for where, g in hi.groupby("where", sort=False):
            counted(name, f"high-confidence MISSING_HAPLOTYPE issues {where}", g["answer"])
    th = read(R / "hg002_truth" / "adjudication" / "missing_haplotypes.tsv")
    known_issues = data / "hg002" / "annot" / "hg002v1.1_issues.v4.bed"
    if len(th) and known_issues.is_file():
        ki = pd.read_csv(known_issues, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["contig", "start", "end", "kind"])
        by = {c: g for c, g in ki.groupby("contig")}
        th = th[th["confidence"] == "high"].copy()
        gap, kinds = [], []
        for r in th.itertuples(index=False):
            g = by.get(r.sequence)
            if g is None:
                gap.append(""), kinds.append("")
                continue
            d = np.maximum(0, np.maximum(g["start"].values, r.start) - np.minimum(g["end"].values, r.end))
            gap.append(int(d.min()))
            kinds.append(";".join(sorted(set(g["kind"].values[d == d.min()]))))
        th["bases_to_the_nearest_known_issue_of_the_truth_genome"], th["its_kind"] = gap, kinds
        th.drop(columns=["run_of_alleles"], errors="ignore").to_csv(out / "haplotype_check_on_the_truth_genome.tsv", sep="\t", index=False)
    for folder, name in (("hg002_truth", "HG002, the truth genome's own run"),):
        v = read(R / folder / "adjudication" / "verdicts.tsv", dtype={"label": str})
        iss = read(data / "work/hg002_v1.1/run35" / "issues.tsv", dtype={"contig": str})
        if len(v) and len(iss):
            v = v.merge(iss[["id", "confidence"]], on="id", how="left")
            for cls in ("MISSING_HAPLOTYPE", "MISSING_ALLELE", "BASE_ERROR"):
                for conf in ("high", "low"):
                    g = v[(v["class"] == cls) & (v["confidence"] == conf)]
                    if len(g):
                        counted(name, f"{conf}-confidence {cls} issues: calls on a genome taken as right", g["answer"])
    pd.DataFrame(known).to_csv(out / "allele_check_trials.tsv", sep="\t", index=False)

    pd.DataFrame(checks).to_csv(out / "checks.tsv", sep="\t", index=False)
    pd.DataFrame(made).to_csv(out / "issues_made_again.tsv", sep="\t", index=False)
    pd.DataFrame(asked).to_csv(out / "places_asked_of_the_long_reads.tsv", sep="\t", index=False)
    (pd.concat(again, ignore_index=True) if again else pd.DataFrame()).to_csv(out / "places_asked_again.tsv", sep="\t", index=False)
    (pd.concat(changed, ignore_index=True) if changed else pd.DataFrame()).to_csv(out / "issues_that_failed_requests_changed.tsv", sep="\t", index=False)
    for genome, folder in (("HG002, the truth genome's own run", "hg002_truth"), ("HG002, the truth genome with planted errors", "planted")):
        for f in sorted((R / folder / "adjudication").glob("*.fetch.json")):
            j = json.loads(f.read_text())
            fetches.append({"genome": genome, "reads": f.name.replace(".fetch.json", ""), "regions": j.get("regions"), "bases_asked_for": j.get("bases_asked_for"),
                            "records": j.get("records"), "seconds": j.get("seconds"), "started": j.get("started")})
    pd.DataFrame(fetches).to_csv(out / "remote_fetches.tsv", sep="\t", index=False)
    pd.DataFrame(collapses).to_csv(out / "collapses_by_the_two_measures.tsv", sep="\t", index=False)
    pd.DataFrame(per_hap).to_csv(out / "per_haplotype.tsv", sep="\t", index=False)
    pd.DataFrame(beside).to_csv(out / "copy_check_beside_the_other_assemblies.tsv", sep="\t", index=False)
    pd.DataFrame(bases).to_csv(out / "base_errors_by_two_checks.tsv", sep="\t", index=False)
    pd.DataFrame(adj).to_csv(out / "adjudication.tsv", sep="\t", index=False)
    pd.DataFrame(events).to_csv(out / "label_events.tsv", sep="\t", index=False)
    (pd.concat(controls, ignore_index=True) if controls else pd.DataFrame()).to_csv(out / "controls_as_calls.tsv", sep="\t", index=False)
    (pd.concat(timings, ignore_index=True) if timings else pd.DataFrame()).to_csv(out / "timings.tsv", sep="\t", index=False)
    if (R / "driver.log").is_file():
        gone = re.findall(r"^\[(\S+ \S+)\] (\S+): removed (\S+) \(([0-9.]+) GiB\)$", (R / "driver.log").read_text(), flags=re.M)
        pd.DataFrame(gone, columns=["removed", "sample", "file_under_DATA", "gib"]).to_csv(out / "removed_by_the_clean.tsv", sep="\t", index=False)
    if (R / "progress.tsv").is_file():
        pd.read_csv(R / "progress.tsv", sep="\t", header=None, names=["finished", "sample", "stage", "seconds", "free_gib_after"]).to_csv(
            out / "stages_as_they_ran.tsv", sep="\t", index=False)
    c = pd.DataFrame(checks)
    if len(c):
        pd.set_option("display.width", 250)
        pd.set_option("display.max_rows", 400)
        pd.set_option("display.max_colwidth", 90)
        print(f"{len(c)} numbers set beside an earlier record: {int((c['same'] == 'yes').sum())} the same")
        print(c[c["same"] == "no"][["sample", "what", "an_earlier_record_gives", "the_rehearsal_gives"]].to_string(index=False))


if __name__ == "__main__":
    main()
