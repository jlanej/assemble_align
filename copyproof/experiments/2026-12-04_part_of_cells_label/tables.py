#!/usr/bin/env python3
"""The tables of this record: what the label `part_of_cells` marks in finished runs.

  tables.py DATA OUT_DIR

DATA is the data root. Read: six finished runs under DATA/work (cluster table, issue list, the
copy-number and hapmer tables that say which placement of an event is its locus, `summary.json`,
`scan.scan.json`), the two lists of planted edits, and the two row-by-row tables that the record of
the long reads wrote to DATA/work/missing_alleles_long_reads. Read from git: `calls.py` as it stands
in the commit that carries the tag of 0.1.0. Nothing is run again and nothing under DATA is written.

The label is not re-implemented here. For every run the issues of the missing-k-mer channel are
made again from the stored cluster table, by `issues_from_missing` of the checked-out source and by
the same function of 0.1.0, with the hints the pipeline gives it. The terms of the rule are then
also applied to the cluster rows directly, and `checks.tsv` holds the two against each other.

Terms, all from the two records of 2026-11-14 (`../2026-11-14_missing_alleles_by_parent`,
`../2026-11-14_missing_alleles_long_reads`):
  placement   one row of a run's missing_clusters.tsv
  event       placements that hold mostly the same reads (column twin_group)
  strong      6 reads or more and 5 tracked k-mers or more
  in a parent's reads   half or more of the placement's tracked k-mers are in the mother's read
              database, or half or more in the father's; otherwise in neither parent's reads
  read count  the median count, in the child's reads, of the placement's tracked k-mers
The rule (src/copyproof/calls.py), for a missing allele that is an issue of its own:
  term a      no tracked k-mer of the placement is in either parent's read database
  term b      the read count is below the depth of one copy, as the run's summary.json gives it

Writes
  runs.tsv                     the six runs, and whether their stored issue lists are made again
  against_0.1.0.tsv            the issues by the function of 0.1.0 and by this one, column by column
  labelled_placements.tsv      missing-allele placements by strength and the parents' reads: how many
                               pass each term, how many are issues of their own, how many are labelled
  issues_with_and_without.tsv  the issue lists: missing alleles by role and confidence, with the
                               labelled ones counted and taken off
  events_by_long_reads.tsv     the two releases: the events of the long-read record by their long-read
                               group, labelled or not
  not_labelled.tsv             every strong placement in neither parent's reads that is not labelled,
                               with the reason and what the long reads or the truth genome say
  truth_genome_holds.tsv       HG002, hprc_year2: labelled or not, by whether the truth genome holds
                               the allele
  planted_control.tsv          the placements that planted errors made: none should be labelled
  checks.tsv                   checks of the above
"""

import json
import subprocess
import sys
import types
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]  # the copyproof folder
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(HERE.parent / "2026-11-14_missing_alleles_long_reads"))
import copyproof  # noqa: E402
from copyproof import calls as C  # noqa: E402
import placements as LR  # noqa: E402  (the long-read record's own sorting of events)

DATA, out = Path(sys.argv[1]), Path(sys.argv[2])
W = DATA / "work"
out.mkdir(parents=True, exist_ok=True)

FROZEN = "c45117ecde043f6ee6e1fdffd9565129f511ab4e"  # the commit that the tag copyproof-0.1.0 is on
# key, what is audited, run directory under DATA/work, role
RUNS = [
    ("HG002_hprc_year2", "HG002: the assembly hprc_year2", "rung6/hg002_calibration/hprc_year2", "audited"),
    ("HG002_truth_genome", "HG002: the truth genome itself", "hg002_v1.1/run35_trio", "audited"),
    ("HG01943_release", "HG01943: HPRC release 2", "hprc_r2/HG01943", "audited"),
    ("NA19240_release", "NA19240: HPRC release 2", "rung6/NA19240_short", "audited"),
    ("HG002_truth_genome_planted", "HG002: the truth genome itself, with planted errors", "plant/run35_trio", "control"),
    ("NA19240_release_planted", "NA19240: HPRC release 2, with planted errors", "rung6/plant/run", "control"),
]
PLANTED = {"HG002_truth_genome": ("HG002_truth_genome_planted", "plant/plant1.edits.tsv"),
           "NA19240_release": ("NA19240_release_planted", "rung6/plant/plant1.edits.tsv")}
RELEASES = ["NA19240_release", "HG01943_release"]  # the runs whose long reads the long-read record read
CALL = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]
CLASS = {"yes": "in a parent's reads", "no": "in neither parent's reads"}
SIGNATURE = ["contig", "kind", "n_reads_locus", "tracked_kmers", "median_count", "reads_fwd", "reads_rev", "frac_in_mother",
             "frac_in_father", "size"]  # as in the record of the parents' reads: what tells one placement from another
# why an event of the long-read record is not labelled, and the column that counts it
REASONS = {"a k-mer in a parent's reads": "not_labelled_a_kmer_in_a_parents_reads",
           "read count at one copy or more": "not_labelled_read_count_at_one_copy_or_more",
           "inside a missing haplotype": "not_labelled_inside_a_missing_haplotype",
           "its placements for different reasons": "not_labelled_its_placements_for_different_reasons"}


def share(k: int, n: int):
    return round(k / n, 3) if n else ""


def calls_of_0_1_0():
    """`calls.py` of 0.1.0, read from git and loaded beside the checked-out package (its one import
    from the package, `windows`, has not changed since)."""
    src = subprocess.run(["git", "-C", str(REPO), "show", f"{FROZEN}:copyproof/src/copyproof/calls.py"],
                         capture_output=True, text=True, check=True).stdout
    mod = types.ModuleType("copyproof._calls_of_0_1_0")
    mod.__package__ = "copyproof"
    exec(compile(src, "calls.py of 0.1.0", "exec"), mod.__dict__)
    return mod


def hints(run: Path, single_group: bool):
    """Where the other channels point, as the pipeline hands it to `issues_from_missing`: the hapmer
    issues, and the copy-number issues with the role `locus` before any other channel vouches."""
    firm = C.issues_from_cn(pd.read_csv(run / "cn_segments.tsv", sep="\t"), single_group)
    hap = C.issues_from_hapmers(pd.read_csv(run / "hapmer_switches.tsv", sep="\t"), pd.read_csv(run / "hapmer_pieces.tsv", sep="\t"))
    parts = [t for t in (hap, firm[firm["role"] == "locus"]) if len(t)]
    return pd.concat(parts, ignore_index=True) if parts else None


def not_in(base: pd.DataFrame, other: pd.DataFrame) -> pd.DataFrame:
    """Rows of `other` without a counterpart in `base` (same sequence, kind and numbers). Positions
    are not compared: an edit moves everything behind it."""
    left = Counter(base[SIGNATURE].itertuples(index=False, name=None))
    new = []
    for row in other[SIGNATURE].itertuples(index=False, name=None):
        if left[row] > 0:
            left[row] -= 1
            new.append(False)
        else:
            new.append(True)
    return other[np.array(new, dtype=bool)]


OLD = calls_of_0_1_0()
runs, against, checks, loaded = [], [], [], {}
for key, what, rel, role in RUNS:
    run = W / rel
    c = pd.read_csv(run / "missing_clusters.tsv", sep="\t")
    s = json.loads((run / "summary.json").read_text())
    meta = json.loads((run / "scan.scan.json").read_text())
    one_copy = s["depth_per_copy"]
    assert c[["frac_in_mother", "frac_in_father"]].notna().all().all(), rel
    assert (c["frac_in_mother"] == c["frac_in_parent1"]).all() and (c["frac_in_father"] == c["frac_in_parent2"]).all(), rel
    c["strength"] = np.where((c["n_reads_locus"] >= 6) & (c["tracked_kmers"] >= 5), "strong", "weak")
    c["parent_max"] = c[["frac_in_mother", "frac_in_father"]].max(axis=1)
    c["in_a_parents_reads"] = np.where(c["parent_max"] >= 0.5, "yes", "no")
    c["term_a"] = c["parent_max"] == 0  # no tracked k-mer in either parent's reads
    c["term_b"] = c["median_count"] < one_copy  # read count below the depth of one copy

    # the issues of the channel, made again from the stored table
    prefer = hints(run, sum(1 for g in meta["groups"] if g["sequences"] > 0) < 2)
    new = C.issues_from_missing(c, meta["sample"], prefer=prefer, depth_per_copy=one_copy)
    was = OLD.issues_from_missing(c, meta["sample"], prefer=prefer)
    stored = pd.read_csv(run / "issues.tsv", sep="\t")
    st = stored[stored["class"].str.startswith("MISSING_")]
    rows_of = lambda t: Counter(t[CALL].astype({"score": float}).itertuples(index=False, name=None))  # noqa: E731
    again = sum((rows_of(new) & rows_of(st)).values())

    # each missing-allele issue is one row of the cluster table: same sequence, same start
    al = c[c["kind"] == "MISSING_ALLELE"]
    assert not al.duplicated(["contig", "start"]).any() and (al["start"] >= 0).all(), rel
    iss = new[new["class"] == "MISSING_ALLELE"]
    m = al.merge(iss[["contig", "start", "role", "confidence", "label"]], on=["contig", "start"], how="left", validate="one_to_one")
    assert m["role"].notna().sum() == len(iss), rel
    m["is_an_issue"] = m["role"].notna()  # the others lie in a run of three or more: a missing haplotype
    m["labelled"] = m["label"] == C.PART_OF_CELLS
    loaded[key] = {"run": run, "clusters": c, "alleles": m, "issues": new, "one_copy": one_copy}

    grows = lambda col: int(sum(x != y and x.startswith(y) for x, y in zip(new[col], was[col])))  # noqa: E731
    same = lambda col: int((new[col].values == was[col].values).sum())  # noqa: E731
    text_added = (new["summary"].values != was["summary"].values)
    in_neither = (new["class"] == "MISSING_ALLELE") & new["evidence"].str.contains("in_parent1=0.0;in_parent2=0.0", regex=False)
    runs.append({
        "run": key, "what": what, "role": role, "directory": f"DATA/work/{rel}", "copyproof_of_the_stored_run": s["copyproof"],
        "finished": json.loads((run / "run.json").read_text())["finished"], "depth_per_copy": one_copy,
        "placements": len(c), "missing_allele_placements": len(al), "strong_missing_allele_placements": int((al["strength"] == "strong").sum()),
        "issues_in_the_stored_list": len(stored), "of_them_from_the_missing_channel": len(st),
        "made_again_with_the_same_call_and_role": again,
    })
    against.append({
        "run": key, "issues_by_0.1.0": len(was), "issues_by_this_source": len(new),
        **{f"same_{col}": same(col) for col in CALL},
        "same_summary": same("summary"), "summary_longer_and_begins_the_same": grows("summary"),
        "same_evidence": same("evidence"), "evidence_longer_and_begins_the_same": grows("evidence"),
        "missing_alleles_in_neither_parents_reads": int(in_neither.sum()), "of_them_with_text_added": int((in_neither & text_added).sum()),
        "other_issues_with_text_added": int((~in_neither & text_added).sum()),
        "labelled": int((new["label"] == C.PART_OF_CELLS).sum()), "labelled_by_0.1.0": int(("label" in was.columns) and (was["label"] != "").sum()),
    })
    tally = new.attrs[C.PART_OF_CELLS]
    checks.append({
        "run": key,
        # the label of the function against the two terms applied to the cluster rows
        "labelled_issues": int(m["labelled"].sum()),
        "issues_where_both_terms_hold": int((m["is_an_issue"] & m["term_a"] & m["term_b"]).sum()),
        "label_is_both_terms_on_every_issue": bool((m.loc[m["is_an_issue"], "labelled"] == (m["term_a"] & m["term_b"])[m["is_an_issue"]]).all()),
        "labelled_issues_of_another_class": int(((new["label"] != "") & (new["class"] != "MISSING_ALLELE")).sum()),
        "tally_of_the_function_agrees": bool(tally["missing_alleles"] == len(iss) and tally["in_neither_parents_reads"] == int((m["is_an_issue"] & m["term_a"]).sum())
                                             and tally["below_one_copy"] == int(m["labelled"].sum())),
        "labelled_and_half_or_more_of_the_kmers_in_a_parent": int((m["labelled"] & (m["in_a_parents_reads"] == "yes")).sum()),
        "highest_read_count_of_a_labelled_issue": float(m.loc[m["labelled"], "median_count"].max()),
        "lowest_read_count_in_neither_parent_and_not_labelled_for_term_b": float(m.loc[m["is_an_issue"] & m["term_a"] & ~m["term_b"], "median_count"].min()),
    })
    print(f"{key}: {len(new)} issues of the channel, {again} of the stored {len(st)} made again, {int(m['labelled'].sum())} labelled", flush=True)

pd.DataFrame(runs).to_csv(out / "runs.tsv", sep="\t", index=False)
pd.DataFrame(against).to_csv(out / "against_0.1.0.tsv", sep="\t", index=False)

# ---- placements: the terms, the issues, the label ---------------------------------------------------
rows = []
for key, _, _, _ in RUNS:
    m = loaded[key]["alleles"]
    for strength in ("strong", "weak"):
        for par in ("yes", "no"):
            x = m[(m["strength"] == strength) & (m["in_a_parents_reads"] == par)]
            both = x["term_a"] & x["term_b"]
            rows.append({
                "run": key, "strength": strength, "placements_are": CLASS[par], "placements": len(x), "events": int(x["twin_group"].nunique()),
                "read_count_below_one_copy": int(x["term_b"].sum()),
                "no_kmer_in_either_parent": int(x["term_a"].sum()), "a_kmer_in_a_parent": int((~x["term_a"]).sum()),
                "no_kmer_in_either_parent_and_below_one_copy": int(both.sum()),
                "no_kmer_in_either_parent_and_at_one_copy_or_more": int((x["term_a"] & ~x["term_b"]).sum()),
                "issues_of_their_own": int(x["is_an_issue"].sum()), "inside_a_missing_haplotype": int((~x["is_an_issue"]).sum()),
                "labelled": int(x["labelled"].sum()), "share_labelled": share(int(x["labelled"].sum()), len(x)),
                "both_terms_hold_inside_a_missing_haplotype": int((both & ~x["is_an_issue"]).sum()),
                "events_with_a_labelled_placement": int(x.loc[x["labelled"], "twin_group"].nunique()),
            })
placements = pd.DataFrame(rows)
placements.to_csv(out / "labelled_placements.tsv", sep="\t", index=False)

# ---- the issue lists, with the labelled issues counted and taken off --------------------------------
rows = []
for key, _, _, role in RUNS:
    if role != "audited":
        continue
    new = loaded[key]["issues"]
    a = new[new["class"] == "MISSING_ALLELE"]
    lab = a["label"] == C.PART_OF_CELLS
    groups = [(f"{r}, {conf}", (a["role"] == r) & (a["confidence"] == conf)) for r in ("locus", "twin") for conf in ("high", "low")]
    groups += [("locus or twin, high", a["confidence"] == "high"), ("locus or twin, low", a["confidence"] == "low"),
               ("locus, high or low", a["role"] == "locus"), ("locus or twin, high or low", pd.Series(True, index=a.index))]
    for name, sel in groups:
        n, k = int(sel.sum()), int((sel & lab).sum())
        rows.append({"run": key, "class": "MISSING_ALLELE", "role_and_confidence": name, "issues": n, "labelled": k, "without_the_labelled": n - k,
                     "share_labelled": share(k, n)})
    stored = int(next(r for r in runs if r["run"] == key)["issues_in_the_stored_list"])
    k = int((new["label"] == C.PART_OF_CELLS).sum())
    rows.append({"run": key, "class": "the whole issue list", "role_and_confidence": "every role, high or low", "issues": stored, "labelled": k,
                 "without_the_labelled": stored - k, "share_labelled": share(k, stored)})
issue_lists = pd.DataFrame(rows)
issue_lists.to_csv(out / "issues_with_and_without.tsv", sep="\t", index=False)

# ---- the two releases: the events of the long-read record, labelled or not ---------------------------
P = pd.read_csv(W / LR.WORK / "placements.tsv", sep="\t")  # one row per strong missing-allele placement
M = pd.read_csv(W / LR.WORK / "other_rows_of_the_events.tsv", sep="\t")  # the other rows of the same events
ev = []
for key in RELEASES:
    a, b = P[(P["run"] == key) & P["long_read_group"].notna()], M[M["run"] == key]
    groups = {e: list(g) for e, g in a.groupby("event")["long_read_group"]}
    for e, g in b.groupby("event")["long_read_group"]:
        groups[e] = groups[e] + list(g)
    m = loaded[key]["alleles"]
    strong = m[m["strength"] == "strong"].set_index("cluster")
    assert set(a["cluster"]) == set(strong.index), key
    assert (strong.loc[a["cluster"], "twin_group"].values == a["event"].values).all(), key
    assert (strong.loc[a["cluster"], "in_a_parents_reads"].values == a["in_a_parents_reads"].values).all(), key
    for e, x in strong.groupby("twin_group"):
        n, k = len(x), int(x["labelled"].sum())
        why = ""
        if k == 0:  # one reason per event: the first of the three that holds for all its strong placements, else the mix
            if (~x["term_a"]).all():
                why = "a k-mer in a parent's reads"
            elif (x["term_a"] & ~x["term_b"]).all():
                why = "read count at one copy or more"
            elif (~x["is_an_issue"]).all():
                why = "inside a missing haplotype"
            else:
                why = "its placements for different reasons"
        ev.append({"run": key, "event": int(e), "in_a_parents_reads": x["in_a_parents_reads"].iloc[0], "strong_placements": n, "labelled_placements": k,
                   "event_group": LR.event_group(groups[e]), "not_labelled_because": why,
                   "one_class": x["in_a_parents_reads"].nunique() == 1})
E = pd.DataFrame(ev)
assert E["one_class"].all()
rows = []
for key in RELEASES:
    for par in ("no", "yes"):
        g = E[(E["run"] == key) & (E["in_a_parents_reads"] == par)]
        for name in LR.GROUPS + ["all"]:
            x = g if name == "all" else g[g["event_group"] == name]
            lab = x["labelled_placements"] > 0
            row = {"run": key, "events_are": CLASS[par], "long_reads": name, "events": len(x), "labelled": int(lab.sum()),
                   "of_them_at_every_strong_placement": int((x["labelled_placements"] == x["strong_placements"]).sum()),
                   "not_labelled": int((~lab).sum())}
            for why, col in REASONS.items():
                row[col] = int((x["not_labelled_because"] == why).sum())
            rows.append(row)
both = pd.DataFrame(rows)
total = both.groupby(["events_are", "long_reads"], sort=False).sum(numeric_only=True).reset_index()
total.insert(0, "run", "both releases")
events = pd.concat([both, total], ignore_index=True)
events.to_csv(out / "events_by_long_reads.tsv", sep="\t", index=False)
# the events as the long-read record counts them: its own table, row by row
theirs = pd.read_csv(HERE.parent / "2026-11-14_missing_alleles_long_reads" / "long_reads_events.tsv", sep="\t")
mine = both[both["long_reads"] != "all"].rename(columns={"events_are": "class"})
cmp = theirs.merge(mine, on=["run", "class", "long_reads"], suffixes=("_theirs", "_mine"))
events_agree = len(cmp) == len(theirs) and bool((cmp["events_theirs"] == cmp["events_mine"]).all())

# ---- every strong placement in neither parent's reads that is not labelled ----------------------------
rows = []
group_of_event = {(r.run, r.event): r.event_group for r in E.itertuples(index=False)}
for key, _, _, role in RUNS:
    if role != "audited":
        continue
    m, one_copy = loaded[key]["alleles"], loaded[key]["one_copy"]
    labelled_events = set(m.loc[m["labelled"], "twin_group"])
    x = m[(m["strength"] == "strong") & (m["in_a_parents_reads"] == "no") & ~m["labelled"]].sort_values(["contig", "start"])
    for r in x.itertuples(index=False):
        why = "a k-mer in a parent's reads" if not r.term_a else ("read count at one copy or more" if not r.term_b else "inside a missing haplotype")
        row = {"run": key, "cluster": int(r.cluster), "sequence": r.contig, "start": int(r.start), "event": int(r.twin_group), "reads": int(r.n_reads_locus),
               "tracked_kmers": int(r.tracked_kmers), "read_count": float(r.median_count), "read_count_over_depth_per_copy": round(float(r.median_count) / one_copy, 2),
               "share_of_kmers_in_the_mother": float(r.frac_in_mother), "share_of_kmers_in_the_father": float(r.frac_in_father),
               "an_issue_of_its_own": "yes" if r.is_an_issue else "no", "not_labelled_because": why,
               "another_placement_of_the_event_is_labelled": "yes" if r.twin_group in labelled_events else "no",
               "long_reads_of_the_event": group_of_event.get((key, int(r.twin_group)), ""),
               "truth_genome_holds_it": ("yes" if r.frac_in_truth >= 0.5 else "no") if key == "HG002_hprc_year2" else ""}
        rows.append(row)
left = pd.DataFrame(rows)
left.to_csv(out / "not_labelled.tsv", sep="\t", index=False)

# ---- HG002, hprc_year2: what the truth genome holds ---------------------------------------------------
m = loaded["HG002_hprc_year2"]["alleles"]
rows = []
for strength in ("strong", "weak"):
    x = m[m["strength"] == strength]
    held = x["frac_in_truth"] >= 0.5
    for name, sel in (("in a parent's reads", x["in_a_parents_reads"] == "yes"),
                      ("in neither parent's reads", x["in_a_parents_reads"] == "no"),
                      ("in neither parent's reads, labelled", (x["in_a_parents_reads"] == "no") & x["labelled"]),
                      ("in neither parent's reads, not labelled: read count at one copy or more", (x["in_a_parents_reads"] == "no") & x["term_a"] & ~x["term_b"]),
                      ("in neither parent's reads, not labelled: a k-mer in a parent's reads", (x["in_a_parents_reads"] == "no") & ~x["term_a"]),
                      ("in neither parent's reads, not labelled: inside a missing haplotype",
                       (x["in_a_parents_reads"] == "no") & x["term_a"] & x["term_b"] & ~x["is_an_issue"])):
        rows.append({"run": "HG002_hprc_year2", "strength": strength, "placements_are": name, "placements": int(sel.sum()),
                     "truth_genome_holds_the_allele": int((sel & held).sum()), "share": share(int((sel & held).sum()), int(sel.sum()))})
truth = pd.DataFrame(rows)
truth.to_csv(out / "truth_genome_holds.tsv", sep="\t", index=False)

# ---- the placements that planted errors made ---------------------------------------------------------
rows = []
for key, (pkey, edits) in PLANTED.items():
    e = pd.read_csv(W / edits, sep="\t")
    for strength in ("strong", "weak"):
        base = loaded[key]["alleles"]
        pl = loaded[pkey]["alleles"]
        made = not_in(base[base["strength"] == strength], pl[pl["strength"] == strength])
        rows.append({"run": key, "planted_run": pkey, "edits": len(e), "strength": strength, "placements_made_by_the_edits": len(made),
                     "events": int(made["twin_group"].nunique()), "in_a_parents_reads": int((made["in_a_parents_reads"] == "yes").sum()),
                     "in_neither_parents_reads": int((made["in_a_parents_reads"] == "no").sum()),
                     "no_kmer_in_either_parent": int(made["term_a"].sum()), "read_count_below_one_copy": int(made["term_b"].sum()),
                     "labelled": int(made["labelled"].sum()),
                     "labelled_in_the_unedited_run": int(base.loc[base["strength"] == strength, "labelled"].sum()),
                     "labelled_in_the_planted_run": int(pl.loc[pl["strength"] == strength, "labelled"].sum())})
control = pd.DataFrame(rows)
control.to_csv(out / "planted_control.tsv", sep="\t", index=False)

# ---- checks ---------------------------------------------------------------------------------------------
for row in checks:
    row["events_of_the_long_read_record_counted_the_same"] = events_agree if row["run"] in RELEASES else ""
pd.DataFrame(checks).to_csv(out / "checks.tsv", sep="\t", index=False)

# ---- to the terminal --------------------------------------------------------------------------------------
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
print(f"copyproof {copyproof.__version__}; 0.1.0 is {FROZEN[:7]}")
print(pd.DataFrame(against).T.to_string())
print(placements[placements["strength"] == "strong"].drop(columns=["strength"]).to_string(index=False))
print(events[events["run"] == "both releases"].drop(columns=["run"]).to_string(index=False))
print(left.groupby(["run", "not_labelled_because"]).size().to_string())
print(control.to_string(index=False))
print(pd.DataFrame(checks).T.to_string())
