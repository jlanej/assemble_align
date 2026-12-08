#!/usr/bin/env python3
"""The numbers declared before the pilot, each with where it comes from: predictions.tsv.

  predictions.py [OUT_DIR]

Every number that a committed table holds is read from that table here, so that the prediction and
its source cannot drift apart: the tables of the earlier records, and those of the rehearsal
(`rehearsal/`, written by rehearsal.py before the push), in which the two releases that had been
run were run again with 0.1.1.

Until the rehearsal's tables exist, the counts per haplotype are the constants below. They were
counted on 2026-12-07 from the issue lists of the two releases as they then were (NA19240's scored
run of the held-out test; HG01943's run of 13 November, which was made with long reads, without
the issues that the long reads made or changed).

Columns: `id` is what tables.py looks a prediction up by; `predicted_count` of `predicted_of` is a
count with its denominator, or, for the rows "per haplotype", the low and the high end of the range
the median of the drawn samples is expected in; `rule` says what is done with it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
FISHER = "holds unless the pilot's share is below this one by a one-sided Fisher exact test at 5%"
RANGE = "an expectation, not a test: half of the lower to twice the higher of the two releases seen"
NONE = "an anchor reported beside the pilot's number; no verdict"

# high-confidence issues on the sequences of each haplotype (paternal, maternal), counted on 2026-12-07
PER_HAPLOTYPE = {  # class: (NA19240, scored run; HG01943, run of 13 November without the long reads' issues)
    "MISSING_ALLELE": ((623, 635), (530, 555)),
    "MISSING_ALLELE labelled part_of_cells": (None, None),  # from the label's record, below
    "MISSING_ALLELE without the labelled": (None, None),
    "MISSING_HAPLOTYPE": ((36, 40), (22, 22)),
    "EXPANSION": ((32, 36), (43, 40)),
    "BASE_ERROR": ((39, 37), (20, 22)),
    "COLLAPSE": ((4, 8), (20, 16)),
    "PHASE_SWITCH": ((7, 11), (2, 5)),
    "UNSUPPORTED_JOIN": ((4, 3), (6, 5)),  # the two classes of the run with long reads
    "FALSE_JOIN": ((0, 3), (2, 3)),
}


def main() -> None:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    rows = []

    # the seven comparisons: the predictions of the held-out test, unchanged
    held = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "predictions.tsv", sep="\t", dtype={"score": str})
    for r in held.itertuples(index=False):
        rows.append({"id": r.score, "what": r.what, "predicted_count": int(r.predicted_count), "predicted_of": int(r.predicted_of),
                     "source": f"2026-11-14_na19240_heldout/predictions.tsv (HG002; {r.source})", "rule": FISHER})

    # the label: labelled events that the long reads can sort, and those they hold beside the release's sequence
    ev = pd.read_csv(EXP / "2026-12-04_part_of_cells_label" / "events_by_long_reads.tsv", sep="\t")
    both = ev[(ev["run"] == "both releases") & (ev["events_are"] == "in neither parent's reads")].set_index("long_reads")["labelled"]
    sortable = int(both[["no long read holds the allele", "a minority do", "about half do", "nearly all do"]].sum())
    beside = int(both[["a minority do", "about half do"]].sum())
    rows.append({"id": "label", "what": "labelled events that the release's own long reads can sort: held beside the release's sequence",
                 "predicted_count": beside, "predicted_of": sortable,
                 "source": "2026-12-04_part_of_cells_label/events_by_long_reads.tsv (HG01943 and NA19240, on which the rule was made)", "rule": FISHER})
    par = ev[(ev["run"] == "both releases") & (ev["events_are"] == "in a parent's reads")].set_index("long_reads")["events"]
    rows.append({"id": "inherited alleles", "what": "missing-allele events in a parent's reads that the long reads can sort: the long reads hold the allele",
                 "predicted_count": int(par[["a minority do", "about half do", "nearly all do"]].sum()),
                 "predicted_of": int(par[["no long read holds the allele", "a minority do", "about half do", "nearly all do"]].sum()),
                 "source": "2026-12-04_part_of_cells_label/events_by_long_reads.tsv (HG01943 688 of 703, NA19240 166 of 190)", "rule": NONE})

    # the hapmer audit on a Verkko assembly, phased without the parents
    sm = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "verkko_hapmers_summary.tsv", sep="\t").set_index("what")["n"]
    conf, contra = int(sm["... confirmed with 10 sites or more"]), int(sm["... contradicted with 10 sites or more"])
    rows.append({"id": "phase switches", "what": "switch calls with 10 sites or more on the Verkko assembly that the trio-phased haplotypes confirm, of those they confirm or contradict",
                 "predicted_count": conf, "predicted_of": conf + contra, "source": "2026-11-14_na19240_heldout/verkko_hapmers_summary.tsv (NA19240)", "rule": FISHER})
    sq = pd.read_csv(EXP / "2026-11-14_na19240_heldout" / "verkko_hapmers_sequences.tsv", sep="\t")
    h = sq[sq["group"].isin(["hap1", "hap2"]) & sq["parent_by_hapmers"].isin(["mother", "father"]) & (sq["parent_by_labels"] != "unclear")]
    rows.append({"id": "phase sequences", "what": "assessed sequences of the two haplotype files for which hapmers and the trio-phased haplotypes name the same parent, of those the haplotypes can name",
                 "predicted_count": int((h["parent_by_hapmers"] == h["parent_by_labels"]).sum()), "predicted_of": len(h),
                 "source": "2026-11-14_na19240_heldout/verkko_hapmers_sequences.tsv (NA19240)", "rule": FISHER})
    for what in ("PHASE_SWITCH calls", "PHASE_SWITCH calls with 10 sites or more", "... unclear with 10 sites or more", "... confirmed with under 10 sites",
                 "... contradicted with under 10 sites", "MISPLACED_PIECE calls", "bins that follow the other parent by the trio-phased haplotypes",
                 "... of those, flagged by the audit", "bins flagged by the audit"):
        rows.append({"id": f"phase: {what}", "what": f"the Verkko assembly of NA19240: {what.lstrip('. ')}", "predicted_count": int(sm[what]), "predicted_of": "",
                     "source": "2026-11-14_na19240_heldout/verkko_hapmers_summary.tsv (NA19240)", "rule": NONE})

    # issues per haplotype: the range the median of the drawn samples is expected in
    lab = pd.read_csv(EXP / "2026-12-04_part_of_cells_label" / "issues_with_and_without.tsv", sep="\t")
    hi = lab[(lab["class"] == "MISSING_ALLELE") & (lab["role_and_confidence"] == "locus or twin, high")].set_index("run")
    labelled = {k: (int(hi.at[k, "labelled"]) / 2, int(hi.at[k, "without_the_labelled"]) / 2) for k in ("NA19240_release", "HG01943_release")}
    again = HERE / "rehearsal" / "per_haplotype.tsv"  # both releases run again with 0.1.1, the scored run without long reads
    reh = pd.read_csv(again, sep="\t") if again.is_file() and again.stat().st_size > 1 else None
    if reh is not None and set(reh["sample"]) >= {"NA19240", "HG01943"}:
        reh = reh.set_index(["sample", "class"])
    else:
        reh = None
    for cls, (na, hg) in PER_HAPLOTYPE.items():
        if reh is not None:
            base = cls.split(" ")[0]
            def value(sample):
                if (sample, base) not in reh.index:
                    return 0.0
                r = reh.loc[(sample, base)]
                if cls.endswith("part_of_cells"):
                    return float(r["labelled_part_of_cells"]) / 2
                if cls.endswith("without the labelled"):
                    return (float(r["issues"]) - float(r["labelled_part_of_cells"])) / 2
                return float(r["per_haplotype"])
            a, b = value("NA19240"), value("HG01943")
            src = "rehearsal/per_haplotype.tsv (both releases run again with 0.1.1)"
        elif na is None:
            i = 0 if cls.endswith("part_of_cells") else 1
            a, b = labelled["NA19240_release"][i], labelled["HG01943_release"][i]
            src = "2026-12-04_part_of_cells_label/issues_with_and_without.tsv (issues of both haplotypes, halved)"
        else:
            a, b = sum(na) / 2, sum(hg) / 2
            src = "counted from the two issue lists on 2026-12-07; counted again in the rehearsal"
        rows.append({"id": f"per haplotype: {cls}", "what": f"high-confidence {cls} issues per haplotype (NA19240 {a:g}, HG01943 {b:g})",
                     "predicted_count": round(min(a, b) / 2, 2), "predicted_of": round(max(a, b) * 2, 2), "source": src, "rule": RANGE})

    # the copy check, where the answer is known (rehearsal/copy_check_trials.tsv; PLAN.md, "What the rehearsal changed")
    trials = HERE / "rehearsal" / "copy_check_trials.tsv"
    shows = "the long reads show it"
    if trials.is_file() and trials.stat().st_size > 1:
        t = pd.read_csv(trials, sep="\t")
        t = t[(t["rule"] == "both measures") & (t["of"] == "every call")].set_index("genome")
        planted, truth = t.loc["HG002, the truth genome with planted errors"], t.loc["HG002, the truth genome's own run"]
        src = "rehearsal/copy_check_trials.tsv (the calls the rule was changed on)"
        p_n, p_of, t_n, t_of = int(planted[shows]), int(planted["asked"]), int(truth[shows]), int(truth["asked"])
    else:
        src, (p_n, p_of, t_n, t_of) = "two trials on 2026-12-07; made again by rehearsal.py --trials", (32, 40, 0, 49)
    rows.append({"id": "copy check: planted errors", "what": "high-confidence copy-number issues at errors planted in the truth genome that the long reads show",
                 "predicted_count": p_n, "predicted_of": p_of, "source": src, "rule": NONE})
    rows.append({"id": "copy check: the truth genome's own calls", "what": "copy-number issues of the truth genome's own run, of either confidence, that the long reads show",
                 "predicted_count": t_n, "predicted_of": t_of, "source": src, "rule": NONE})
    rows.append({"id": "copy check: ordinary sequence", "what": "control windows of the planted genome, taken as a call of one copy fewer or one copy more, that the long reads show",
                 "predicted_count": 0, "predicted_of": 39, "source": "rehearsal/controls_as_calls.tsv", "rule": "in a pilot sample, more than 1 in 20 sets that sample's answers on copies apart"})

    # the check of missing haplotypes, where the answer is known (rehearsal/allele_check_trials.tsv)
    known = HERE / "rehearsal" / "allele_check_trials.tsv"
    if known.is_file() and known.stat().st_size > 1:
        k = pd.read_csv(known, sep="\t")
        for key, name in (("at a planted deletion or overwritten stretch", "haplotype check: planted errors"),
                          ("at the homologous place of an overwritten stretch", "haplotype check: the homologous place")):
            g = k[k["calls"].str.endswith(key)]
            if len(g):
                rows.append({"id": name, "what": f"high-confidence missing haplotypes of the truth genome with planted errors, {key}, that the long reads show",
                             "predicted_count": int(g[shows].iloc[0]), "predicted_of": int(g["asked"].iloc[0]),
                             "source": "rehearsal/allele_check_trials.tsv", "rule": NONE})

    cols = ["id", "what", "predicted_count", "predicted_of", "source", "rule"]
    pd.DataFrame(rows, columns=cols).to_csv(out / "predictions.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows, columns=cols)[["id", "predicted_count", "predicted_of"]].to_string(index=False))


if __name__ == "__main__":
    main()
