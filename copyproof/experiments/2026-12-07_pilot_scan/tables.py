#!/usr/bin/env python3
"""The tables of the pilot scan.

  tables.py sample SAMPLE SAMPLE_DIR          one sample's small tables, into SAMPLE_DIR/tables
  tables.py pilot PILOT_DIR OUT_DIR [SAMPLES.tsv [FIRST_N]]   every declared number, from the samples' tables
                                              (FIRST_N: the first N samples of the list, a part of the pilot)

Nothing here makes a call or changes one. `sample` runs as the last stage of a sample, while its run
directories are whole; it reads the issue lists, the summaries, the scores and the tables of the
long-read check, and writes counts. `pilot` runs when the samples are done; it sets each declared
number beside its prediction (predictions.tsv) and applies the rules of PREREGISTRATION.md:

  per_haplotype.tsv         section 3.1: high-confidence issues per haplotype, class by class and
                            sample by sample
  per_haplotype_estimates.tsv   the estimates with their intervals, from the drawn samples
  rare_classes.tsv          the classes too rare for an estimate: an upper bound
  rung5_verdicts.tsv        section 3.2: the seven comparisons on the named samples
  label_verdict.tsv, label_by_sample.tsv, label_terms.tsv    section 3.3: the label `part_of_cells`
  phase_audit.tsv           section 3.4: the hapmer audit on the two Verkko assemblies
  adjudication.tsv          section 4: the answers of the long-read check, class by class
  controls_as_calls.tsv     section 4: ordinary sequence put to the copy check as if it were a call
  samples_run.tsv, timings.tsv, runs.tsv    what was run, how long it took, what each run reports
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, fisher_exact

HERE = Path(__file__).resolve().parent
SEED = 20261207
BOOTSTRAPS = 10_000
MIN_FOR_INTERVAL = 5  # drawn samples from which an interval is given
SHOWS, NOT, CANNOT, UNCHECKED = "the long reads show it", "the long reads do not show it", "cannot say", "not checked"
GROUPS = ["no long read holds the allele", "a minority do", "about half do", "nearly all do", "too few reads to say"]
BESIDE, TOO_FEW = (GROUPS[1], GROUPS[2]), GROUPS[4]
FREQUENT = ["MISSING_ALLELE", "MISSING_HAPLOTYPE", "EXPANSION", "BASE_ERROR", "COLLAPSE", "PHASE_SWITCH"]
RARE = ["UNSUPPORTED", "MISPLACED_PIECE", "MISSING_JUNCTION"]
WITH_LONG_READS = ["UNSUPPORTED_JOIN", "FALSE_JOIN"]  # classes that only the run with long reads has
NEAR, FAR = 2 / 3, 1 / 3
WHAT = {
    "1": "high-confidence copy-number issues confirmed by both other assemblies",
    "2 gain": "assessable discordances of 5 kb and more found: the other assemblies hold more (collapse)",
    "2 loss": "assessable discordances of 5 kb and more found: the other assemblies hold fewer (surplus copy)",
    "3a": "planted false duplications found, from 5 kb",
    "3b": "planted deletions found as a collapse on the homologue, from 5 kb",
    "3c": "planted deleted or overwritten stretches found as a missing haplotype, from 5 kb",
    "3d": "planted swaps found as a phase switch",
}


def read(path, **kw) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t", **kw)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


def holds(k: int, n: int, k0: int, n0: int) -> tuple[float, str]:
    """The rule of the held-out test: a count holds unless its share is below the predicted one by a
    one-sided Fisher exact test at 5%."""
    if not n or not n0:
        return float("nan"), "no count"
    p = float(fisher_exact([[k, n - k], [k0, n0 - k0]], alternative="less")[1])
    return round(p, 4), "no" if p < 0.05 else "yes"


def interval(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    """Clopper-Pearson interval of a share."""
    if not n:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    return (0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))), (1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k)))


def planted_sums(t: pd.DataFrame) -> dict:
    """The four sums of the held-out test from a table of scripts/eval_planted.py."""
    def s(kinds, signal, lo):
        x = t[t["kind"].isin(kinds) & (t["signal"] == signal) & (t["size"] >= lo)]
        return int(x["found"].sum()), int(x["planted"].sum())
    return {"3a": s(["dup", "extra"], "EXPANSION", 5000), "3b": s(["del"], "COLLAPSE", 5000),
            "3c": s(["del", "swap"], "MISSING_HAPLOTYPE", 5000), "3d": s(["swap"], "PHASE_SWITCH", 0)}


# ---- one sample ---------------------------------------------------------------------------------------

def sample_tables(sample: str, w: Path) -> None:
    out = w / "tables"
    out.mkdir(exist_ok=True)
    runs, counts = [], []
    for run in ("short", "long"):
        d = w / run
        if not (d / "summary.json").is_file():
            continue
        s = json.loads((d / "summary.json").read_text())
        j = json.loads((d / "run.json").read_text())
        row = {"sample": sample, "run": run, "copyproof": s["copyproof"], "engine": j["engine"], "finished": j["finished"],
               "read_sets": ";".join(s["read_sets"]), "sequences": int(sum(g["sequences"] for g in s["groups"])), "bases": s["bases"],
               "depth_per_copy": s["depth_per_copy"], "assessable_fraction": s["assessable_fraction"], "issues": s["issues"],
               "read_kmer_qv": s["kmer_support"].get("qv"), **{f"hapmers_{k}": v for k, v in s["hapmers"].items()}}
        poc = s.get("part_of_cells", {})
        row.update({f"part_of_cells_{k}": v for k, v in poc.items() if not isinstance(v, list)})
        jn = s.get("joins", {})
        row.update({f"joins_{k}": v for k, v in jn.items() if not isinstance(v, dict)})
        for k in ("unsupported_runs", "copy_number_losses"):
            row.update({f"{k}_{kk}": vv for kk, vv in jn.get(k, {}).items()})
        row.update({f"seconds_{k[:-2]}": v for k, v in s["timings"].items()})
        if run == "long":  # places of the long-read audit at which a request had failed and was made again (complete_fetches.py)
            again = read(d / "fetches_asked_again.tsv", dtype=str)
            left = int((again["long_read_kmers"] == "fetch_failed").sum()) if len(again) else 0
            row.update({"places_asked_again": len(again), "places_left_without_an_answer": left})
            before = read(d / "issues.before_asking_again.tsv", dtype={"contig": str})
            if len(before):  # the calls that the asking changed: the list as it first came out against the list from the completed table
                call = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]
                key = lambda t: set(map(tuple, t[call].astype({"score": float}).round({"score": 2}).itertuples(index=False)))  # noqa: E731
                a, b = key(before), key(read(d / "issues.tsv", dtype={"contig": str}))
                row.update({"calls_only_before_asking_again": len(a - b), "calls_only_after_asking_again": len(b - a)})
        runs.append(row)
        iss = read(d / "issues.tsv", dtype={"contig": str})
        if not len(iss):
            continue
        contigs = read(d / "scan.contigs.tsv", dtype={"name": str})
        iss["haplotype"] = iss["contig"].map(dict(zip(contigs["name"], contigs["group"])))
        iss["label"] = iss["label"].fillna("") if "label" in iss.columns else ""
        c = iss.groupby(["class", "role", "confidence", "channel", "haplotype", "label"]).size().reset_index(name="issues")
        c.insert(0, "run", run)
        c.insert(0, "sample", sample)
        counts.append(c)
    runs = pd.DataFrame(runs)
    for c in ("places_asked_again", "places_left_without_an_answer", "calls_only_before_asking_again", "calls_only_after_asking_again"):
        if c in runs.columns:  # whole numbers, also where the scored run has none
            runs[c] = runs[c].astype("Int64")
    runs.to_csv(out / "runs.tsv", sep="\t", index=False)
    (pd.concat(counts, ignore_index=True) if counts else pd.DataFrame()).to_csv(out / "issues_by_class.tsv", sep="\t", index=False)

    # how long each stage took, from the driver's markers
    rows = []
    for f in sorted((w / "done").glob("*")) if (w / "done").is_dir() else []:
        m = json.loads(f.read_text())
        rows.append({"sample": sample, "stage": f.name, **m})
    pd.DataFrame(rows).to_csv(out / "timings.tsv", sep="\t", index=False)

    # the long-read check: answers by class, and the label beside the long reads
    a = w / "adjudication"
    v = read(a / "verdicts.tsv", dtype={"label": str})
    if len(v):
        v["label"] = v["label"].fillna("")
        t = v.groupby(["class", "role", "label", "answer"]).size().reset_index(name="issues")
        t.insert(0, "sample", sample)
        t.to_csv(out / "adjudication.tsv", sep="\t", index=False)
    ev = read(a / "events.tsv", dtype={"not_labelled_because": str})
    if len(ev):
        ev["labelled"] = np.where(ev["labelled_placements"] > 0, "yes", "no")
        ev["not_labelled_because"] = ev["not_labelled_because"].fillna("")
        t = ev.groupby(["in_a_parents_reads", "labelled", "event_group"]).size().reset_index(name="events")
        t.insert(0, "sample", sample)
        t.to_csv(out / "events_by_long_reads.tsv", sep="\t", index=False)
        # the events by what the rule did with them, each beside the long reads: one row per term of the rule
        rows = []
        for (par, lab, why), g in ev.groupby(["in_a_parents_reads", "labelled", "not_labelled_because"]):
            rows.append({"sample": sample, "in_a_parents_reads": par, "labelled": lab, "not_labelled_because": why, "events": len(g),
                         **{grp: int((g["event_group"] == grp).sum()) for grp in GROUPS}})
        pd.DataFrame(rows).to_csv(out / "label_terms.tsv", sep="\t", index=False)
    cn = read(a / "copy_number.tsv")
    ctl = read(a / "controls.tsv")
    if len(ctl):
        info = json.loads((a / "adjudication.json").read_text())
        one = info.get("long_read_count_of_one_copy")
        c = pd.to_numeric(ctl["median_count_in_the_long_reads"], errors="coerce")
        c = c[(ctl["kmers_held_once"] >= 50) & c.notna()] / one if one else pd.Series(dtype=float)
        rows = []
        for name, x in (("one copy fewer than the release holds", 1 - c), ("one copy more than the release holds", c - 1)):
            rows.append({"sample": sample, "windows_taken_as_a_call_of": name, "windows": len(x), SHOWS: int((x >= NEAR).sum()),
                         NOT: int((x <= FAR).sum()), CANNOT: int(((x > FAR) & (x < NEAR)).sum()), "long_read_count_of_one_copy": one})
        pd.DataFrame(rows).to_csv(out / "controls_as_calls.tsv", sep="\t", index=False)
    print(f"{sample}: tables written to {out}; {len(runs)} runs, {len(v)} high-confidence issues with an answer, {len(cn)} asked about copies")


# ---- the pilot ------------------------------------------------------------------------------------------

def pilot(root: Path, out: Path, samples_file: Path, first: int = 0) -> None:
    out.mkdir(parents=True, exist_ok=True)
    samples = pd.read_csv(samples_file, sep="\t")
    if first:
        samples = samples.head(first)
    pred = pd.read_csv(HERE / "predictions.tsv", sep="\t", dtype={"id": str}).set_index("id")
    done = [s for s in samples["sample"] if (root / s / "tables" / "runs.tsv").is_file()]
    drawn = [s for s in done if samples.set_index("sample").at[s, "chosen"] == "drawn"]
    trio = set(samples.loc[samples["both_parents_in_nygc_30x"] == "yes", "sample"])

    def gather(name: str) -> pd.DataFrame:
        parts = [read(root / s / "tables" / name) for s in done]
        parts = [p for p in parts if len(p)]
        return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()

    runs = gather("runs.tsv")
    runs.to_csv(out / "runs.tsv", sep="\t", index=False)
    gather("timings.tsv").to_csv(out / "timings.tsv", sep="\t", index=False)
    st = samples.copy()
    st["run"] = np.where(st["sample"].isin(done), "yes", "no")
    st.to_csv(out / "samples_run.tsv", sep="\t", index=False)

    # 3.1 high-confidence issues per haplotype: every issue of the class on the sequences of one haplotype
    ic = gather("issues_by_class.tsv")
    rows = []
    if len(ic):
        ic["label"] = ic["label"].astype(object).where(ic["label"].notna(), "")
        for s in done:
            for run, classes in (("short", FREQUENT + RARE), ("long", WITH_LONG_READS)):
                x = ic[(ic["sample"] == s) & (ic["run"] == run) & (ic["confidence"] == "high")]
                haps = sorted(h for h in ic.loc[(ic["sample"] == s) & (ic["run"] == run), "haplotype"].dropna().unique() if h != "other")
                for cls in classes + (["MISSING_ALLELE without the labelled", "MISSING_ALLELE labelled part_of_cells"] if run == "short" else []):
                    if cls.startswith("MISSING_ALLELE "):
                        y = x[(x["class"] == "MISSING_ALLELE") & ((x["label"] == "part_of_cells") == cls.endswith("part_of_cells"))]
                    else:
                        y = x[x["class"] == cls]
                    per = [int(y.loc[y["haplotype"] == h, "issues"].sum()) for h in haps]
                    rows.append({"sample": s, "chosen": samples.set_index("sample").at[s, "chosen"], "run": run, "class": cls,
                                 "haplotypes": len(haps), "issues": int(sum(per)), "per_haplotype": round(sum(per) / max(len(haps), 1), 2),
                                 "on_each_haplotype": ";".join(f"{h}={n}" for h, n in zip(haps, per))})
    ph = pd.DataFrame(rows)
    ph.to_csv(out / "per_haplotype.tsv", sep="\t", index=False)
    rng = np.random.default_rng(SEED)
    est, rare = [], []
    for (run, cls), g in ph[ph["sample"].isin(drawn)].groupby(["run", "class"], sort=False) if len(ph) else []:
        v = g["per_haplotype"].values.astype(float)
        boot = rng.choice(v, size=(BOOTSTRAPS, len(v)), replace=True).mean(axis=1)
        enough = len(v) >= MIN_FOR_INTERVAL  # from fewer samples the values are given and no interval
        key = f"per haplotype: {cls}"
        row = {"run": run, "class": cls, "drawn_samples": len(v), "mean_per_haplotype": round(float(v.mean()), 2),
               "interval_95_low": round(float(np.percentile(boot, 2.5)), 2) if enough else "",
               "interval_95_high": round(float(np.percentile(boot, 97.5)), 2) if enough else "",
               "median": float(np.median(v)), "lowest": float(v.min()), "highest": float(v.max()),
               "expected_low": pred.at[key, "predicted_count"] if key in pred.index else "", "expected_high": pred.at[key, "predicted_of"] if key in pred.index else ""}
        if key in pred.index:
            row["median_within_the_expected_range"] = "yes" if float(pred.at[key, "predicted_count"]) <= row["median"] <= float(pred.at[key, "predicted_of"]) else "no"
        est.append(row)
        if cls in RARE + WITH_LONG_READS:
            k = int((g["issues"] > 0).sum())
            rare.append({"run": run, "class": cls, "drawn_samples": len(v), "samples_with_one_or_more": k, "issues": int(g["issues"].sum()),
                         "share_of_samples_with_one_or_more_at_most": round(1.0 if k == len(v) else float(beta.ppf(0.95, k + 1, len(v) - k)), 3)})
    pd.DataFrame(est).to_csv(out / "per_haplotype_estimates.tsv", sep="\t", index=False)
    pd.DataFrame(rare).to_csv(out / "rare_classes.tsv", sep="\t", index=False)

    # 3.2 the seven comparisons, on each named sample and on their sum
    rows, total = [], {}
    for s in [s for s in done if samples.set_index("sample").at[s, "chosen"] == "named"]:
        got = {}
        cs = read(root / s / "short.eval.cn_scores.tsv")
        if len(cs):
            pick = lambda labels, d, size: cs[(cs["labels"] == labels) & (cs["direction"] == d) & (cs["size"] == size)].iloc[0]  # noqa: E731
            r = pick("both", "both directions", "all")
            got["1"] = (int(r["high_confirmed"]), int(r["high"]))
            for d in ("gain", "loss"):
                r = pick("both", d, "5 kb and more")
                got[f"2 {d}"] = (int(r["found"]), int(r["assessable"]))
        ps = read(root / s / "plant" / "run.eval.sensitivity.tsv")
        if len(ps):
            got.update(planted_sums(ps))
            ps.to_csv(out / f"planted_sensitivity_{s}.tsv", sep="\t", index=False)
            if s not in trio:
                got.pop("3d")  # no parents' reads, no phase audit
        if len(cs):
            cs.to_csv(out / f"cn_scores_{s}.tsv", sep="\t", index=False)
        for score, (k, n) in got.items():
            k0, n0 = int(pred.at[score, "predicted_count"]), int(pred.at[score, "predicted_of"])
            p, h = holds(k, n, k0, n0)
            rows.append({"sample": s, "score": score, "what": WHAT[score], "predicted": f"{k0} of {n0}", "found": f"{k} of {n}",
                         "share": round(k / n, 3) if n else "", "p_lower_one_sided": p, "holds": h})
            total[score] = (total.get(score, (0, 0))[0] + k, total.get(score, (0, 0))[1] + n)
    for score, (k, n) in total.items():
        k0, n0 = int(pred.at[score, "predicted_count"]), int(pred.at[score, "predicted_of"])
        p, h = holds(k, n, k0, n0)
        rows.append({"sample": "the named samples together (second reading)", "score": score, "what": WHAT[score], "predicted": f"{k0} of {n0}",
                     "found": f"{k} of {n}", "share": round(k / n, 3) if n else "", "p_lower_one_sided": p, "holds": h})
    pd.DataFrame(rows).to_csv(out / "rung5_verdicts.tsv", sep="\t", index=False)

    # 3.3 the label: of the labelled events that the long reads can sort, those held beside the release's sequence
    ev = gather("events_by_long_reads.tsv")
    rows = []
    if len(ev):
        lab = ev[(ev["labelled"] == "yes") & ev["sample"].isin(trio)]
        for s, g in list(lab.groupby("sample", sort=False)) + [("every sample with parents' reads", lab)]:
            n = int(g.loc[g["event_group"] != TOO_FEW, "events"].sum())
            k = int(g.loc[g["event_group"].isin(BESIDE), "events"].sum())
            lo, hi = interval(k, n)
            row = {"sample": s, "labelled_events": int(g["events"].sum()), "of_them_sorted_by_the_long_reads": n, "held_beside_the_release": k,
                   "share": round(k / n, 4) if n else "", "interval_95_low": round(lo, 4), "interval_95_high": round(hi, 4),
                   **{grp: int(g.loc[g["event_group"] == grp, "events"].sum()) for grp in GROUPS}}
            rows.append(row)
        by = pd.DataFrame(rows)
        by.to_csv(out / "label_by_sample.tsv", sep="\t", index=False)
        allrow = by.iloc[-1]
        k0, n0 = int(pred.at["label", "predicted_count"]), int(pred.at["label", "predicted_of"])
        p, h = holds(int(allrow["held_beside_the_release"]), int(allrow["of_them_sorted_by_the_long_reads"]), k0, n0)
        pd.DataFrame([{"what": pred.at["label", "what"], "predicted": f"{k0} of {n0}",
                       "found": f"{int(allrow['held_beside_the_release'])} of {int(allrow['of_them_sorted_by_the_long_reads'])}",
                       "share": allrow["share"], "p_lower_one_sided": p, "holds": h,
                       "lowest_share_of_a_sample": by.iloc[:-1]["share"].replace("", np.nan).astype(float).min()}]).to_csv(
            out / "label_verdict.tsv", sep="\t", index=False)
        ev.to_csv(out / "events_by_long_reads.tsv", sep="\t", index=False)
    gather("label_terms.tsv").to_csv(out / "label_terms.tsv", sep="\t", index=False)

    # 3.4 the hapmer audit where it is independent: the two Verkko assemblies
    rows = []
    for s in done:
        sm = read(root / s / "verkko.hapmers.summary.tsv")
        sq = read(root / s / "verkko.hapmers.sequences.tsv")
        if not len(sm):
            continue
        n_of = dict(zip(sm["what"], sm["n"]))
        conf, contra = int(n_of.get("... confirmed with 10 sites or more", 0)), int(n_of.get("... contradicted with 10 sites or more", 0))
        haps = sq[sq["group"].isin(["hap1", "hap2"]) & sq["parent_by_hapmers"].isin(["mother", "father"]) & (sq["parent_by_labels"] != "unclear")]
        agree = int((haps["parent_by_hapmers"] == haps["parent_by_labels"]).sum())
        for key, k, n in (("phase switches", conf, conf + contra), ("phase sequences", agree, len(haps))):
            k0, n0 = int(pred.at[key, "predicted_count"]), int(pred.at[key, "predicted_of"])
            p, h = holds(k, n, k0, n0)
            rows.append({"sample": s, "what": pred.at[key, "what"], "predicted": f"{k0} of {n0}", "found": f"{k} of {n}", "p_lower_one_sided": p, "holds": h})
        for what in ("PHASE_SWITCH calls", "PHASE_SWITCH calls with 10 sites or more", "... unclear with 10 sites or more", "... bases",
                     "... confirmed with under 10 sites", "... contradicted with under 10 sites", "MISPLACED_PIECE calls",
                     "bins that follow the other parent by the trio-phased haplotypes", "... of those, flagged by the audit", "bins flagged by the audit",
                     "... of those, following the other parent by the trio-phased haplotypes"):
            rows.append({"sample": s, "what": what, "predicted": "", "found": n_of.get(what, ""), "p_lower_one_sided": "", "holds": "reported without a verdict"})
        sm.to_csv(out / f"verkko_hapmers_summary_{s}.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(out / "phase_audit.tsv", sep="\t", index=False)

    # 4 the long-read check, class by class
    ad = gather("adjudication.tsv")
    rows = []
    if len(ad):
        ad["label"] = ad["label"].astype(object).where(ad["label"].notna(), "")
        for scope, sel in (("the drawn samples", ad["sample"].isin(drawn)), ("every sample", ad["sample"].isin(done))):
            # A missing allele or haplotype is named at two places when two haplotypes could hold it (`locus`, `twin`); the
            # long reads can tell the two apart, so these classes are also counted place by place.
            groups = [((cls, "every role"), g) for cls, g in ad[sel].groupby("class")]
            groups += [(key, g) for key, g in ad[sel & ad["class"].isin(["MISSING_ALLELE", "MISSING_HAPLOTYPE"])].groupby(["class", "role"])]
            for (cls, role), g in sorted(groups, key=lambda x: x[0]):
                n = {a: int(g.loc[g["answer"] == a, "issues"].sum()) for a in (SHOWS, NOT, CANNOT, UNCHECKED)}
                said = n[SHOWS] + n[NOT]
                lo, hi = interval(n[SHOWS], said)
                rows.append({"samples": scope, "class": cls, "role": role, "high_confidence_issues": int(g["issues"].sum()), **n, "answered": said,
                             "share_shown_of_the_answered": round(n[SHOWS] / said, 3) if said else "", "interval_95_low": round(lo, 3),
                             "interval_95_high": round(hi, 3)})
    pd.DataFrame(rows).to_csv(out / "adjudication.tsv", sep="\t", index=False)
    ad.to_csv(out / "adjudication_by_sample.tsv", sep="\t", index=False)
    gather("controls_as_calls.tsv").to_csv(out / "controls_as_calls.tsv", sep="\t", index=False)
    print(f"{len(done)} of {len(samples)} samples have tables ({len(drawn)} drawn); written to {out}")


def main() -> None:
    if len(sys.argv) == 4 and sys.argv[1] == "sample":
        sample_tables(sys.argv[2], Path(sys.argv[3]))
    elif len(sys.argv) in (4, 5, 6) and sys.argv[1] == "pilot":
        pilot(Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]) if len(sys.argv) >= 5 else HERE / "samples.tsv",
              int(sys.argv[5]) if len(sys.argv) == 6 else 0)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
