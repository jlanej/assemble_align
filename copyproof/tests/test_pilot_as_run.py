"""The pilot scan as it is run since 2026-12-21 (experiments/2026-12-07_pilot_scan, PREREGISTRATION.md
section 7): the list with the two chosen samples, their other assemblies as a second judge, the card
of every high-confidence issue, the list of places that a release's own reads do not support, the
sheet of the long reads at a place, and the check of the sequence of mitochondrial length. The
declared files and their tests (test_pilot.py) are not changed."""

import dataclasses
import gzip
import importlib.util
import json
import random
import shutil
import struct
import subprocess
import sys
import textwrap
import types
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
E = REPO / "experiments" / "2026-12-07_pilot_scan"


def load(name: str):
    spec = importlib.util.spec_from_file_location(f"pilot_{name}", E / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_list_as_run_leaves_the_declared_tables_as_they_were():
    declared = pd.read_csv(E / "samples.tsv", sep="\t", dtype=str).fillna("")
    run = pd.read_csv(E / "samples_as_run.tsv", sep="\t", dtype=str).fillna("")
    assert load("as_run").samples_as_run() == run.to_dict("records")  # the committed list is what the script makes
    assert list(run["sample"][:5]) == ["HG00733", "HG02818", "NA19036", "HG01258", "HG02615"]
    assert list(run["chosen"][:5]) == ["named", "named", "named", "chosen", "chosen"] and list(run["order"]) == [str(i) for i in range(1, 23)]
    # the 17 drawn samples follow in the order of the draw, HG01175 and HG01109 first; every declared sample is still there, as declared
    drawn = declared[declared["chosen"] == "drawn"]
    assert list(run["sample"][5:]) == list(drawn["sample"]) and list(run["sample"][5:7]) == ["HG01175", "HG01109"]
    both = run.merge(declared, on="sample", suffixes=("", "_declared"))
    assert len(both) == 20 and all((both[c] == both[c + "_declared"]).all() for c in declared.columns if c not in ("sample", "order"))
    # the two chosen samples are of the 117 eligible ones, were not drawn, and are run as a drawn sample is
    draw = pd.read_csv(E / "draw.tsv", sep="\t", dtype=str).set_index("sample")
    for s in ("HG01258", "HG02615"):
        r = run.set_index("sample").loc[s]
        assert draw.at[s, "drawn"] != "drawn" and r["rank_in_the_draw"] == draw.at[s, "rank"]
        assert (r["both_parents_in_nygc_30x"], r["hgsvc3_assemblies"]) == ("yes", "no")
    # the files: the declared samples' rows are the declared table, row for row
    d = pd.read_csv(E / "downloads.tsv", sep="\t", dtype=str).fillna("")
    a = pd.read_csv(E / "downloads_as_run.tsv", sep="\t", dtype=str).fillna("")
    assert a[~a["sample"].isin(["HG01258", "HG02615"])].reset_index(drop=True).equals(
        d.assign(_o=d["sample"].map({s: i for i, s in enumerate(run["sample"])})).sort_values("_o", kind="stable").drop(columns="_o").reset_index(drop=True))
    new = a[a["sample"].isin(["HG01258", "HG02615"])]
    assert set(new["stage"]) == {"fetch", "long, adjudicate", "published_calls", "judges"}
    crams = new[new["path_under_DATA"].str.endswith(".final.cram")]
    assert len(crams) == 6 and (crams["md5_published"].str.len() == 32).all() and (crams["reads_published"].astype(int) > 0).all()


def test_every_other_assembly_has_its_two_haplotypes_an_address_and_a_size():
    a = pd.read_csv(E / "downloads_as_run.tsv", sep="\t", dtype=str).fillna("")
    j = pd.read_csv(E / "judges.tsv", sep="\t", dtype=str)
    files = a[a["stage"] == "judges"]
    assert list(zip(j["sample"], j["judge"])) == [("HG01258", "hifi_trio"), ("HG01258", "ont_hifiasm"), ("HG01258", "ont_shasta"), ("HG02615", "ont_shasta")]
    assert len(files) == 8 and (files["bytes"].astype(int) > 5e8).all() and files["url"].str.startswith("https://1000g-ont.s3.amazonaws.com/").all()
    for r in j.itertuples(index=False):
        mine = files[files["path_under_DATA"].str.startswith(f"other_assemblies/{r.sample}/{r.judge}/")]
        assert len(mine) == 2 and abs(mine["bytes"].astype(int).sum() / 2**30 - float(r.gib)) < 0.01
    assert round(files["bytes"].astype(int).sum() / 2**30, 1) == 18.3
    # the driver fetches none of them: its stages take the rows of their own name
    assert not (files["stage"] == "fetch").any()


def test_the_driver_takes_a_chosen_sample_as_it_takes_a_drawn_one(tmp_path):
    out = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--samples",
                          str(E / "samples_as_run.tsv"), "--downloads", str(E / "downloads_as_run.tsv"), "--first", "5"], capture_output=True, text=True, check=True).stdout
    assert not (tmp_path / "no_such_data").exists()
    started = [tuple(line.split("] ")[1].split(" starts")[0].split(": ")) for line in out.splitlines() if " starts (" in line]
    of = lambda s: [stage for sample, stage in started if sample == s and stage != "clean"]  # noqa: E731
    drawn = ["fetch", "check", "count", "short", "long", "adjudicate", "review", "tables"]
    assert of("HG01258") == drawn and of("HG02615") == drawn
    assert of("HG00733") == ["fetch", "check", "count", "labels", "short", "score", "long", "score_long", "adjudicate", "review", "plant", "verkko", "tables"]
    assert [s for s, stage in started if stage == "clean"] == ["HG00733", "HG02818", "NA19036", "HG01258"]  # each when the next has finished
    assert "other_assemblies" not in out and "HG01175" not in out
    # with the declared list the first three samples get the same commands
    declared = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--first", "3"],
                              capture_output=True, text=True, check=True).stdout
    as_run = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--samples",
                             str(E / "samples_as_run.tsv"), "--downloads", str(E / "downloads_as_run.tsv"), "--first", "3"], capture_output=True, text=True, check=True).stdout
    commands = lambda text: [line.split("$ ", 1)[1] for line in text.splitlines() if "$ " in line]  # noqa: E731
    assert commands(declared) == commands(as_run) and len(commands(declared)) > 30


def test_the_second_judge_scores_every_pair_and_one_judge_alone(tmp_path):
    def dry(sample):
        text = subprocess.run([sys.executable, str(E / "second_judge.py"), str(tmp_path / "no_such_data"), sample, "--dry-run"], capture_output=True, text=True,
                              check=True).stdout
        return [line.split("$ ", 1)[1].split() for line in text.splitlines() if "$ " in line]
    cmds = dry("HG01258")
    assert not (tmp_path / "no_such_data").exists()
    counts = [c for c in cmds if c[1:3] == ["count", "--exact"]]
    assert len(counts) == 3 and all(c[3] == "true" and len([x for x in c if "/other_assemblies/HG01258/" in x]) == 2 for c in counts)
    scan = next(c for c in cmds if c[1] == "scan")
    assert [x.split("=")[0] for x in scan if x.startswith(("pat=", "mat="))] == ["pat", "mat"]
    assert [scan[i + 1].split("=")[0] for i, x in enumerate(scan) if x == "--reads"] == ["sample", "hifi_trio", "ont_hifiasm", "ont_shasta"]
    scores = [c for c in cmds if c[1].endswith(("eval_assemblies.py", "eval_assemblies_all_channels.py"))]
    pairs = [tuple(c[c.index("--refs") + 1:c.index("--refs") + 3]) for c in scores]
    assert len(scores) == 9 and sorted(set(pairs)) == [("hifi_trio", "ont_hifiasm"), ("hifi_trio", "ont_shasta"), ("ont_hifiasm", "ont_shasta")]
    assert all(c[c.index("--scan") + 1].endswith("/HG01258/judges/scan") for c in scores)  # the labels come from the second scan
    # the frozen scorer, on the scored run and on the run with long reads, and for that run also with every channel counted
    assert sorted(Path(c[1]).name + " " + Path(c[c.index("--run") + 1]).name for c in scores[:3]) == [
        "eval_assemblies.py long", "eval_assemblies.py short", "eval_assemblies_all_channels.py long"]
    one = dry("HG02615")
    refs = {tuple(c[c.index("--refs") + 1:c.index("--refs") + 3]) for c in one if "--refs" in c}
    assert refs == {("ont_shasta", "ont_shasta")} and len([c for c in one if c[1:3] == ["count", "--exact"]]) == 1
    # a sample without another assembly is refused
    r = subprocess.run([sys.executable, str(E / "second_judge.py"), str(tmp_path / "no_such_data"), "HG01175", "--dry-run"], capture_output=True, text=True)
    assert r.returncode != 0 and "no other assembly" in r.stderr + r.stdout


def test_a_card_is_drawn_for_every_high_confidence_issue_of_both_runs(tmp_path):
    C = load("cards_for_every_issue")
    cols = ["id", "contig", "start", "end", "class", "confidence"]
    short = pd.DataFrame([["cp1", "c1", 10, 20, "BASE_ERROR", "high"], ["cp2", "c1", 100, 400, "EXPANSION", "high"], ["cp3", "c1", 500, 600, "COLLAPSE", "low"]], columns=cols)
    # the run with long reads numbers its issues anew: the base error again, the surplus copy lowered, a wrong base and a join of its own
    long_ = pd.DataFrame([["cp1", "c1", 10, 20, "BASE_ERROR", "high"], ["cp2", "c1", 100, 400, "EXPANSION", "low"], ["cp3", "c1", 700, 760, "BASE_ERROR", "high"],
                          ["cp4", "c2", 5, 105, "FALSE_JOIN", "high"], ["cp5", "c2", 900, 1000, "UNSUPPORTED_JOIN", "low"]], columns=cols)
    for run, t in (("short", short), ("long", long_)):
        (tmp_path / run).mkdir()
        t.to_csv(tmp_path / run / "issues.tsv", sep="\t", index=False)
    assert C.chosen(tmp_path) == {"short": ["cp1", "cp2"], "long": ["cp3", "cp4"]}
    # without the run's track no card can be drawn, and the script says so instead of failing inside the package
    r = subprocess.run([sys.executable, str(E / "cards_for_every_issue.py"), str(tmp_path)], capture_output=True, text=True)
    assert r.returncode == 2 and "track of the run is gone" in r.stdout and not (tmp_path / "cards").exists()


def _sample(tmp_path, own_places: bool = True) -> Path:
    """A made-up sample as a cleaned one is kept: the two issue lists and the tables of the long-read check. Without
    `own_places` the run with long reads holds nothing but the scored run's issues."""
    cols = ["id", "contig", "start", "end", "class", "role", "confidence", "score", "channel", "summary", "evidence", "label"]
    more, fewer = "one more copy than the reads support", "reads hold more copies of this sequence than the release"
    short = [["cp1", "S#1#a", 100, 105, "MISSING_ALLELE", "locus", "high", 9.0, "S2", "reads carry an allele here", "reads=12", ""],
             ["cp2", "S#2#b", 200, 205, "MISSING_ALLELE", "twin", "high", 9.0, "S2", "reads carry an allele here", "reads=12", ""],
             ["cp3", "S#1#a", 900, 904, "MISSING_ALLELE", "locus", "high", 8.0, "S2", "reads carry an allele here", "reads=9", "part_of_cells"],
             ["cp4", "S#2#b", 950, 954, "MISSING_ALLELE", "twin", "high", 8.0, "S2", "reads carry an allele here", "reads=9", "part_of_cells"],
             ["cp5", "S#1#a", 3000, 3050, "BASE_ERROR", "locus", "high", 7.0, "S1", "assembly k-mers without read support", "kmers=8", ""],
             ["cp6", "S#1#a", 50000, 70000, "EXPANSION", "locus", "high", 30.0, "S1", more, "delta=-1", ""],
             ["cp7", "S#1#a", 80000, 81000, "COLLAPSE", "locus", "low", 3.0, "S1", fewer, "delta=1", ""],
             # the mitochondrial sequence, and a copy of it in the nuclear sequence: one event, by the copies each row names
             ["cp8", "S#2#m", 0, 16569, "COLLAPSE", "locus", "high", 99.0, "S1", fewer, "delta=100;other_copies=S#1#a:700000-705000:900", ""],
             ["cp17", "S#1#a", 700000, 705000, "COLLAPSE", "unresolved", "high", 9.0, "S1", fewer, "delta=3;other_copies=S#2#m:3000-8000:900", ""],
             # a whole small sequence that is a copy too many, and the copy that the reads do hold: one event, listed at its locus
             ["cp9", "S#1#s", 0, 52000, "EXPANSION", "locus", "high", 20.0, "S1", more, "delta=-1;other_copies=S#2#b:400000-452000:9000", ""],
             ["cp14", "S#2#b", 400000, 452000, "EXPANSION", "partner", "high", 25.0, "S1", more, "delta=-1;other_copies=S#1#s:0-52000:9000", ""],
             # an event of which no row is a locus: listed once, at the row that the run could not resolve
             ["cp15", "S#1#a", 600000, 620000, "EXPANSION", "partner", "high", 22.0, "S1", more, "delta=-1;other_copies=S#2#b:600000-620000:800", ""],
             ["cp16", "S#2#b", 600000, 620000, "EXPANSION", "unresolved", "high", 12.0, "S1", more, "delta=-1;other_copies=S#1#a:600000-620000:800", ""],
             ["cp10", "S#1#a", 4000, 4050, "BASE_ERROR", "locus", "high", 7.0, "S1", "assembly k-mers without read support", "kmers=9", ""],
             # a missing haplotype at its locus and at a twin, and the twin of another, whose locus the long reads do not show
             ["cp11", "S#1#a", 200000, 210000, "MISSING_HAPLOTYPE", "locus", "high", 5.0, "S2", "a run of alleles", "alleles=5", ""],
             ["cp12", "S#2#b", 200100, 210100, "MISSING_HAPLOTYPE", "twin", "high", 5.0, "S2", "a run of alleles", "alleles=5;twin_of=S#1#a:200000", ""],
             ["cp13", "S#2#b", 300000, 305000, "MISSING_HAPLOTYPE", "twin", "high", 4.0, "S2", "a run of alleles", "alleles=4;twin_of=S#1#a:300500", ""]]
    # the run with long reads holds the scored run's wrong bases as they are (S1), and what its own audit finds (S1+S4)
    long_ = [["cp1", "S#1#a", 3000, 3050, "BASE_ERROR", "locus", "high", 7.0, "S1", "assembly k-mers without read support", "kmers=8", ""],
             ["cp7", "S#1#a", 4000, 4050, "BASE_ERROR", "locus", "high", 7.0, "S1", "assembly k-mers without read support", "kmers=9", ""]]
    if own_places:
        audit, cut = "k-mers in no short read and in no long read", "no long read runs through"
        long_ += [["cp2", "S#1#a", 6000, 6080, "BASE_ERROR", "locus", "high", 6.0, "S1+S4", audit, "unread_kmers=9;in_long_reads=0", ""],
                  ["cp3", "S#2#b", 7000, 7100, "FALSE_JOIN", "locus", "high", 6.0, "S1+S4", cut, "spanning_long_reads=0", ""],
                  ["cp4", "S#2#b", 9000, 10100, "UNSUPPORTED_JOIN", "locus", "low", 2.0, "S4", "no long read links the two sides", "linking_reads=0", ""],
                  # the audit says the scored run's two wrong bases again, from the same start and 30 bases longer
                  ["cp5", "S#1#a", 3000, 3080, "BASE_ERROR", "locus", "high", 6.0, "S1+S4", audit, "unread_kmers=8;in_long_reads=0", ""],
                  ["cp6", "S#1#a", 4000, 4080, "BASE_ERROR", "locus", "high", 6.0, "S1+S4", audit, "unread_kmers=9;in_long_reads=0", ""],
                  # and a wrong base of its own that overlaps another of its own
                  ["cp8", "S#1#a", 6050, 6130, "BASE_ERROR", "locus", "high", 6.0, "S1+S4", audit, "unread_kmers=7;in_long_reads=0", ""],
                  # false joins where the audit cannot tell one: 200 bases from the end of a sequence, past the end of one, beside a run of N
                  ["cp9", "S#2#b", 4999700, 4999800, "FALSE_JOIN", "locus", "high", 6.0, "S1+S4", cut, "spanning_long_reads=0", ""],
                  ["cp10", "S#1#s", 52400, 52460, "FALSE_JOIN", "locus", "high", 6.0, "S1+S4", cut, "spanning_long_reads=0", ""],
                  ["cp11", "S#2#b", 9650, 9700, "FALSE_JOIN", "locus", "high", 6.0, "S1+S4", cut, "spanning_long_reads=0", ""],
                  # a join across a run of N that no long read spans, at high confidence
                  ["cp12", "S#1#a", 1000000, 1001100, "UNSUPPORTED_JOIN", "locus", "high", 6.0, "S4", "no long read links the two sides of this 100-N join", "linking_reads=0", ""]]
    for run, rows in (("short", short), ("long", long_)):
        (tmp_path / run).mkdir()
        pd.DataFrame(rows, columns=cols).to_csv(tmp_path / run / "issues.tsv", sep="\t", index=False)
    # the sequences of the release: two long ones, a small one, and one of the length of the mitochondrial genome; its runs of N
    pd.DataFrame([[0, "S#1#a", "pat", 5_000_000], [1, "S#2#b", "mat", 5_000_000], [2, "S#1#s", "pat", 52_443], [3, "S#2#m", "mat", 16_569]],
                 columns=["idx", "name", "group", "length"]).to_csv(tmp_path / "short" / "scan.contigs.tsv", sep="\t", index=False)
    (tmp_path / "short" / "scan.gaps.bed").write_text("S#2#b\t9500\t9600\nS#1#a\t1000500\t1000600\n")
    # HPRC's annotation of the release, as it is published: satellites with a track line, segmental duplications with a header
    (tmp_path / "annot").mkdir()
    (tmp_path / "annot" / "S_pat_hprc_r2.cenSat.bed").write_text(
        'track name="S_pat" visibility=2\nS#1#a\t2990\t3100\tHSat1A\t0\t.\nS#1#a\t5990\t6200\trDNA\t0\t.\nS#1#a\t3990\t4100\tct\t0\t.\n'
        "S#2#b\t9500\t9600\tGAP\t0\t.\nS#2#b\t150\t260\thor(S1C1/5/19H1L,with a comma)\t0\t.\n")
    (tmp_path / "annot" / "S_mat_hprc_r2.segdups_eichler.bed").write_text("#chr1\tstart1\tend1\tname\nS#2#b\t6990\t7200\tS#1#a:1-200\n")
    shows, no = "the long reads show it", "the long reads do not show it"
    verdicts = [["cp1", "S#1#a", 100, 105, "MISSING_ALLELE", "locus", "", shows, "nearly all do"], ["cp2", "S#2#b", 200, 205, "MISSING_ALLELE", "twin", "", shows, "nearly all do"],
                ["cp3", "S#1#a", 900, 904, "MISSING_ALLELE", "locus", "part_of_cells", shows, "about half do"],
                ["cp4", "S#2#b", 950, 954, "MISSING_ALLELE", "twin", "part_of_cells", shows, "about half do"],
                ["cp5", "S#1#a", 3000, 3050, "BASE_ERROR", "locus", "", shows, "at the allele beside it: nearly all do"],
                ["cp6", "S#1#a", 50000, 70000, "EXPANSION", "locus", "", no, "3.0 copies in the long reads; the release holds 3, the call says 2"],
                ["cp8", "S#2#m", 0, 16569, "COLLAPSE", "locus", "", shows, "101 copies in the long reads; the release holds 1, the call says 101"],
                ["cp17", "S#1#a", 700000, 705000, "COLLAPSE", "unresolved", "", shows, "4 copies in the long reads; the release holds 1, the call says 4"],
                ["cp9", "S#1#s", 0, 52000, "EXPANSION", "locus", "", shows, "1.1 copies in the long reads; the release holds 2, the call says 1"],
                ["cp14", "S#2#b", 400000, 452000, "EXPANSION", "partner", "", shows, "1.1 copies in the long reads; the release holds 2, the call says 1"],
                ["cp15", "S#1#a", 600000, 620000, "EXPANSION", "partner", "", shows, "2.0 copies in the long reads; the release holds 3, the call says 2"],
                ["cp16", "S#2#b", 600000, 620000, "EXPANSION", "unresolved", "", shows, "2.0 copies in the long reads; the release holds 3, the call says 2"],
                ["cp10", "S#1#a", 4000, 4050, "BASE_ERROR", "locus", "", no, "at the allele beside it: about half do"],
                ["cp11", "S#1#a", 200000, 210000, "MISSING_HAPLOTYPE", "locus", "", shows, "4 of its 5 alleles are shown"],
                ["cp12", "S#2#b", 200100, 210100, "MISSING_HAPLOTYPE", "twin", "", shows, "4 of its 5 alleles are shown"],
                ["cp13", "S#2#b", 300000, 305000, "MISSING_HAPLOTYPE", "twin", "", shows, "3 of its 4 alleles are shown"]]
    (tmp_path / "adjudication").mkdir()
    pd.DataFrame(verdicts, columns=["id", "sequence", "start", "end", "class", "role", "label", "answer", "what_the_long_reads_hold"]).to_csv(
        tmp_path / "adjudication" / "verdicts.tsv", sep="\t", index=False)
    # the allele of cp1 and cp2 is one event: at its locus no long read holds it, at its twin nearly all do. A placement
    # that made no issue has no id, and one of another kind is none of the list's
    places = [["S#1#a", 100, 105, "MISSING_ALLELE", 7, 20, 0, 20, "no long read holds the allele", "cp1"], ["S#2#b", 200, 205, "MISSING_ALLELE", 7, 22, 21, 1, "nearly all do", "cp2"],
              ["S#1#a", 900, 904, "MISSING_ALLELE", 8, 18, 8, 10, "about half do", "cp3"], ["S#2#b", 950, 954, "MISSING_ALLELE", 8, 19, 0, 19, "no long read holds the allele", "cp4"],
              ["S#1#a", 5000, 5003, "MISSING_ALLELE", 9, 20, 0, 20, "no long read holds the allele", None], ["S#1#a", 5000, 5003, "MISSING_SEQUENCE", 10, 0, 0, 0, "", None]]
    pd.DataFrame(places, columns=["sequence", "start", "end", "kind", "event", "long_reads_covering", "long_reads_hold_the_allele", "long_reads_hold_the_release",
                                  "long_read_group", "id"]).to_csv(tmp_path / "adjudication" / "placements.tsv", sep="\t", index=False)
    return tmp_path


def test_the_list_names_every_finding_once_and_where_its_own_reads_point(tmp_path):
    L = load("the_list")
    (tmp_path / "S").mkdir()
    w = _sample(tmp_path / "S")
    # what the parents' reads and two other assemblies hold at three of the wrong bases, as parents_as_a_witness.py writes it
    pd.DataFrame([["S", "run0", "S#1#a", 3000, 3080, 10, 0, 0, 0, "0.00", "do not hold them", "not_carried", 12, 0, 1],
                  ["S", "run1", "S#1#a", 6000, 6080, 10, 9, 2, 9, "0.90", "hold them", "not_carried", 9, 10, 9],
                  ["S", "run2", "S#1#a", 4000, 4080, 8, 3, 0, 3, "0.38", "hold some", "not_carried", 7, 8, 0]],
                 columns=["sample", "name", "contig", "start", "end", "unread_kmers", "in_the_mothers_reads", "in_the_fathers_reads", "in_a_parents_reads",
                          "share_in_a_parents_reads", "the_parents_reads", "what_the_long_reads_said", "long_reads_over_the_place", "held_by_verkko",
                          "held_by_hifiasm"]).to_csv(w / "witness.tsv", sep="\t", index=False)
    t = L.the_list("S", w, w / "annot", witness=w / "witness.tsv")
    listed = t[(t["a_change_in_part_of_the_cells"] == "no") & (t["listed"] == "yes")]
    cells = t[(t["a_change_in_part_of_the_cells"] == "yes") & (t["listed"] == "yes")]
    out = t[t["listed"] != "yes"]
    assert sorted(zip(out["contig"], out["start"], out["run"], out["listed"])) == [
        ("S#1#a", 100, "short", "no: at this place no long read holds the allele"),
        ("S#1#a", 3000, "long", "no: the scored run has this place, and it is listed there"),
        ("S#1#a", 600000, "short", "no: a row of an event that is listed at another of its rows"),
        ("S#1#a", 700000, "short", "no: a nuclear copy of the mitochondrial sequence, whose k-mers the many reads of that sequence hold as well"),
        ("S#1#a", 1000000, "long", "no: a join across a run of N that no HiFi read spans; HiFi reads alone do not say that it is wrong"),
        ("S#2#b", 950, "short", "no: at this place no long read holds the allele"),
        ("S#2#b", 400000, "short", "no: a row of an event that is listed at another of its rows"),
        ("S#2#m", 0, "short", "no: on a sequence of mitochondrial length, of which a cell holds many copies")]
    # the allele is listed at its twin, where nearly all long reads hold it, and not at its locus, where the reads agree with the release
    alleles = listed[listed["class"] == "MISSING_ALLELE"]
    assert list(zip(alleles["contig"], alleles["start"], alleles["role"])) == [("S#2#b", 200, "twin")]
    assert alleles["the_long_reads_here"].iloc[0] == "nearly all do: of 22 long reads over the place, 21 hold the allele and 1 the release's sequence"
    assert alleles["what_the_long_reads_hold"].iloc[0] == "the allele as a whole: nearly all do" and (alleles["allele"].iloc[0], alleles["event"].iloc[0]) == ("7", "allele 7")
    # an allele that part of the cells carry is written beside the list, at the place where long reads hold it
    assert list(zip(cells["contig"], cells["start"])) == [("S#1#a", 900)]
    # every finding once: what the long reads show of the scored run, and what only the run with long reads has. The wrong
    # base at 3000 is the scored run's and is listed as that; the one at 4000, which the check does not show, as the audit's
    assert sorted(zip(listed["found_by"].str.split(",").str[0], listed["class"], listed["contig"], listed["start"])) == [
        ("short and long reads together", "BASE_ERROR", "S#1#a", 4000), ("short and long reads together", "BASE_ERROR", "S#1#a", 6000),
        ("short and long reads together", "BASE_ERROR", "S#1#a", 6050), ("short and long reads together", "FALSE_JOIN", "S#1#s", 52400),
        ("short and long reads together", "FALSE_JOIN", "S#2#b", 7000), ("short and long reads together", "FALSE_JOIN", "S#2#b", 9650),
        ("short and long reads together", "FALSE_JOIN", "S#2#b", 4999700),
        ("short reads", "BASE_ERROR", "S#1#a", 3000), ("short reads", "EXPANSION", "S#1#s", 0), ("short reads", "EXPANSION", "S#2#b", 600000),
        ("short reads", "MISSING_ALLELE", "S#2#b", 200), ("short reads", "MISSING_HAPLOTYPE", "S#1#a", 200000),
        ("short reads", "MISSING_HAPLOTYPE", "S#2#b", 200100), ("short reads", "MISSING_HAPLOTYPE", "S#2#b", 300000)]
    of_long = t[t["run"] == "long"]
    assert {s: i for s, i in zip(of_long["start"], of_long["scored_run_issue_there"]) if i} == {3000: "cp5", 4000: "cp10"}
    assert set(t.loc[t["run"] == "short", "scored_run_issue_there"]) == {""}
    assert set(listed["haplotype"]) == {"1", "2"} and (listed["in_plain_words"] != "").all()
    # a copy too many is listed at the copy whose own k-mers lack reads, with the copy that the reads hold named beside it;
    # where the run names no such copy, once, and the words say that it is this copy or another
    by_id = t[t["run"] == "short"].set_index("id")
    assert by_id.at["cp9", "in_plain_words"] == "a copy more in the release than its reads hold: this copy, by its own k-mers"
    assert by_id.at["cp9", "other_copies_named"] == "S#2#b:400001-452000" and by_id.at["cp9", "other_rows_of_the_event"] == "cp14 (partner, high) S#2#b:400001-452000"
    assert by_id.at["cp9", "event"] == by_id.at["cp14", "event"] != by_id.at["cp16", "event"] == by_id.at["cp15", "event"]
    assert by_id.at["cp16", "in_plain_words"] == "a copy more in the release than its reads hold: this copy or another of those named"
    assert L.copy_events(pd.read_csv(w / "short" / "issues.tsv", sep="\t").fillna(""))["cp6"] not in (by_id.at["cp9", "event"], by_id.at["cp16", "event"])
    # a false join near the end of a sequence or a run of N is said in other words, and a place ends where its sequence does
    joins = listed[listed["class"] == "FALSE_JOIN"].set_index("start")
    assert joins.at[7000, "in_plain_words"] == "a join in the release that its reads do not make"
    assert {joins.at[s, "in_plain_words"] for s in (52400, 9650, 4999700)} == {L.AT_AN_END}
    assert (joins.at[52400, "end"], joins.at[52400, "bases"], joins.at[52400, "bases_to_the_end_of_its_sequence"], joins.at[4999700, "bases_to_the_end_of_its_sequence"]) == (52443, 43, 0, 200)
    # where a place lies: by HPRC's annotation, by the size of its sequence, and in groups of places under 10 kb apart
    where = {(r["contig"], r["start"]): r["where"] for r in listed.to_dict("records")}
    assert (where[("S#1#a", 3000)], where[("S#1#a", 6000)], where[("S#1#a", 6050)], where[("S#1#a", 4000)]) == (
        "satellite: HSat1A", "rDNA", "rDNA", "between the satellites of a centromere")
    assert (where[("S#2#b", 7000)], where[("S#2#b", 200)], where[("S#2#b", 9650)], where[("S#1#s", 0)]) == ("segmental duplication", "satellite: hor", "none of these", "none of these")
    assert set(L.the_list("S", w)["where"]) == {"not looked at"}
    # telomere repeats, which the annotation does not name, are named from the release's own sequence where the run cut the place out:
    # at a place for which the annotation names nothing, or was not given; where it names something, that stays
    assert L.telomere_share("TTAGGG" * 10) == 1.0 and L.telomere_share("ccctaa" * 5 + "ACGT" * 15) == 1 / 3 and L.telomere_share("") == 0.0
    assert L.stretches_asked(w, "long") == {}
    (w / "long" / "joins").mkdir()
    (w / "long" / "joins" / "points.regions.bed").write_text("S#2#b\t9650\t9731\trun0\nS#1#a\t6000\t6111\trun1\nS#1#a\t6050\t6161\trun2\nS#2#b\t7000\t7131\tcn0\n")
    (w / "long" / "joins" / "points.regions.fa").write_text(">run0\n" + "TTAGGG" * 13 + "\n>run1\n" + "CCCTAA" * 18 + "\n>run2\n" + "ACGT" * 27 + "\n>cn0\n" + "ACGGT" * 26 + "\n")
    assert L.stretches_asked(w, "long")[("S#2#b", 9650)] == "TTAGGG" * 13 and len(L.stretches_asked(w, "long")) == 4
    named = {(r["contig"], r["start"]): r["where"] for r in L.the_list("S", w, w / "annot", witness=w / "witness.tsv").to_dict("records")}
    assert (named[("S#2#b", 9650)], named[("S#1#a", 6000)], named[("S#1#a", 6050)], named[("S#2#b", 7000)]) == (L.TELOMERE_REPEATS, "rDNA", "rDNA", "segmental duplication")
    assert {k: v for k, v in named.items() if v != where.get(k, v)} == {("S#2#b", 9650): L.TELOMERE_REPEATS}  # nothing else of the list changes
    bare = L.the_list("S", w)
    assert set(bare["where"]) == {"not looked at", L.TELOMERE_REPEATS} and set(zip(bare.loc[bare["where"] == L.TELOMERE_REPEATS, "contig"],
                                                                                 bare.loc[bare["where"] == L.TELOMERE_REPEATS, "start"])) == {("S#2#b", 9650), ("S#1#a", 6000)}
    for f in (w / "long" / "joins").iterdir():
        f.unlink()
    (w / "long" / "joins").rmdir()
    # what the parents' reads and the other assemblies hold at a wrong base: said, counted, and no reason to list or not to
    says = {(r["run"], r["start"]): (r["the_parents_reads_there"], r["the_other_assemblies_there"]) for r in t[t["class"] == "BASE_ERROR"].to_dict("records")}
    assert says[("short", 3000)] == ("the parents' reads do not hold them: of 10 k-mers of the release that no short read of the sample holds, the mother's reads hold 0 "
                                     "and the father's 0", "the other assemblies do not hold them: of 10 k-mers, verkko holds 0, hifiasm holds 1")
    assert says[("long", 6000)][0].startswith("the parents' reads hold them: of 10 k-mers") and says[("long", 6000)][1].startswith("the other assemblies hold them:")
    assert says[("long", 4000)][1] == "the other assemblies hold some, or one does and one does not: of 8 k-mers, verkko holds 8, hifiasm holds 0"
    assert says[("long", 6050)] == ("", "") and set(t.loc[t["class"] == "MISSING_ALLELE", "the_parents_reads_there"]) == {""}
    assert set(L.the_list("S", w).loc[lambda d: d["class"] == "BASE_ERROR", "the_parents_reads_there"]) == {"not looked at"}
    small = t[(t["contig"] == "S#1#s") & (t["start"] == 0)].iloc[0]
    assert (small["bases_of_its_sequence"], small["size_of_its_sequence"], small["the_whole_of_its_sequence"], small["listed"]) == (52_443, "under 1 Mb", "yes", "yes")
    assert set(t.loc[t["contig"] == "S#1#a", "the_whole_of_its_sequence"]) == {""} and set(t.loc[t["contig"] == "S#1#a", "size_of_its_sequence"]) == {"1 Mb to 10 Mb"}
    group = {(r["contig"], r["start"]): r["group"] for r in listed.to_dict("records")}
    assert len({group[("S#1#a", s)] for s in (3000, 4000, 6000, 6050)}) == 1 and group[("S#1#a", 200000)] != group[("S#1#a", 3000)]
    assert listed["group"].nunique() == 8 and set(out["group"]) == {""}
    # the counts: places, findings, stretches and groups, and HPRC's calls only when they were looked at
    for tool in ("flagger", "nucflag"):
        t[f"hprc_{tool}_calls_there"] = "not looked at"
    t["card"] = ""
    c = L.counts(t).set_index(["found_by", "class", "in_plain_words"]).sort_index()
    one = lambda found_by, cls: c.loc[(found_by, cls)].iloc[0]  # noqa: E731  (the one row of a kind)
    assert one(L.BY_SHORT, "MISSING_ALLELE")["places"] == 1 and one(L.BY_SHORT, "MISSING_ALLELE")["places_where_nearly_all_long_reads_hold_the_allele"] == 1
    assert one(L.BY_SHORT, "MISSING_ALLELE")["places_where_about_half_long_reads_hold_the_allele"] == 0 and "places_where_a_minority_long_reads_hold_the_allele" in c.columns
    assert one("beside the list", "MISSING_ALLELE")["events"] == 1 and "at_a_flagger_call" not in c.columns
    not_listed = c.loc["not listed"].reset_index()
    assert sorted(zip(not_listed["class"], not_listed["in_plain_words"], not_listed["places"])) == [
        ("BASE_ERROR", "the scored run has this place, and it is listed there", 1),
        ("COLLAPSE", "a nuclear copy of the mitochondrial sequence, whose k-mers the many reads of that sequence hold as well", 1),
        ("COLLAPSE", "on a sequence of mitochondrial length, of which a cell holds many copies", 1),
        ("EXPANSION", "a row of an event that is listed at another of its rows", 2),
        ("MISSING_ALLELE", "the allele is shown, but at this place no long read holds the allele", 1),
        ("UNSUPPORTED_JOIN", "a join across a run of N that no HiFi read spans; HiFi reads alone do not say that it is wrong", 1)]
    assert one("not listed, an allele that part of the cells carry", "MISSING_ALLELE")["places"] == 1
    # a missing haplotype at its locus and at a twin is one, and the twin of another is one more
    assert (one(L.BY_SHORT, "MISSING_HAPLOTYPE")["places"], one(L.BY_SHORT, "MISSING_HAPLOTYPE")["events"]) == (3, 2)
    # two wrong bases of the audit that overlap are two places at one stretch; the false joins are counted by their words
    assert (one(L.BY_BOTH, "BASE_ERROR")["places"], one(L.BY_BOTH, "BASE_ERROR")["stretches"], one(L.BY_BOTH, "BASE_ERROR")["groups"]) == (3, 2, 1)
    both = one(L.BY_BOTH, "BASE_ERROR")
    assert (both["places_where_the_parents_reads_hold_them"], both["places_where_the_parents_reads_hold_some"], both["places_where_the_parents_reads_do_not_hold_them"]) == (1, 1, 0)
    assert (both["places_where_the_other_assemblies_hold_them"], both["places_where_the_other_assemblies_do_not_hold_them"]) == (1, 0)
    assert one(L.BY_SHORT, "BASE_ERROR")["places_where_the_other_assemblies_do_not_hold_them"] == 1
    assert (c.at[(L.BY_BOTH, "FALSE_JOIN", L.AT_AN_END), "places"], c.at[(L.BY_BOTH, "FALSE_JOIN", L.PLAIN["FALSE_JOIN"]), "places"]) == (3, 1)
    assert c.loc[(L.BY_SHORT, "EXPANSION")]["places"].sum() == 2 and c.loc[(L.BY_SHORT, "EXPANSION")]["the_whole_of_their_sequence"].sum() == 1
    whole = c.loc[(L.IN_ALL, "")].iloc[0]
    assert (whole["places"], whole["events"], whole["stretches"], whole["groups"], whole["bases"]) == (14, 13, 13, 8, 97558)
    by_where = L.where_counts(t).set_index(["found_by", "class", "where", "size_of_its_sequence"])
    assert (by_where.at[(L.BY_BOTH, "BASE_ERROR", "rDNA", "1 Mb to 10 Mb"), "places"], by_where.at[(L.BY_BOTH, "BASE_ERROR", "rDNA", "1 Mb to 10 Mb"), "groups"]) == (2, 1)
    assert by_where.at[(L.BY_BOTH, "FALSE_JOIN", "none of these", "under 1 Mb"), "within_10_kb_of_the_end_of_their_sequence"] == 1 and by_where["places"].sum() == 14
    calls = {"S#1#a": pd.DataFrame([["S#1#a", 3040, 3200, "Err"], ["S#1#a", 5000, 5900, "Dup"], ["S#1#a", 6079, 6090, "NNN"]], columns=["contig", "start", "end", "label"])}
    calls = {k: v[v["label"] != "NNN"] for k, v in calls.items()}
    assert L.labels_at(calls, "S#1#a", 3000, 3050) == "Err" and L.labels_at(calls, "S#1#a", 6000, 6080) == "" and L.labels_at(calls, "S#2#b", 1, 9) == ""
    # a run with long reads that has no join and no wrong base of its own gives a list without such rows
    (tmp_path / "T").mkdir()
    bare = L.the_list("T", _sample(tmp_path / "T", own_places=False))
    assert set(bare["run"]) == {"short"} and len(bare) == len(t[t["run"] == "short"])
    C = load("cards_for_every_issue")
    assert C.chosen(tmp_path / "T")["long"] == [] and len(C.chosen(tmp_path / "S")["long"]) == 9


def test_a_sheet_compares_the_reads_where_they_differ(tmp_path):
    S = load("evidence_sheet")
    ref = "ACGTTGCAAGCTTAGGCATCGATCGGATCCATGCAAGTCA"  # 40 bases from position 1000
    a = 1000
    sam = lambda name, flag, pos, cigar, seq: [name, str(flag), "c", str(pos + 1), "30", cigar, "*", "0", "0", seq, "*"]  # noqa: E731
    same = S.read_row(sam("r1", 0, 1000, "40=", ref), a, a + 40, ref)
    assert set(same["cells"].values()) == {"."} and len(same["cells"]) == 40 and not same["ins"] and not same["clips"] and same["strand"] == "+"
    snv = S.read_row(sam("r2", 16, 1000, "10=1X29=", ref[:10] + "T" + ref[11:]), a, a + 40, ref)
    assert snv["cells"][1010] == "T" and snv["strand"] == "-" and list(snv["cells"].values()).count(".") == 39
    more = S.read_row(sam("r3", 0, 1000, "15=3I25=", ref[:15] + "GGG" + ref[15:]), a, a + 40, ref)
    assert more["ins"] == {1015: "GGG"} and set(more["cells"].values()) == {"."}
    none = S.read_row(sam("r4", 0, 1000, "5=2D33=", ref[:5] + ref[7:]), a, a + 40, ref)
    assert none["cells"][1005] == "-" and none["cells"][1006] == "-" and none["cells"][1007] == "."
    cut = S.read_row(sam("r5", 0, 1020, "25S20=", "A" * 25 + ref[20:]), a, a + 40, ref)
    assert cut["clips"] == [1020] and min(cut["cells"]) == 1020
    assert S.read_row(sam("r6", 0, 5000, "40=", ref), a, a + 40, ref) is None  # a record that lies elsewhere
    # what a read holds over the stretches compared, and whether it covers them
    assert S.version(snv, ref, a, [(1008, 1013)]) == "AGTTT" and S.version(more, ref, a, [(1013, 1018)]) == "AGgggGCA"
    assert S.version(none, ref, a, [(1003, 1009)]) == "TTAA" and S.version(cut, ref, a, [(1008, 1013)]) is None
    assert S.version(same, ref, a, [(1000, 1003), (1030, 1033)]) == ref[:3] + ".." + ref[30:33]
    # six reads: three hold T at 1010, three the release's base; the place the k-mers name lies 12 bases aside
    rows = [snv, dict(snv, name="r7"), dict(snv, name="r8"), same, dict(same, name="r9"), dict(same, name="r10")]
    assert S.where_reads_differ(rows, a, 40) == [1010]
    s = S.summarise(rows, ref, a, 1022, 1025, join=False)
    assert s["compared_at"] == "1008-1014" and s["compared_where"] == "the positions that differ"
    assert (s["long_reads_at_the_place"], s["long_reads_over_the_place"], s["reading_the_releases_sequence"], s["reading_something_else"]) == (6, 6, 3, 3)
    assert s["the_releases_version"] == ref[7:14] and s["commonest_other_version"] == ref[7:10] + "T" + ref[11:14] and s["its_reads"] == 3
    assert s["said"] == ["at 1,011 the release has C; of 6 reads, 3 have C, 3 have T"]
    # one read in ten that differs is not named: where nothing differs, the reads are compared at the place itself
    quiet = S.summarise([snv] + [dict(same, name=f"q{i}") for i in range(9)], ref, a, 1022, 1025, join=False)
    assert quiet["compared_at"] == "1020-1028" and quiet["compared_where"] == "the place" and quiet["reading_something_else"] == 0 and not quiet["said"]
    # two positions that differ and lie apart: a chance error of one read between them is not counted
    two = S.read_row(sam("t1", 0, 1000, "10=1X19=1X9=", ref[:10] + "T" + ref[11:30] + "G" + ref[31:]), a, a + 40, ref)
    slip = S.read_row(sam("t2", 0, 1000, "20=1X19=", ref[:20] + "C" + ref[21:]), a, a + 40, ref)
    apart = [two, dict(two, name="t3"), dict(two, name="t4"), slip, same, dict(same, name="t5")]
    assert S.where_reads_differ(apart, a, 40) == [1010, 1030]
    s2 = S.summarise(apart, ref, a, 1010, 1011, join=False)
    assert s2["compared_at"] == "1008-1014; 1028-1034" and (s2["reading_the_releases_sequence"], s2["reading_something_else"]) == (3, 3)
    assert s2["the_releases_version"] == ref[7:14] + ".." + ref[27:34] and s2["its_reads"] == 3
    # a read that is aligned in two pieces over the positions compared is one read
    piece_of_r2 = dict(snv, supplementary=True)
    assert S.summarise(rows + [piece_of_r2], ref, a, 1022, 1025, join=False)["long_reads_over_the_place"] == 6
    # more bases before the first drawn base are not asked: the base before it is not drawn
    first = S.read_row(sam("f1", 0, 990, "10=2I40=", "A" * 10 + "GG" + ref), a, a + 40, ref)
    assert first["ins"] == {1000: "GG"} and S.where_reads_differ([first, dict(first, name="f2"), same], a, 40) == []
    # a join, over the whole stretch drawn: the reads that run through all of it, are cut off in it, or end in it.
    # The read r5 is aligned in two pieces, both cut off at the join: it is one read
    ends = S.read_row(sam("r12", 0, 1000, "25=", ref[:25]), a, a + 40, ref)
    other_piece = S.read_row(sam("r5", 2048, 1000, "20=25H", ref[:20]), a, a + 40, ref)
    assert other_piece["clips"] == [1020] and other_piece["supplementary"]
    j = S.summarise([same, cut, other_piece, dict(cut, name="r11"), ends], ref, a, 1018, 1022, join=True)
    assert (j["long_reads_at_the_place"], j["long_reads_over_the_place"], j["cut_off_at_the_place"], j["ending_at_the_place"]) == (4, 1, 2, 1)
    # at a join, more bases in three of the six reads there are named, though twelve other reads lie elsewhere in the stretch
    elsewhere = [dict(S.read_row(sam("x", 0, 1000, "10=", ref[:10]), a, a + 40, ref), name=f"x{i}") for i in range(12)]
    j2 = S.summarise([more, dict(more, name="m2"), dict(more, name="m3"), same, dict(same, name="s2"), dict(same, name="s3")] + elsewhere, ref, a, 1014, 1016, join=True)
    assert j2["said"] == ["before 1,016: 3 of 6 reads hold bases that the release lacks"]
    # the stretch drawn: a base-level place whole with 30 bases either side, a join with 150
    assert S.window(1022, 1025, join=False) == (992, 1055) and S.window(5000, 5400, join=False) == (4970, 5430) and S.window(10, 12, join=False) == (0, 42)
    assert S.window(7000, 7100, join=True) == (6850, 7250)
    # positions on a sheet count from 1: the ticks of the axis, like the sentences
    xs, labels = S.ticks(a, 40)
    assert xs[0] == 1004 and labels == ["1,005", "1,010", "1,015", "1,020", "1,025", "1,030", "1,035", "1,040"]
    # a place is drawn only where the reads over the whole stretch were fetched
    (tmp_path / "reads.regions.bed").write_text("c\t850\t1250\nc\t5000\t5600\nd\t-100\t300\n")
    regions = S.fetched_regions(tmp_path / "reads.bam")
    assert S.holds(regions, "c", 970, 1055) and S.holds(regions, "d", 0, 80)
    assert not S.holds(regions, "c", 1200, 1300) and not S.holds(regions, "c", 3000, 3100) and not S.holds(regions, "e", 0, 10)
    assert S.fetched_regions(tmp_path / "none.bam") == {}
    # the corrections: a row a position, with what the reads have there and how many of them
    it = {"run": "short", "id": "cp1", "class": "BASE_ERROR", "listed": "yes", "a_change_in_part_of_the_cells": "no"}
    half = S.corrections(it, "S", "c", s2["differences"])
    assert [(c["position"], c["change"], c["the_release_has"], c["the_reads_have"], c["reads_with_it"], c["reads_there"], c["how_many"]) for c in half] == [
        (1011, "another base", "C", "T", 3, 6, "about half or fewer"), (1031, "another base", "A", "G", 3, 6, "about half or fewer")]
    all_but_one = S.summarise([snv] + [dict(snv, name=f"v{i}") for i in range(8)] + [same], ref, a, 1010, 1011, join=False)
    assert [(c["position"], c["the_reads_have"], c["reads_with_it"], c["reads_with_the_releases"], c["how_many"]) for c in S.corrections(it, "S", "c", all_but_one["differences"])] == [
        (1011, "T", 9, 1, "nearly all")]
    gone = S.summarise([none, dict(none, name="n2"), dict(none, name="n3"), dict(more, name="m9")], ref, a, 1005, 1007, join=False)
    # two bases that the reads lack one after the other are one row
    assert [(c["position"], c["to"], c["change"], c["the_release_has"], c["the_reads_have"], c["reads_with_it"]) for c in S.corrections(it, "S", "c", gone["differences"])] == [
        (1006, 1007, "no base", "GC", "", 3)]
    longer = S.summarise([more, dict(more, name="m2"), dict(more, name="m3"), same], ref, a, 1014, 1016, join=False)
    assert [(c["position"], c["change"], c["the_release_has"], c["the_reads_have"], c["reads_with_it"], c["how_many"]) for c in S.corrections(it, "S", "c", longer["differences"])] == [
        (1016, "more bases before it", "", "GGG", 3, "about half or fewer")]
    # the sheets are drawn from these counts
    S.draw(tmp_path / "place.png", ["a made-up place"], "c", a, ref, 1010, 1011, s2, False, place=(1010, 1011))
    S.draw(tmp_path / "join.png", ["a made-up join"], "c", a, ref, 1018, 1022, j, True, place=(1018, 1022))
    assert (tmp_path / "place.png").stat().st_size > 5000 and (tmp_path / "join.png").stat().st_size > 5000


def test_the_depth_of_a_stretch_is_the_long_reads_that_lie_over_it(tmp_path):
    S = load("evidence_sheet")
    # ten reads over 101-200, five over 151-250, on a sequence of 1,000 bases
    reads = [(f"a{i}", 101) for i in range(10)] + [(f"b{i}", 151) for i in range(5)]
    sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n" + "".join(f"{n}\t0\tc\t{pos}\t60\t100=\t*\t0\t0\t{'A' * 100}\t*\n" for n, pos in reads)
    (tmp_path / "reads.sam").write_text(sam)
    bam = tmp_path / "reads.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(tmp_path / "reads.sam")], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    d = S.depth_along(bam, "c", 90, 260)  # the stretch 91-260, as a BED interval
    assert len(d) == 170 and list(d[:10]) == [0] * 10 and set(d[10:60]) == {10} and set(d[60:110]) == {15} and set(d[110:160]) == {5} and set(d[160:]) == {0}
    assert float(d.mean()) == (10 * 100 + 5 * 100) / 170
    # the sheet is drawn from it: two stretches, against a count of one copy of 10
    S.draw_depth(tmp_path / "depth.png", ["a made-up issue"], [("c", 90, 260), ("c", 400, 500)], [d, S.depth_along(bam, "c", 400, 500)], 10.0, ("c", 90, 260))
    assert (tmp_path / "depth.png").stat().st_size > 5000


def test_a_circular_sequence_keeps_its_kmers_when_it_is_turned_or_read_backwards():
    M = load("mitochondrial")
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(500))
    turned, backwards = seq[123:] + seq[:123], seq.translate(M.COMPLEMENT)[::-1]
    assert M.kmers(seq) == M.kmers(turned) == M.kmers(backwards) and len(M.kmers(seq)) == 500
    # one changed base changes the k-mers that lie over it, and a base that is no letter of the four takes them out
    changed = seq[:250] + ("A" if seq[250] != "A" else "C") + seq[251:]
    assert len(M.kmers(seq) & M.kmers(changed)) == 500 - M.K
    assert len(M.kmers(seq[:250] + "N" + seq[251:])) == 500 - M.K


def _fasta(seqs: dict[str, str]) -> tuple[str, str]:
    """A FASTA of 60 bases a line, and the index (.fai) that belongs to it."""
    text = index = ""
    for name, seq in seqs.items():
        head = f">{name} and some words\n"
        index += f"{name}\t{len(seq)}\t{len(text) + len(head)}\t60\t61\n"
        text += head + "\n".join(textwrap.wrap(seq, 60)) + "\n"
    return text, index


def _block_compressed(data: bytes) -> bytes:
    """The bytes of a block-compressed (BGZF) file, as the release's sequences are published."""
    out = b""
    for i in range(0, len(data), 0xFF00):
        chunk = data[i:i + 0xFF00]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = c.compress(chunk) + c.flush()
        out += struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25) + body + struct.pack("<II", zlib.crc32(chunk), len(chunk))
    return out + bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def test_a_sequence_is_read_by_its_index_or_from_the_start_and_nothing_is_written(tmp_path):
    M = load("mitochondrial")
    rng = random.Random(5)
    seqs = {name: "".join(rng.choice("ACGT") for _ in range(n)) for name, n in (("chr1", 130), ("chrM", 205), ("chr2", 120), ("chr3", 61))}
    text, index = _fasta(seqs)
    plain, packed = tmp_path / "reference.fa", tmp_path / "release.fa.gz"
    plain.write_text(text)
    (tmp_path / "reference.fa.fai").write_text(index)
    packed.write_bytes(_block_compressed(text.encode()))
    assert gzip.decompress(packed.read_bytes()).decode() == text
    for name, seq in seqs.items():
        assert M.one_sequence(plain, name) == seq and M.one_sequence(packed, name) == seq
    assert M.one_sequence(plain, "chrX") == "" and M.one_sequence(packed, "chrX") == ""
    assert sorted(p.name for p in tmp_path.iterdir()) == ["reference.fa", "reference.fa.fai", "release.fa.gz"]


@pytest.mark.skipif(not shutil.which("samtools"), reason="needs samtools")
def test_a_stretch_of_the_release_is_read_without_writing_beside_the_release(tmp_path):
    S = load("evidence_sheet")
    release, own = tmp_path / "release", tmp_path / "sheets"
    release.mkdir()
    own.mkdir()
    rng = random.Random(3)
    seqs = {"S#1#a": "".join(rng.choice("ACGT") for _ in range(70_000)), "S#2#b": "".join(rng.choice("ACGT") for _ in range(300))}
    for hap, name in (("pat", "S#1#a"), ("mat", "S#2#b")):  # as published: the sequences block-compressed, a .fai beside them and no .gzi
        text, index = _fasta({name: seqs[name]})
        (release / f"S_{hap}.fa.gz").write_bytes(_block_compressed(text.encode()))
        (release / f"S_{hap}.fa.gz.fai").write_text(index)
    before = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in release.iterdir()}
    assert S.release_sequence(release, "S#1#a", 100, 160, own) == seqs["S#1#a"][100:160]
    assert S.release_sequence(release, "S#1#a", 66_000, 70_000, own) == seqs["S#1#a"][66_000:]  # in the second block of the file
    assert S.release_sequence(release, "S#2#b", 0, 300, own) == seqs["S#2#b"]
    assert {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in release.iterdir()} == before
    assert sorted(p.name for p in own.iterdir()) == ["S_mat.fa.gz.fai", "S_mat.fa.gz.gzi", "S_pat.fa.gz.fai", "S_pat.fa.gz.gzi"]
    assert (own / "S_pat.fa.gz.fai").read_text() == (release / "S_pat.fa.gz.fai").read_text()  # the index samtools makes is the one beside the file


def test_two_failures_of_a_scored_run_do_not_pass_unnoticed(tmp_path):
    K = load("checks_after_the_scored_run")
    good = {"missing": {"recruit_cap_reached": False, "recruited_reads": 400000}, "kmer_support": {"qv": 50.9, "unsupported_fraction": 0.00025}}
    assert [r["passes"] for r in K.checks("S", good)] == ["yes", "yes"]
    capped = dict(good, missing={"recruit_cap_reached": True, "recruited_reads": 1000000})
    assert [r["passes"] for r in K.checks("S", capped)] == ["no", "yes"] and "first part of the genome" in K.checks("S", capped)[0]["in_words"]
    other = dict(good, kmer_support={"qv": 35.2, "unsupported_fraction": 0.009})
    assert [r["passes"] for r in K.checks("S", other)] == ["yes", "no"] and K.checks("S", other)[1]["in_words"].startswith("90.0 in ten thousand")
    assert [r["passes"] for r in K.checks("S", {})] == ["no", "no"]  # a run that says neither passes neither
    # run as the watcher runs it: a failure writes the file that stops the driver, a pass writes none
    (tmp_path / "short").mkdir()
    pd.DataFrame({"unsupported": [9, 5, 4, 3], "tracked": [9, 5, 4, 4], "flank_kmers": [20, 20, 9, 20], "flank_copies": [1.0, 0.9, 1.0, 1.0]}).to_csv(
        tmp_path / "short" / "unsupported_clusters.tsv", sep="\t", index=False)
    for summary, status in ((good, 0), (capped, 1)):
        (tmp_path / "short" / "summary.json").write_text(json.dumps(summary))
        r = subprocess.run([sys.executable, str(E / "checks_after_the_scored_run.py"), "S", str(tmp_path), "--stop", str(tmp_path / "STOP"), "--out", str(tmp_path / "checks.tsv")],
                           capture_output=True, text=True)
        assert r.returncode == status and (tmp_path / "STOP").is_file() == bool(status)
    table = pd.read_csv(tmp_path / "checks.tsv", sep="\t")
    assert list(table["passes"]) == ["no", "yes", "yes"] and table["value"].iloc[2] == "2"  # two runs qualify: every k-mer unread, flanks enough and at one copy


def test_the_second_pass_replaces_one_setting_of_the_frozen_run(monkeypatch, capsys):
    P = load("long_run_every_place")
    seen = {}

    @dataclasses.dataclass
    class Settings:
        out: str
        max_points: int = 3000

    def main_of_the_frozen_script():
        seen["argv"] = list(sys.argv)
        seen["summary"] = frozen.run(Settings(out="x"))

    frozen = types.ModuleType("run_sample")
    frozen.run = lambda cfg: seen.setdefault("settings", cfg) and {"issues": 0}
    frozen.main = main_of_the_frozen_script
    monkeypatch.setitem(sys.modules, "run_sample", frozen)
    monkeypatch.setattr(sys, "argv", ["x"])
    monkeypatch.setattr(sys, "path", list(sys.path))
    P.child(50000, ["--out", "somewhere"])
    assert (seen["settings"].max_points, seen["settings"].out) == (50000, "x") and seen["argv"][1:] == ["--out", "somewhere"] and seen["summary"] == {"issues": 0}
    # the runs that qualify are counted by the pipeline's rule
    assert P.qualifying(pd.DataFrame({"unsupported": [9, 5, 4, 3], "tracked": [9, 5, 4, 4], "flank_kmers": [20, 20, 9, 20], "flank_copies": [1.0, 0.9, 1.0, 1.0]})) == 2
    # the command is the driver's own for the stage with long reads, in a folder of its own, and the declared asking-again after it
    monkeypatch.setattr(sys, "argv", ["long_run_every_place.py", "/data", "HG00733", "--dry-run"])
    assert P.main() == 0
    first, second = [line.strip() for line in capsys.readouterr().out.splitlines() if line.strip().startswith("$")]
    assert "long_run_every_place.py --child 1000000 --out /data/work/pilot/HG00733/long_every_place --asm pat=" in first
    assert "--db sample=/data/kmerdb/HG00733.nygc.cpkdb --db mother=/data/kmerdb/HG00732.nygc.cpkdb" in first and "--long-read-bam https://" in first and first.endswith("--cards 0")
    assert "complete_fetches.py /data/work/pilot/HG00733/long_every_place --bam https://" in second


def test_the_parents_reads_are_asked_about_the_k_mers_that_the_samples_short_reads_lack():
    P = load("parents_as_a_witness")

    class Track:  # a scored run's scan with three read sets and one set of an assembly's k-mers: sample, mother, father, verkko
        reads = ["sample", "mother", "father", "verkko"]

        def records(self, contig):
            pos = np.array([100, 104, 108, 112, 116, 300, 304], dtype=np.int64)
            m = np.array([[1, 0]] * 5 + [[1, 0], [9, 0]], dtype=np.uint8)  # the last k-mer is at nine copies in the release: not asked about
            c = np.array([[0, 5, 0, 3], [0, 4, 0, 3], [0, 0, 7, 0], [9, 9, 9, 9], [0, 0, 0, 3], [0, 0, 0, 0], [0, 6, 6, 6]], dtype=np.uint16)
            return pos, m, c

    points = pd.DataFrame({"name": ["run0", "run1"], "contig": ["c", "c"], "start": [100, 300], "end": [120, 310], "long_read_kmers": ["not_carried", "unclear"],
                           "long_reads_over": [9, 1]})
    a, b = P.witness("S", Track(), points, 1, 2, {"verkko": 3})
    # at the first place four k-mers are unread (the one at 112 is read): the mother's reads hold two, the father's one
    assert (a["unread_kmers"], a["in_the_mothers_reads"], a["in_the_fathers_reads"], a["in_a_parents_reads"], a["share_in_a_parents_reads"], a["held_by_verkko"]) == (4, 2, 1, 3, "0.75", 3)
    assert (a["the_parents_reads"], a["what_the_long_reads_said"], a["long_reads_over_the_place"]) == ("hold some", "not_carried", 9)
    assert (b["unread_kmers"], b["in_a_parents_reads"], b["the_parents_reads"]) == (1, 0, "do not hold them")
    assert [P.in_words(10, n) for n in (10, 8, 7, 3, 2, 0)] == ["hold them", "hold them", "hold some", "hold some", "do not hold them", "do not hold them"]
    assert P.in_words(0, 0) == "no tracked k-mer to ask about"
    # the places by what the long reads said and what the parents' reads say, with the other set beside them
    summary = P.by_the_long_reads("S", [dict(a, held_by_verkko=4), dict(a, name="run9", held_by_verkko=1), b])
    assert [(r["what_the_long_reads_said"], r["the_parents_reads"], r["places"], r["all_the_other_sets_hold_them"], r["no_other_set_holds_them"]) for r in summary] == [
        ("not_carried", "hold some", 2, 1, 0), ("unclear", "do not hold them", 1, 0, 1)]
    # a sample without parents, whose other assemblies are in a scan of their own: what those hold, and nothing of parents
    alone = P.witness("S", Track(), points, None, None, {"verkko": 3})
    assert [(r["unread_kmers"], r["the_parents_reads"], r["in_the_mothers_reads"], r["held_by_verkko"]) for r in alone] == [(4, "", "", 3), (1, "", "", 0)]
    assert [(r["the_parents_reads"], r["places"], r["no_other_set_holds_them"]) for r in P.by_the_long_reads("S", alone)] == [("", 1, 0), ("", 1, 1)]

    # a chosen sample: its other assemblies are in a second scan of the same release and reads; the sets named are set beside the parents
    class Second:
        reads = ["sample", "hifi_trio", "ont_shasta"]

        def records(self, contig):
            pos, m, c = Track().records(contig)
            return pos, m, np.array([[0, 3, 0], [0, 3, 1], [0, 0, 0], [9, 9, 9], [0, 3, 0], [0, 0, 5], [0, 6, 6]], dtype=np.uint16)

    assert P.sets_of(Second.reads, ["mother", "father"], ["hifi_trio"]) == {"hifi_trio": 1}
    assert P.sets_of(Second.reads, ["mother", "father"], []) == {"hifi_trio": 1, "ont_shasta": 2} and P.sets_of(Track.reads, ["mother", "father"], []) == {"verkko": 3}
    with pytest.raises(SystemExit, match="no set named"):
        P.sets_of(Second.reads, ["mother", "father"], ["verkko"])
    of_the_second = P.witness("S", Second(), points, None, None, P.sets_of(Second.reads, ["mother", "father"], ["hifi_trio"]))
    merged = P.with_the_sets_of([a, b], of_the_second)
    assert [(r["held_by_verkko"], r["held_by_hifi_trio"], r["in_a_parents_reads"], r["the_parents_reads"]) for r in merged] == [(3, 3, 3, "hold some"), (0, 0, 0, "do not hold them")]
    assert "held_by_ont_shasta" not in merged[0] and list(merged[0])[:len(a)] == list(a)
    with pytest.raises(SystemExit, match="not of the same release and reads"):  # a place with another number of unread k-mers in the second scan
        P.with_the_sets_of([dict(a, unread_kmers=5), b], of_the_second)
    with pytest.raises(SystemExit, match="no row"):
        P.with_the_sets_of([a, dict(b, name="run7")], of_the_second)


def test_excess_depth_is_counted_where_the_truth_is_known(tmp_path):
    K = load("collapse_candidates")
    cols = ["contig", "start", "end", "direction", "kind", "factor", "llr", "dominant_m", "copies_dominant", "classes", "n_kmers"]
    anomalies = [["c1", 1000, 9000, "gain", "DEPTH", 1.5, 90.0, 2, 3.0, "", 800],   # strong, and at a true collapse
                 ["c1", 50000, 52000, "gain", "DEPTH", 1.2, 25.0, 4, 4.8, "", 700],  # weak, at none
                 ["c2", 0, 3000, "gain", "IRREGULAR", 1.4, 30.0, 2, 2.8, "", 900],   # deep, but its llr is under the bound; at a true collapse
                 ["c2", 7000, 8000, "loss", "DEPTH", 0.5, 99.0, 2, 1.0, "", 500]]    # a loss is none of these
    truth = pd.DataFrame([["c1", 8000, 12000, "gain"], ["c2", 2999, 4000, "gain"], ["c1", 50000, 52000, "loss"]], columns=["contig", "start", "end", "direction"])
    for folder in (tmp_path / "work" / "hg002_assemblies" / "one", tmp_path / "work" / "hg002_v1.1" / "run35", tmp_path / "S" / "short"):
        folder.mkdir(parents=True)
        pd.DataFrame(anomalies, columns=cols).to_csv(folder / "depth_anomalies.tsv", sep="\t", index=False)
    truth.to_csv(tmp_path / "work" / "hg002_assemblies" / "one.eval.truth_cn_segments.tsv", sep="\t", index=False)
    (tmp_path / "work" / "hg002_assemblies" / "not_scored").mkdir()  # an assembly without a truth table is left out
    e = K.excess(tmp_path / "S" / "short")
    assert list(e["passes_the_bound"]) == [True, False, False] and list(K.at_a_true_collapse(e, truth)) == [True, False, True]
    rows = K.measure(tmp_path)
    assert rows == [{"assembly": "one", "stretches_of_excess_depth": 3, "at_a_true_collapse": 2, "passing_the_bound": 1, "of_them_at_a_true_collapse": 1},
                    {"assembly": K.OWN, "stretches_of_excess_depth": 3, "at_a_true_collapse": 0, "passing_the_bound": 1, "of_them_at_a_true_collapse": 0}]


def test_what_is_made_of_a_finished_sample_is_run_in_one_order(tmp_path, capsys, monkeypatch):
    A = load("after_a_sample")
    (tmp_path / "hprc_r2" / "S" / "annot").mkdir(parents=True)  # the annotation is on the drive, HPRC's calls are not
    steps = A.commands(tmp_path, "S", "pilot")
    assert list(steps) == A.STEPS == ["cards", "witness", "list", "mito", "depth", "sheets", "support", "every", "again", "asked", "counted", "alleles"]
    assert "--scan" not in [str(c) for c in steps["witness"][0]]
    first = [str(c) for c in steps["list"][0]]
    assert "--annot" in first and "--qc" not in first and first[first.index("--long-run") + 1] == "long"
    assert first[first.index("--witness") + 1] == [str(c) for c in steps["witness"][0]][-1]  # the list reads the table that the step before wrote
    again = [[str(c) for c in cmd] for cmd in steps["again"]]
    assert [Path(cmd[1]).name for cmd in again] == ["cards_for_every_issue.py", "parents_as_a_witness.py", "the_list.py", "evidence_sheet.py",
                                                    "wrong_bases_by_their_support.py"]
    assert all("long_every_place" in " ".join(cmd) or "list_every_place" in " ".join(cmd) for cmd in again)
    # the support table reads the list and the sheets' tables of its own run; the long reads are counted at the places of the
    # declared run until the second pass has made its run, and at those of the second pass from then on
    assert [str(c) for c in steps["support"][0]][-3:] == [str(tmp_path / "work" / "pilot" / "S" / x) for x in ("list", "evidence", "list")]
    asked = [str(c) for c in steps["asked"][0]]
    assert asked[asked.index("--long-run") + 1] == "long" and asked[5].endswith("/asked") and "--annot" in asked and "--qc" not in asked
    # at the end the list is made once more, as it was made and with the table of its sheets: a wrong base then says what they counted
    counted = [[str(c) for c in cmd] for cmd in steps["counted"]]
    assert len(counted) == 1 and counted[0][:-2] == first and counted[0][-2:] == ["--evidence", str(tmp_path / "work" / "pilot" / "S" / "evidence" / "S.evidence.tsv")]
    # last, the list once more with a missing allele as one row: from the first list and the table of its sheets, into a folder of its own
    work = tmp_path / "work" / "pilot" / "S"
    anew = [[str(c) for c in cmd] for cmd in steps["alleles"]]
    assert len(anew) == 1 and Path(anew[0][1]).name == "an_allele_a_row.py" and "--qc" not in anew[0]  # as the first list, which read no call of HPRC
    assert anew[0][2:] == ["S", str(work / "list" / "S.not_supported_by_its_reads.tsv"), str(work / "evidence" / "S.corrections.tsv"), str(work / "list_an_allele_a_row")]
    (tmp_path / "work" / "pilot" / "S" / "done").mkdir(parents=True)
    (tmp_path / "work" / "pilot" / "S" / "done" / "long_every_place").write_text("")
    both = [[str(c) for c in cmd] for cmd in A.commands(tmp_path, "S", "pilot")["counted"]]  # and the list of the second pass with its own sheets
    assert len(both) == 2 and both[1][4].endswith("/list_every_place") and both[1][-1].endswith("/evidence_every_place/S.evidence.tsv")
    assert both[1][both[1].index("--long-run") + 1] == "long_every_place"
    again_anew = [[str(c) for c in cmd] for cmd in A.commands(tmp_path, "S", "pilot")["alleles"]]  # and the second pass's list with its own sheets
    assert len(again_anew) == 2 and again_anew[0] == anew[0] and again_anew[1][3:] == [
        str(work / "list_every_place" / "S.not_supported_by_its_reads.tsv"), str(work / "evidence_every_place" / "S.corrections.tsv"),
        str(work / "list_every_place_an_allele_a_row")]
    later = [str(c) for c in A.commands(tmp_path, "S", "pilot")["asked"][0]]
    assert later[later.index("--long-run") + 1] == "long_every_place" and later[5].endswith("/asked_every_place")
    assert "list_every_place" in later[later.index("--witness") + 1]
    (tmp_path / "work" / "pilot" / "S" / "done" / "long_every_place").unlink()
    # a named sample without parents: the witness is asked of the scan that holds its two other assemblies
    (tmp_path / "work" / "pilot" / "S" / "labels").mkdir()
    (tmp_path / "work" / "pilot" / "S" / "labels" / "scan.track.bin").write_text("")
    alone = A.commands(tmp_path, "S", "pilot")
    for cmd in (alone["witness"][0], alone["again"][1]):
        cmd = [str(c) for c in cmd]
        assert cmd[cmd.index("--scan") + 1] == str(tmp_path / "work" / "pilot" / "S" / "labels" / "scan")
    (tmp_path / "work" / "pilot" / "S" / "labels" / "scan.track.bin").unlink()
    # a chosen sample: the other assemblies of which judges.tsv says that they can judge bases are asked of the second judge's scan
    assert A.judges_for_bases("HG01258") == ["hifi_trio"] and A.judges_for_bases("HG02615") == [] and A.judges_for_bases("S") == []
    (tmp_path / "work" / "pilot" / "HG01258" / "judges").mkdir(parents=True)
    assert "--others-from" not in [str(c) for c in A.commands(tmp_path, "HG01258", "pilot")["witness"][0]]  # not before that scan is made
    (tmp_path / "work" / "pilot" / "HG01258" / "judges" / "scan.track.bin").write_text("")
    chosen = A.commands(tmp_path, "HG01258", "pilot")
    for cmd in (chosen["witness"][0], chosen["again"][1]):
        cmd = [str(c) for c in cmd]
        assert cmd[cmd.index("--others-from") + 1] == str(tmp_path / "work" / "pilot" / "HG01258" / "judges" / "scan")
        assert cmd[cmd.index("--others") + 1:] == ["hifi_trio"] and "--scan" not in cmd
    (tmp_path / "work" / "pilot" / "HG02615" / "judges").mkdir(parents=True)
    (tmp_path / "work" / "pilot" / "HG02615" / "judges" / "scan.track.bin").write_text("")
    assert "--others-from" not in [str(c) for c in A.commands(tmp_path, "HG02615", "pilot")["witness"][0]]  # its one other assembly is not for bases
    # where HPRC's calls are on the drive the first list read them, and they are read again at an allele's new position
    (tmp_path / "hprc_r2" / "S" / "qc").mkdir()
    with_calls = A.commands(tmp_path, "S", "pilot")
    assert [str(c) for c in with_calls["alleles"][0]][-2:] == ["--qc", str(tmp_path / "hprc_r2" / "S" / "qc")] and "--qc" in [str(c) for c in with_calls["list"][0]]
    # nothing runs before the driver has finished the sample
    monkeypatch.setattr(sys, "argv", ["after_a_sample.py", str(tmp_path), "S"])
    assert A.main() == 3 and "has not finished its stages" in capsys.readouterr().out


def test_the_nanopore_reads_are_set_beside_the_hifi_reads_place_by_place():
    N = load("nanopore_trial")
    points = pd.DataFrame({"sample": "S", "name": ["run0", "run1", "run2", "run3"], "hifi_reads": ["not_carried", "not_carried", "unclear", "unclear"],
                           "nanopore_reads": ["not_carried", "carried", "not_carried", "not_carried"], "hifi_reads_over": [9, 7, 1, 0],
                           "nanopore_reads_over": [30, 28, 31, 25]})
    plain = N.beside(points, None)
    assert [(r["hifi_reads"], r["nanopore_reads"], r["places"]) for r in plain] == [("not_carried", "carried", 1), ("not_carried", "not_carried", 1), ("unclear", "not_carried", 2)]
    assert plain[2]["median_hifi_reads_over"] == 0.5 and "no_other_set_holds_them" not in plain[0]
    # with the other assemblies of the witness table: at how many places both hold the k-mers and at how many neither does
    witness = pd.DataFrame({"name": ["run0", "run1", "run2", "run3"], "unread_kmers": [10, 10, 10, 0], "held_by_verkko": [0, 10, 1, 0], "held_by_hifiasm": [2, 9, 9, 0]})
    with_them = N.beside(points, witness)
    assert [(r["all_the_other_sets_hold_them"], r["no_other_set_holds_them"]) for r in with_them] == [(1, 0), (0, 1), (0, 0)]
    # the stretches that the pipeline cut out are read as the package reads them
    assert N.REACH == 2000 and N.PLACE == ["name", "contig", "start", "end"]


def test_the_nanopore_answers_are_counted_where_the_sequence_is_taken_as_real():
    W = load("nanopore_as_a_second_witness")
    names = [f"run{i}" for i in range(8)]
    asked = pd.DataFrame({
        "sample": "S", "name": names, "contig": "c", "start": [100 * i for i in range(8)], "end": [100 * i + 60 for i in range(8)],
        "the_run_with_long_reads_said": ["carried", "carried", "carried", "unclear", "unclear", "not_carried", "not_carried", "carried"],
        "around_it": ["none of these", "a run of 8 or more of one base", "none of these", "telomere repeats", "none of these", "none of these", "none of these",
                      "none of these"],
        "long_reads_over_the_place": [30, 28, 31, 1, 2, 20, 22, 25],
        "the_parents_reads": ["hold them", "hold them", "do not hold them", "hold them", "do not hold them", "do not hold them", "do not hold them", "hold some"],
        "the_other_assemblies": ["hold them", "do not hold them", "hold them", "hold them", "hold them", "do not hold them", "do not hold them", None]})
    points = pd.DataFrame({"name": names[:7], "kmers": 10, "nanopore_reads": ["carried", "not_carried", "carried", "not_carried", "unclear", "not_carried", "carried"],
                           "nanopore_reads_over": [30, 31, 29, 19, 3, 33, 35], "nanopore_kmers_carried": [10, 0, 10, 0, 4, 0, 9]})
    m = W.beside(asked, points)
    assert len(m) == 8 and pd.isna(m["nanopore_reads"].iloc[7]) and m["the_other_assemblies"].iloc[7] == ""  # a place without a nanopore answer stays
    # a listed place is the place asked that starts at the same base (the scored run gives another end); one listed place was not asked
    support = pd.DataFrame({"contig": "c", "start": ["500", "600", "9999"], "end": ["530", "660", "10030"], "where": ["none of these", "rDNA", "none of these"],
                            "passes_every_step_the_sample_has_a_witness_for": ["yes", "no", "no"]})
    held = pd.DataFrame({"place": ["run0", "run0", "run2"], "what_it_is_taken_for": ["a base", "a base", "a length"]})
    c = W.counts("S", "R1041", m, support, held)

    def answers(words: str, around: str = "every") -> tuple:
        r = c[(c["the_places"] == words) & (c["around_it"] == around)].iloc[0]
        return tuple(int(r[x]) for x in ("places", "nanopore_carried", "nanopore_not_carried", "nanopore_unclear", "without_a_nanopore_answer"))

    assert answers("every place asked at which the HiFi reads carry the release's k-mers") == (4, 2, 1, 0, 1)
    assert answers("every place asked at which the HiFi reads cannot say") == (2, 0, 1, 1, 0)
    real = "taken as real: the HiFi reads carry them and a parent's reads hold them"
    assert answers(real) == (2, 1, 1, 0, 0) and answers(real, "none of these") == (1, 1, 0, 0, 0) and answers(real, "a run of 8 or more of one base") == (1, 0, 1, 0, 0)
    assert answers("taken as real: the HiFi reads carry them and the other assemblies hold them") == (2, 2, 0, 0, 0)
    assert answers("taken as real: the HiFi reads carry them, and a parent's reads and the other assemblies hold them") == (1, 1, 0, 0, 0)
    assert answers("taken as real where the HiFi reads cannot say: a parent's reads hold them") == (1, 0, 1, 0, 0)
    thin = "taken as real where the HiFi reads cannot say: the other assemblies hold them"
    assert answers(thin) == (2, 0, 1, 1, 0) and answers(thin, "telomere repeats") == (1, 0, 1, 0, 0)
    assert not len(c[(c["the_places"] == real) & (c["around_it"] == "telomere repeats")])  # what lies around no such place has no row
    assert answers("a listed wrong base") == (3, 1, 1, 0, 1) and answers("a listed wrong base in ordinary sequence") == (2, 0, 1, 0, 1)
    assert answers("a listed wrong base with the fullest support") == (1, 0, 1, 0, 0)
    assert answers("a place with a base") == (1, 1, 0, 0, 0) and answers("a place with a length") == (1, 1, 0, 0, 0)  # a place counts once for a kind
    assert list(c.columns) == W.COLUMNS and set(c["chemistry"]) == {"R1041"} and set(c["kind"]) == {"asked", "real", "thin", "listed", "part"}
    # a sample without parents: the kinds of place that need them have one row that says so, and the others are counted as before
    alone = W.counts("S", "R1041", m.assign(the_parents_reads=""))
    said = alone[alone["witness"] == W.NO_WITNESS]
    assert len(said) == 3 and said["places"].isna().all() and set(said["around_it"]) == {"every"}
    assert int(alone[(alone["the_places"] == thin) & (alone["around_it"] == "every")]["places"].iloc[0]) == 2 and set(alone["kind"]) == {"asked", "real", "thin"}


def test_a_discordance_is_set_beside_what_the_samples_own_reads_hold():
    D = load("discordances_by_the_reads")
    W, lam = 1000, 10.0
    n, S = np.zeros((10, 4)), np.zeros((10, 4))  # ten windows of one sequence; column m: the k-mers that the release holds m times
    n[:, 3] = 100
    S[0:5, 3] = 100 * 2 * lam  # over the first five windows the reads hold two copies of what the release holds three times
    S[5:10, 3] = 100 * 3 * lam  # over the last five, three
    seg = pd.DataFrame({"contig": "c", "start": [0, 5000], "end": [5000, 10000], "direction": "loss", "kmers": [500, 500], "mean_delta": [-1.0, -1.0]})
    r = D.by_the_reads(seg, W, lam, n, S, {"c": 0})
    assert list(r["mean_copies_in_the_release"]) == [3.0, 3.0] and list(r["reads_over_the_releases_copies"]) == [0.667, 1.0]
    assert list(r["the_other_assemblies_over_the_releases_copies"]) == [0.667, 0.667] and list(r["towards_the_release"]) == [0.0, 1.0]
    assert list(r["the_reads_hold"]) == ["the other assemblies' number", "the release's number"]
    assert list(r["reads_nearer_to"]) == ["the other assemblies", "the release"]  # the rule of the record of 2026-11-14, by the midpoint
    assert [D.the_reads_hold(x) for x in (-0.6, -0.5, 0.25, 0.5, 0.75, 1.5, 1.6, float("nan"))] == [D.HOLD[0], D.HOLD[1], D.HOLD[1], D.HOLD[2], D.HOLD[3], D.HOLD[3], D.HOLD[4], ""]
    # the package's own segments of the same direction: the share of a discordance that they cover, and the kind of the one that covers most
    cn = pd.DataFrame({"contig": "c", "start": [0, 2000, 9000], "end": [1000, 4000, 10000], "direction": ["loss", "loss", "gain"], "kind": ["CN", "DEPTH", "CN"]})
    c = D.covered(seg, cn)
    assert list(c["covered_by_the_packages_own_segments"]) == [0.6, 0.0] and list(c["kind_of_the_one_that_covers_most"]) == ["DEPTH", ""]
    assert list(c["copy_number_channel_holds"]) == ["DEPTH", "CN"]  # the kind that covers most, of either direction as in the record of 2026-11-14
    few = D.covered(seg, pd.DataFrame({"contig": "c", "start": [0], "end": [400], "direction": ["loss"], "kind": ["CN"]}))
    assert list(few["copy_number_channel_holds"]) == ["no segment", "no segment"] and list(few["kind_of_the_one_that_covers_most"]) == ["CN", ""]
    # in a locus: half or more of a stretch aligns inside it; alignments in the padding beside it, short ones and unlike ones do not count
    name = "chr2:88607361-90485368"
    paf = ["\t".join(map(str, row)) for row in (
        ("0", 10000, 0, 6000, "+", name, 1878008, 300000, 306000, 5900, 6000, 60),  # 88,907,361 and on: inside
        ("1", 10000, 0, 9000, "+", name, 1878008, 1000, 10000, 9000, 9000, 60),  # in the padding before the locus
        ("2", 10000, 0, 9000, "+", name, 1878008, 300000, 309000, 8100, 9000, 60),  # 90% alike
        ("3", 10000, 0, 900, "+", name, 1878008, 300000, 300900, 900, 900, 60),  # short
        ("4", 10000, 2000, 6000, "-", name, 1878008, 400000, 404000, 4000, 4000, 60))]
    best = D.in_a_locus(paf, {name: ("IGK", 88607360)})
    assert best == {"0": ("IGK", 0.6), "4": ("IGK", 0.4)} and D.LOCI["IGK"] == ("chr2", 88_857_361, 90_235_368)
    # the counts: by direction, found or missed, and in a locus or not
    t = pd.DataFrame({"sample": "S", "direction": ["loss", "loss", "loss", "gain"], "found": [True, False, False, False], "len": [5000, 6000, 7000, 8000],
                      "the_reads_hold": [D.HOLD[1], D.HOLD[0], D.HOLD[3], D.HOLD[2]], "covered_by_the_packages_own_segments": [1.0, 0.6, 0.1, 0.0],
                      "reads_nearer_to": ["the other assemblies", "the other assemblies", "the release", "the release"],
                      "copy_number_channel_holds": ["CN", "DEPTH", "no segment", "no segment"],
                      "in_an_immunoglobulin_locus": ["no", "IGH", "part of it", "no"]})
    k = D.counts(t).set_index(["direction", "found_by_the_package", "where"])
    assert k.at[("loss", "every", "every"), "discordances"] == 3 and k.at[("loss", "missed", "every"), "bases"] == 13000
    assert k.at[("loss", "missed", "in an immunoglobulin locus"), "discordances"] == 1 and k.at[("loss", "missed", "in none"), "discordances"] == 1
    assert k.at[("loss", "missed", "every"), "the_reads_hold_beyond_the_other_assemblies_number"] == 1 and k.at[("loss", "missed", "every"), "the_reads_hold_the_releases_number"] == 1
    assert k.at[("loss", "missed", "every"), "half_or_more_covered_by_the_packages_own_segments"] == 1 and k.at[("gain", "missed", "every"), "the_reads_hold_between"] == 1
    assert k.at[("loss", "missed", "every"), "channel_holds_DEPTH"] == 1 and k.at[("loss", "missed", "every"), "channel_holds_no_segment"] == 1
    assert k.at[("loss", "found", "every"), "channel_holds_CN"] == 1 and k.at[("loss", "every", "every"), "reads_nearer_to_the_release"] == 1
    bare = D.counts(t.assign(in_an_immunoglobulin_locus=D.NOT_LOOKED))  # without the reference the loci are not looked at, and no row speaks of them
    assert set(bare["where"]) == {"every"} and len(bare) == 6


def test_the_records_tables_are_copied_as_they_are_and_none_holds_a_local_path(tmp_path):
    import hashlib

    R = load("record_tables")
    w = tmp_path / "work" / "pilot" / "S"
    for folder in ("list", "list_every_place", "asked", "evidence", "nanopore", "discordances/a.b", "done", "call_sets", "list_an_allele_a_row",
                   "list_every_place_an_allele_a_row"):
        (w / folder).mkdir(parents=True)
    (w / "list_an_allele_a_row" / "S.counts.tsv").write_text("an allele a row, of the declared run\n")
    (w / "list_every_place_an_allele_a_row" / "S.counts.tsv").write_text("an allele a row, of the second pass\n")
    (w / "call_sets" / "S.listed_places_by_hprcs_calls.counts.tsv").write_text("c\n")
    (w / "list" / "S.counts.tsv").write_text("of the declared run\n")
    (w / "list_every_place" / "S.counts.tsv").write_text("of the second pass\n")
    (w / "list" / "S.mitochondrial_sequence.tsv").write_text("m\n")
    (w / "discordances" / "a.b" / "S.discordances_by_the_reads.tsv").write_text("d\n")
    R.gather(tmp_path, tmp_path / "one", ["S"])  # no second pass: the list of the declared run, and no second table of counts
    assert (tmp_path / "one" / "S.counts.tsv").read_text() == "of the declared run\n"
    assert (tmp_path / "one" / "S.counts.an_allele_a_row.tsv").read_text() == "an allele a row, of the declared run\n"  # beside the first, under a name of its own
    assert not (tmp_path / "one" / "S.counts.of_the_declared_runs_places.tsv").exists()
    (w / "done" / "long_every_place").write_text("")
    rows = {r["file"]: r for r in R.gather(tmp_path, tmp_path / "two", ["S"])}
    assert (tmp_path / "two" / "S.counts.tsv").read_text() == "of the second pass\n"
    assert (tmp_path / "two" / "S.counts.of_the_declared_runs_places.tsv").read_text() == "of the declared run\n"
    assert (tmp_path / "two" / "S.mitochondrial_sequence.tsv").read_text() == "m\n"  # made once, beside the first list
    assert (tmp_path / "two" / "S.a.b.discordances_by_the_reads.tsv").read_text() == "d\n"  # a chosen sample's, a pair of its other assemblies
    assert rows["S.counts.tsv"]["from"] == "list_every_place/S.counts.tsv" and rows["S.counts.tsv"]["made_by"] == "the_list.py"
    assert (tmp_path / "two" / "S.counts.an_allele_a_row.tsv").read_text() == "an allele a row, of the second pass\n"
    assert rows["S.counts.an_allele_a_row.tsv"]["from"] == "list_every_place_an_allele_a_row/S.counts.tsv"
    assert rows["S.counts.an_allele_a_row.tsv"]["made_by"] == "an_allele_a_row.py" and rows["S.missing_alleles.tsv"]["copied"].startswith("no")
    assert rows["S.counts.tsv"]["sha256"] == hashlib.sha256(b"of the second pass\n").hexdigest() and rows["S.counts.tsv"]["bytes"] == 19
    assert rows["S.where.tsv"]["copied"].startswith("no") and "S.discordances_by_the_reads.tsv" not in rows
    assert rows["S.listed_places_by_hprcs_calls.counts.tsv"]["from"] == "call_sets/S.listed_places_by_hprcs_calls.counts.tsv"
    assert rows["S.listed_places_by_hprcs_calls.counts.tsv"]["made_by"] == "hprcs_call_sets.py count" and rows["S.other_call_sets.fetch.tsv"]["copied"].startswith("no")
    (w / "nanopore" / "S.nanopore_beside_hifi.tsv").write_text("x\t/" + "Users" + "/someone/file\n")
    with pytest.raises(SystemExit, match="a local path"):
        R.gather(tmp_path, tmp_path / "three", ["S"])


def test_the_witnesses_of_a_wrong_base_are_counted_step_by_step():
    S = load("wrong_bases_by_their_support")
    parents, others = "the parents' reads {}: of 8 k-mers ...", "the other assemblies {}: of 8 k-mers, verkko holds 0, hifiasm holds 0"
    base = {"class": "BASE_ERROR", "listed": "yes", "a_change_in_part_of_the_cells": "no", "run": "long", "contig": "c", "start": "100", "end": "180",
            "found_by": "short and long reads together", "where": "none of these", "size_of_its_sequence": "10 Mb or more",
            "bases_to_the_end_of_its_sequence": "5000000", "the_parents_reads_there": parents.format("do not hold them"),
            "the_other_assemblies_there": others.format("do not hold them"), "hprc_flagger_calls_there": "", "hprc_nucflag_calls_there": ""}
    rows = [dict(base, id="a", group="g1"),
            dict(base, id="b", group="g2", where="satellite: HSat3"),
            dict(base, id="c", group="g3", size_of_its_sequence="under 1 Mb", bases_to_the_end_of_its_sequence="900"),
            dict(base, id="d", group="g4", the_parents_reads_there=parents.format("hold some")),
            dict(base, id="e", group="g5", the_other_assemblies_there=""),  # the sample has the witness, this place was not asked
            dict(base, id="f", group="g5", hprc_nucflag_calls_there="misjoin"),
            dict(base, id="g", **{"class": "MISSING_ALLELE"}),
            dict(base, id="h", listed="no: the scored run has this place, and it is listed there")]
    listed = pd.DataFrame(rows).fillna("")
    evidence = pd.DataFrame({"run": "long", "id": list("abcdef"), "long_reads_over_the_place": ["30", "20", "9", "25", "25", "12"],
                             "reading_the_releases_sequence": ["0", "1", "0", "2", "0", "1"]})
    corrections = pd.DataFrame({"run": "long", "id": ["a", "a", "b", "c", "d", "e", "f"],
                                "how_many": ["nearly all", "nearly all", "nearly all", "nearly all", "nearly all", "nearly all", "about half or fewer"]})
    p = S.places("S", listed, evidence, corrections)
    assert list(p["id"]) == list("abcdef")  # a wrong base that is listed: no allele, no row that is left out
    assert list(p["passes_every_step_the_sample_has_a_witness_for"]) == ["yes", "no", "no", "no", "no", "no"]
    assert list(p["the_parents_reads"])[3] == "hold some" and list(p["the_other_assemblies"])[4] == "" and list(p["others"])[4] == "no"
    c = S.counts(p).set_index("step")
    assert list(c.index) == [s for s, _ in S.STEPS] and list(c["places"]) == [6, 5, 4, 3, 2, 1]
    assert c.at["listed", "groups"] == 5 and c.at["listed", "no_long_read_holds_the_releases_sequence"] == 3 and c.at["listed", "two_or_more_do"] == 1
    assert c.at["listed", "within_10_kb_of_the_end_of_their_sequence"] == 1 and c.at["listed", "at_a_nucflag_call_and_no_flagger_call"] == 1
    assert c.at["agree", "positions_at_which_nearly_all_long_reads_hold_another_version"] == 2 and c.at["agree", "at_no_call_of_hprc"] == 1
    # a sample without annotation, parents, other assemblies or HPRC's calls skips those steps, and the table says so
    bare = listed.assign(where=S.NOT_LOOKED, the_parents_reads_there=S.NOT_LOOKED, the_other_assemblies_there=S.NOT_LOOKED,
                         hprc_flagger_calls_there=S.NOT_LOOKED, hprc_nucflag_calls_there=S.NOT_LOOKED)
    q = S.places("S", bare, evidence, corrections)
    k = S.counts(q).set_index("step")
    assert list(k["witness"]) == ["asked", S.NO_WITNESS, "asked", S.NO_WITNESS, S.NO_WITNESS, "asked"]
    assert k.at["large", "places"] == 5 and k.at["agree", "places"] == 4 and pd.isna(k.at["ordinary", "places"]) and pd.isna(k.at["agree", "at_no_call_of_hprc"])
    assert list(q["passes_every_step_the_sample_has_a_witness_for"]) == ["yes", "yes", "no", "yes", "yes", "no"]


def test_the_long_reads_are_counted_at_every_place_that_a_run_asked():
    R = load("reads_at_every_place_asked")
    assert R.longest_run("ACGTTTTTTTTA") == 8 and R.longest_run("acgt") == 1 and R.longest_run("") == 0
    assert R.others({"unread_kmers": 10, "held_by_verkko": 9, "held_by_hifiasm": 8}) == "hold them"
    assert R.others({"unread_kmers": 10, "held_by_verkko": 0, "held_by_hifiasm": 2}) == "do not hold them"
    assert R.others({"unread_kmers": 10, "held_by_verkko": 10, "held_by_hifiasm": 0}) == "hold some, or one does and one does not"
    assert R.others({"unread_kmers": 10}) == ""
    points = pd.DataFrame({"name": ["run0", "run1", "run2", "cn0"], "contig": "c", "start": [100, 300, 500, 700], "end": [160, 360, 560, 9000],
                           "kmers": [10, 8, 6, 0], "kmers_carried": [10, 0, 6, 0], "long_read_kmers": ["carried", "not_carried", "carried", "unclear"]})
    asked = R.places("S", points, "https://somewhere/reads.bam")
    assert list(asked["id"]) == ["run0", "run1", "run2"]  # the runs of unread k-mers, not the copy-number losses of the same table
    sheet = load("evidence_sheet")
    assert set(asked["class"]) <= set(sheet.BASES) and set(asked["run"]) == {"long"} and set(asked["long_read_alignment"]) == {"https://somewhere/reads.bam"}
    evidence = pd.DataFrame({"id": ["run0", "run1"], "long_reads_over_the_place": [30, 20], "reading_the_releases_sequence": [15, 0], "reading_something_else": [15, 20],
                             "compared_where": [R.POSITIONS, R.POSITIONS], "positions_that_differ": ["at 131 ...", "at 331 ..."]})
    witness = pd.DataFrame({"name": ["run0", "run1", "run2"], "unread_kmers": [10, 8, 6], "the_parents_reads": ["do not hold them", "do not hold them", "hold them"],
                            "held_by_verkko": [0, 0, 6], "held_by_hifiasm": [10, 0, 6]})
    t = R.table("S", points, evidence, witness, lambda contig, start, end: "ACGT" * 3 + ("A" * 9 if start == 500 else "CG"))
    assert list(t["name"]) == ["run0", "run1", "run2"] and list(t["share_holding_the_releases_sequence"])[:2] == [0.5, 0.0]
    assert list(t["a_run_of_8_or_more_of_one_base"]) == ["no", "no", "yes"] and list(t["the_other_assemblies"]) == [
        "hold some, or one does and one does not", "do not hold them", "hold them"]
    assert pd.isna(t["long_reads_over_the_place"].iloc[2])  # the reads of this place were not fetched: no count, and no share
    g = R.by_group(t)
    every = g[(g["the_parents_reads"] == "every") & (g["a_run_of_8_or_more_of_one_base"] == "every")].set_index("the_run_with_long_reads_said")
    assert every.at["carried", "places"] == 2 and every.at["carried", "with_reads_counted"] == 1 and every.at["carried", "between_a_quarter_and_three_quarters_do"] == 1
    assert every.at["not_carried", "a_quarter_or_fewer_do"] == 1 and every.at["not_carried", "the_other_assemblies_do_not_hold_them"] == 1
    assert len(g) == len(g.drop_duplicates(R.BY))


def test_a_remote_read_that_does_not_move_after_a_sleep_is_stopped_and_one_that_waits_for_the_drive_is_not():
    W = load("stalled_remote_reads")
    ps = {1: (0, "0:00.01", "launchd"), 10: (1, "0:01.00", "the session"),
          11: (10, "0:00.00", "bash -o pipefail -c samtools view -h https://x/y.bam | awk"), 12: (11, "0:24.25", "samtools view -h -M -L r.bed https://x/y.bam"),
          13: (10, "0:02.00", "samtools view local.bam"), 20: (1, "0:01.00", "another session"), 21: (20, "0:03.00", "samtools view https://x/z.bam")}
    assert W.descends(12, 10, ps) and not W.descends(21, 10, ps)
    state, stop = W.look({}, ps, 10, 0.0, False, 300, 2700)
    assert set(state) == {12} and not stop  # the read itself: not the shell that holds its command line, a local read, or another session's
    state, stop = W.look(state, ps, 10, 2640.0, False, 300, 2700)
    assert not stop  # 44 minutes without a sleep: it may be waiting for the drive, and is waited for
    assert W.look(state, ps, 10, 2700.0, False, 300, 2700)[1] == [12]
    state, stop = W.look(state, ps, 10, 2650.0, True, 300, 2700)  # the machine slept: the read's time starts again, with the short bound
    assert not stop and state[12]["slept"] and not W.look(state, ps, 10, 2650.0 + 240, False, 300, 2700)[1]
    assert W.look(state, ps, 10, 2650.0 + 300, False, 300, 2700)[1] == [12]
    moved = dict(ps) | {12: (11, "0:24.80", ps[12][2])}
    state, stop = W.look(state, moved, 10, 2650.0 + 290, False, 300, 2700)
    assert not stop and not state[12]["slept"]  # it moved after the wake: an ordinary read again


def test_the_table_of_what_part_of_the_long_reads_hold_says_what_each_position_is_taken_for():
    R, sheet = load("reads_at_every_place_asked"), load("evidence_sheet")
    assert R.longest_repeat("ACACACACACACAC") == (14, 2) and R.longest_repeat("ACGTTGCA") == (0, 0) and R.longest_repeat("TTAGGGTTAGGGTTAGGG")[1] == 6
    assert R.around("CG" + "A" * 9 + "CGT") == R.RUN_OF_ONE and R.around("GT" + "AC" * 7) == R.REPEAT and R.around("ACGTTGCAGGCT") == R.NEITHER
    # telomere repeats first, by the list's own rule: a third or more of the stretch
    assert R.around("TTAGGG" * 6 + "A" * 9) == R.TELOMERE == load("the_list").TELOMERE_REPEATS and R.around("CCCTAA" + "ACGTTGCAGGCTAAGTCCATGG") == R.NEITHER
    assert R.telomere_share("ccctaa" * 5 + "ACGT" * 15) == load("the_list").telomere_share("ccctaa" * 5 + "ACGT" * 15) == 1 / 3 and R.K == 31
    assert [R.how_they_differ(x) for x in (["another base"], ["no base"], ["another base", "more bases before it"], [])] == [R.ONE_BASE, R.A_NUMBER, R.BOTH, R.NOWHERE]
    # what a position is taken for: by the reads there, the parents' reads, and how the reads differ; a sample without parents has no such witness
    assert R.taken_for("another base", 30, "do not hold them") == R.A_BASE == R.taken_for("another base", 10, "")
    assert R.taken_for("another base", 9, "do not hold them") == R.TOO_FEW and R.taken_for("no base", 30, "do not hold them") == R.A_LENGTH
    assert R.taken_for("another base", 30, "hold them") == R.INHERITED == R.taken_for("more bases before it", 30, "hold some")
    # the release's version in a quarter or fewer of the long reads, and one other version in over three quarters: but for those few
    # reads a wrong base of the list, whatever the kind of change; with the others split between versions it stays what it was
    assert R.taken_for("another base", 34, "do not hold them", 2 / 34, True) == R.A_FEW == R.taken_for("no base", 34, "", 0.25, True)
    assert R.taken_for("another base", 34, "do not hold them", 0.2, False) == R.A_BASE and R.taken_for("another base", 34, "do not hold them", 0.3, True) == R.A_BASE
    assert R.taken_for("another base", 34, "hold them", 0.05, True) == R.INHERITED and R.taken_for("another base", 9, "", 0.0, True) == R.TOO_FEW
    ref = "ACGTACGGTCAGTCCATGACGTTAGCATGCAAGTCCGATA"

    def read(name: str, other: dict, mapq: int = 60) -> dict:
        return {"name": name, "strand": "+", "mapq": mapq, "supplementary": False, "cells": {p: other.get(p, ".") for p in range(len(ref))}, "ins": {},
                "clips": [], "start": 0, "end": len(ref)}

    split = [read(f"runA/{i}/ccs", {}) for i in range(4)] + [read(f"runB/{i}/ccs", {}, mapq=3) for i in range(3)] + \
            [read(f"runA/{10 + i}/ccs", {15: "T"}) for i in range(3)] + [read(f"runB/{10 + i}/ccs", {15: "T"}) for i in range(3)]
    shorter = [read(f"runA/{i}/ccs", {}) for i in range(8)] + [read(f"runB/{i}/ccs", {20: "-"}) for i in range(6)]
    few = [read(f"runA/{i}/ccs", {}) for i in range(3)] + [read(f"runB/{i}/ccs", {15: "G"}) for i in range(3)]
    lone = [read(f"runA/{i}/ccs", {}) for i in range(2)] + [read(f"runB/{i}/ccs", {15: "T"}) for i in range(14)]
    reads = {"c1": split, "c2": shorter, "c3": split, "c4": few, "c5": split, "c6": lone}
    t = pd.DataFrame({"name": ["run0", "run1", "run2", "run3", "run4", "run5"], "contig": ["c1", "c2", "c3", "c4", "c5", "c6"], "start": 10, "end": 22, "unread_kmers": 8,
                      "the_run_with_long_reads_said": ["carried", "carried", "carried", "carried", "not_carried", "carried"],
                      "around_it": [R.NEITHER, R.RUN_OF_ONE, R.NEITHER, R.NEITHER, R.NEITHER, R.NEITHER],
                      "the_parents_reads": ["do not hold them", "do not hold them", "hold them", "do not hold them", "do not hold them", "do not hold them"],
                      "the_other_assemblies": ["do not hold them", "hold them", "", "", "", ""]})
    h, by_run = R.held_by_part("S", t, lambda contig, start, end: (0, ref, reads[contig]), sheet)
    assert list(h["place"]) == ["run0", "run1", "run2", "run3", "run5"]  # a place that the run does not call carried is no row
    f = h.iloc[4]  # two long reads of sixteen hold the release's base: carried by the run's rule, and a wrong base but for those two
    assert (f["long_reads_with_the_releases"], f["long_reads_with_the_other"], f["what_it_is_taken_for"]) == (2, 14, R.A_FEW) and f["of_the_long_reads"].startswith("a quarter or fewer")
    h = h.iloc[:4]
    a = h.iloc[0]
    assert (a["position"], a["change"], a["the_release_has"], a["part_of_the_long_reads_have"]) == (16, "another base", ref[15], "T")
    assert (a["long_reads_with_the_releases"], a["long_reads_with_the_other"], a["long_reads_there"], a["share_with_the_releases"]) == (7, 6, 13, 0.538)
    assert a["placed_with_mapping_quality_20_or_more"] == 10 and a["of_the_long_reads"].startswith("more than a quarter")
    assert list(h["what_it_is_taken_for"]) == [R.A_BASE, R.A_LENGTH, R.INHERITED, R.TOO_FEW] and h.iloc[1]["change"] == "no base"
    # the reads of each sequencing run, for the bases that part of the cells carry
    assert by_run.set_index("sequencing_run")[["long_reads_with_the_releases_base", "with_the_other_base"]].to_dict("index") == {
        "runA": {"long_reads_with_the_releases_base": 4, "with_the_other_base": 3}, "runB": {"long_reads_with_the_releases_base": 3, "with_the_other_base": 3}}
    c = R.held_counts(h)
    top = c[(c["of_the_long_reads"] == "every") & (c["around_it"] == "every")].set_index("what_it_is_taken_for")
    assert top.at[R.A_BASE, "positions"] == 1 and top.at[R.A_BASE, "most_reads_placed_with_mapping_quality_20_or_more"] == 0 and top.at[R.A_LENGTH, "the_other_assemblies_hold_them"] == 1
    assert len(R.held_counts(h.iloc[:0])) == 0


def test_a_sample_without_parents_has_its_other_assemblies_said_and_nothing_of_parents(tmp_path):
    L = load("the_list")
    (tmp_path / "S").mkdir()
    w = _sample(tmp_path / "S")
    # the witness table of such a sample, as parents_as_a_witness.py writes it from the scan of the two other assemblies
    pd.DataFrame([["S", "run0", "S#1#a", 6000, 6080, 10, "", "", "", "", "", "not_carried", 9, 0, 1]],
                 columns=["sample", "name", "contig", "start", "end", "unread_kmers", "in_the_mothers_reads", "in_the_fathers_reads", "in_a_parents_reads",
                          "share_in_a_parents_reads", "the_parents_reads", "what_the_long_reads_said", "long_reads_over_the_place", "held_by_verkko",
                          "held_by_hifiasm"]).to_csv(w / "witness.tsv", sep="\t", index=False)
    t = L.the_list("S", w, witness=w / "witness.tsv")
    r = t[(t["run"] == "long") & (t["contig"] == "S#1#a") & (t["start"] == 6000)].iloc[0]
    assert r["the_parents_reads_there"] == "" and r["the_other_assemblies_there"] == "the other assemblies do not hold them: of 10 k-mers, verkko holds 0, hifiasm holds 1"
    t["hprc_flagger_calls_there"] = t["hprc_nucflag_calls_there"] = L.NOT_LOOKED  # as the script's main fills them when HPRC's calls are not given
    t["card"] = ""
    c = L.counts(t)
    assert c.filter(like="places_where_the_parents_reads").isna().all().all()  # nothing is counted of parents that the sample does not have
    assert c.filter(like="places_where_the_other_assemblies_do_not_hold_them").notna().any().any()


def test_a_labelled_allele_is_listed_where_no_long_read_holds_the_releases_sequence(tmp_path):
    L = load("the_list")
    (tmp_path / "S").mkdir()
    w = _sample(tmp_path / "S")
    assert L.HOLD_IT[2] == "nearly all do"
    before = L.the_list("S", w)
    cp3 = before[(before["run"] == "short") & (before["id"] == "cp3")].iloc[0]  # labelled, and about half of the long reads at the place hold it
    assert (cp3["a_change_in_part_of_the_cells"], cp3["listed"], cp3["group"]) == ("yes", "yes", "")
    places = pd.read_csv(w / "adjudication" / "placements.tsv", sep="\t")
    at = places["id"] == "cp3"
    # nearly all long reads hold the allele, and one holds the release's sequence: a change that most of the cells carry, beside the list still
    places.loc[at, ["long_reads_hold_the_allele", "long_reads_hold_the_release", "long_read_group"]] = [17, 1, "nearly all do"]
    places.to_csv(w / "adjudication" / "placements.tsv", sep="\t", index=False)
    most = L.the_list("S", w)
    cp3 = most[(most["run"] == "short") & (most["id"] == "cp3")].iloc[0]
    assert (cp3["a_change_in_part_of_the_cells"], cp3["listed"], cp3["group"]) == ("yes", "yes", "") and cp3["the_long_reads_here"].endswith("17 hold the allele and 1 the release's sequence")
    # the same with no long read for the release's sequence: the release's own long reads do not bear it out, and the place is listed
    places.loc[at, ["long_reads_hold_the_allele", "long_reads_hold_the_release", "long_read_group"]] = [17, 0, "nearly all do"]
    places.to_csv(w / "adjudication" / "placements.tsv", sep="\t", index=False)
    after = L.the_list("S", w)
    cp3 = after[(after["run"] == "short") & (after["id"] == "cp3")].iloc[0]
    assert (cp3["a_change_in_part_of_the_cells"], cp3["listed"], cp3["in_plain_words"]) == ("no", "yes", L.LABELLED_BUT_HELD) and cp3["group"] != ""
    # its twin, at which no long read holds the allele, stays what it was; and nothing else of the list changes
    cp4 = after[(after["run"] == "short") & (after["id"] == "cp4")].iloc[0]
    assert cp4["a_change_in_part_of_the_cells"] == "yes" and cp4["listed"].startswith("no: at this place no long read holds the allele")
    same = [c for c in before.columns if c not in ("the_long_reads_here", "group")]
    others = lambda t: t[~((t["run"] == "short") & (t["id"] == "cp3"))][same].reset_index(drop=True)  # noqa: E731
    assert others(before).equals(others(after))


def test_the_listed_places_are_set_beside_every_run_of_hprcs_calls(tmp_path):
    H = load("hprcs_call_sets")
    # the bucket's listing: one file of a Flagger run, two of a NucFlag run; the other tracks and files of a folder are left
    flagger = [f"{v}_{r}/S.{r}.hmm_flagger_{v}_prediction.{track}bed" for v in ("v1.2.0", "v1.2.1") for r in ("hifi", "ont")
               for track in ("", "canonical.no_Hap.", "canonical.no_Hap.hap1.", "conservative.canonical.no_Hap.")]
    nucflag = ([f"v1.0.0-a2_{r}/S_{h}_NucFlag_v1.0.0-a2_{r}{end}" for r in ("hifi", "ont") for h in ("mat", "pat") for end in (".bed", ".bed.md5", "_qv.bed")]
               + [f"v0.3.3_hifi/S_{h}_hprc_r2_{issue}.nucflag.bed" for h in ("mat", "pat") for issue in ("v1.0.1", "v1.0.2")])
    there = {"Flagger": [{"key": k, "bytes": 10, "last_modified": "2026-11-20T01:00:00.000Z", "etag": "e"} for k in flagger],
             "NucFlag": [{"key": k, "bytes": 10, "last_modified": "2026-02-11T05:00:00.000Z", "etag": "e"} for k in nucflag]}
    rows = H.pick("S", there)
    assert [r["run"] for r in rows] == ["flagger_v1.2.0_hifi", "flagger_v1.2.0_nanopore", "flagger_v1.2.1_hifi", "flagger_v1.2.1_nanopore",
                                        "nucflag_v1.0.0-a2_hifi", "nucflag_v1.0.0-a2_hifi", "nucflag_v1.0.0-a2_nanopore", "nucflag_v1.0.0-a2_nanopore",
                                        "nucflag_v0.3.3_hifi_reissued", "nucflag_v0.3.3_hifi_reissued"]
    assert rows[0]["file"] == "S.hifi.hmm_flagger_v1.2.0_prediction.canonical.no_Hap.bed" and rows[0]["haplotype"] == "both"
    assert rows[4]["path_under_DATA"] == "hprc_r2/S/qc_other_runs/nucflag_v1.0.0-a2_hifi/mat/S_mat_NucFlag_v1.0.0-a2_hifi.bed"  # a file in a folder of its own
    assert rows[4]["url"].endswith("/S/hprc_r2/assembly_qc/nucflag/v1.0.0-a2_hifi/S_mat_NucFlag_v1.0.0-a2_hifi.bed") and rows[8]["file"] == "S_mat_hprc_r2_v1.0.2.nucflag.bed"
    with pytest.raises(SystemExit):  # a run whose files are not as expected is not guessed at
        H.pick("S", {**there, "NucFlag": there["NucFlag"][1:]})
    one = tmp_path / "one.bed"
    one.write_text("abc\n")
    assert H.as_listed(one, {"bytes_listed": 4, "etag_of_the_server": "0bee89b07a248e27c83fc3d5951213c1"}) == (4, "0bee89b07a248e27c83fc3d5951213c1", True, "True")
    assert H.as_listed(one, {"bytes_listed": 5, "etag_of_the_server": "0bee89b07a248e27c83fc3d5951213c1-2"})[2:] == (False, "the bucket holds no md5 of it")

    # a list of seven rows, five of them listed; the two runs that the list compared, and the six other tracks
    cols = ["sample", "run", "id", "class", "event", "role", "contig", "start", "end", "bases_of_its_sequence", "listed", "a_change_in_part_of_the_cells",
            "hprc_flagger_calls_there", "hprc_nucflag_calls_there"]
    listed = [["S", "long", "w1", "BASE_ERROR", "", "locus", "c1", 1000, 1040, 100000, "yes", "no", "", ""],
              ["S", "long", "w2", "BASE_ERROR", "", "locus", "c1", 5000, 5031, 100000, "yes", "no", "", "MISJOIN"],
              ["S", "long", "w3", "BASE_ERROR", "", "locus", "c1", 20000, 20010, 100000, "yes", "no", "", ""],
              ["S", "short", "a1", "MISSING_ALLELE", "allele 1", "locus", "c1", 30000, 30001, 100000, "yes", "no", "", ""],
              ["S", "short", "a2", "MISSING_ALLELE", "allele 1", "twin", "c2", 500, 501, 9000, "yes", "no", "", ""],
              ["S", "short", "h1", "MISSING_HAPLOTYPE", "haplotype at c1:40000", "locus", "c1", 40000, 45000, 100000, "yes", "no", "Col", ""],
              ["S", "short", "a3", "MISSING_ALLELE", "allele 2", "locus", "c1", 60000, 60001, 100000, "no: at this place no long read holds the allele", "no", "", ""],
              ["S", "short", "a4", "MISSING_ALLELE", "allele 3", "locus", "c1", 70000, 70001, 100000, "yes", "yes", "", ""]]
    pd.DataFrame(listed, columns=cols).to_csv(tmp_path / "S.list.tsv", sep="\t", index=False)
    cor = [["long", "w1", "more bases before it", "", "A", ""], ["long", "w2", "another base", "G", "C", ""], ["long", "w3", "no base", "AA", "", ""],
           ["short", "a1", "another base", "G", "C", ""], ["long", "w9", "no base", "A", "", "long:w1; short:zz"]]
    pd.DataFrame(cor, columns=["run", "id", "change", "the_release_has", "the_reads_have", "also_named_by"]).to_csv(tmp_path / "S.corrections.tsv", sep="\t", index=False)
    pd.DataFrame([["long", "w1", "yes"], ["long", "w2", "no"], ["long", "w3", "yes"]],
                 columns=["run", "id", "passes_every_step_the_sample_has_a_witness_for"]).to_csv(tmp_path / "S.support.tsv", sep="\t", index=False)

    def bed(path: Path, calls: list, head: str = "") -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(head + "".join(f"{c}\t{s}\t{e}\t{lab}\t0\t.\n" for c, s, e, lab in calls))

    qc, others = tmp_path / "qc", tmp_path / "qc_other_runs"
    bed(qc / "S.hmm_flagger_v1.2.0_prediction.conservative.canonical.no_Hap.hap1.bed", [("c1", 900, 1100, "NNN"), ("c1", 39000, 50000, "Col")], 'track name="x"\n')
    bed(qc / "S.hmm_flagger_v1.2.0_prediction.conservative.canonical.no_Hap.hap2.bed", [("c2", 8000, 8100, "Dup")], 'track name="x"\n')
    older = [("c1", 4001, 9001, "MISJOIN"), ("c1", 80001, 80101, "HET")]
    bed(qc / "S_mat_hprc_r2_v1.0.1.nucflag.bed", older)
    bed(qc / "S_pat_hprc_r2_v1.0.1.nucflag.bed", [("c2", 7001, 7101, "COLLAPSE_VAR")])
    for run in H.OTHERS:
        for n in range(run.files):
            bed(others / run.key / ("both" if run.files == 1 else ("mat", "pat")[n]) / f"S.{n}.bed", [("c1", 90000, 90010, "NNN" if run.tool == "Flagger" else "scaffold")])
    newer = [("c1", 0, 100000, "correct"), ("c1", 5030, 5031, "mismatch"), ("c1", 20035, 20037, "deletion"), ("c1", 29999, 30000, "het_mismap")]
    bed(others / "nucflag_v1.0.0-a2_hifi" / "mat" / "S.0.bed", newer, "#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\n")
    bed(others / H.REISSUED.key / "mat" / "S_mat_hprc_r2_v1.0.2.nucflag.bed", [(c, s - 1, e - 1, lab) for c, s, e, lab in older])  # every call one base down
    bed(others / H.REISSUED.key / "pat" / "S_pat_hprc_r2_v1.0.2.nucflag.bed", [("c2", 7000, 7100, "COLLAPSE_VAR")])
    out = tmp_path / "out"
    out.mkdir()
    H.count("S", tmp_path / "S.list.tsv", tmp_path / "S.corrections.tsv", qc, others, out, tmp_path / "S.support.tsv")

    def table(name: str) -> pd.DataFrame:
        return pd.read_csv(out / f"S.listed_places_by_hprcs_calls{name}.tsv", sep="\t", keep_default_na=False)

    rows = table("").set_index("id")
    assert list(rows.index) == ["w1", "w2", "w3", "a1", "a2", "h1"]  # the listed places alone, not an allele that part of the cells carry
    # a run of N, and what NucFlag v1.0.0-a2 finds correct, are no call; a place with one correction of one base, named by another row as well
    assert (rows.at["w1", "whose_calls_within_30_bases"], rows.at["w1", "kind_of_change"], rows.at["w1", "corrections"]) == (H.NONE, H.ONE_BASE, 2)
    # a call of thousands of bases in a run that the list compared, and a call of one base in another run on the base itself
    assert rows.at["w2", "calls_as_listed"] == "nucflag_v0.3.3_hifi: MISJOIN; nucflag_v1.0.0-a2_hifi: mismatch"
    assert (rows.at["w2", "whose_calls_as_listed"], int(rows.at["w2", "bases_of_the_shortest_call_as_listed"]), rows.at["w2", "kind_of_change"]) == (H.TWO, 1, H.EXCHANGED)
    # a call 25 bases after the row's end: at the place by the widest rule alone
    assert [rows.at["w3", f"whose_calls_{r}"] for r in ("as_listed", "within_1_base", "within_30_bases")] == [H.NONE, H.NONE, H.ONLY_OTHERS]
    assert rows.at["w3", "kind_of_change"] == H.MORE_BASES and rows.at["w3", "passes_every_step_of_support"] == "yes" and rows.at["a1", "passes_every_step_of_support"] == ""
    # an allele whose row lies on the base after the base in question: the call of one base is missed as listed, and is a possibly heterozygous site
    assert [rows.at["a1", f"whose_calls_{r}"] for r in ("as_listed", "within_1_base")] == [H.NONE, H.ONLY_OTHERS]
    assert rows.at["a1", "their_labels_within_1_base"] == H.HET_ALONE and rows.at["a2", "kind_of_change"] == H.NOT_WRITTEN and rows.at["h1", "kind_of_change"] == ""
    assert (rows.at["h1", "whose_calls_as_listed"], int(rows.at["h1", "bases_of_the_shortest_call_as_listed"])) == (H.TWO, 11000) and rows.at["w1", "bases_of_the_shortest_call_as_listed"] == ""

    c = table(".counts").set_index(["class", "of_them", "rule"])
    alleles = c.loc[("MISSING_ALLELE", H.EVERY_ONE, "within 1 base")]  # two places, one finding: at a call when one of its places is
    assert (alleles["places"], alleles["places_at_no_call"], alleles["findings"], alleles["findings_at_a_call_of_other_runs_only"], alleles["findings_at_no_call"]) == (2, 1, 1, 1, 0)
    assert (alleles["findings_at_a_possibly_het_label_alone"], alleles["findings_at_a_label_counted_as_an_error"], alleles["findings_at_a_call_of_at_most_1_kb"]) == (1, 0, 1)
    assert c.loc[("MISSING_ALLELE", H.EVERY_ONE, "as listed"), "findings_at_no_call"] == 1
    wrong = c.loc[("BASE_ERROR", H.EVERY_ONE, "within 30 bases")]
    assert (wrong["places"], wrong["places_at_a_call_of_the_two_runs_compared"], wrong["places_at_a_call_of_other_runs_only"], wrong["places_at_no_call"]) == (3, 1, 1, 1)
    assert (wrong["places_at_a_label_counted_as_an_error"], wrong["places_at_a_call_of_at_most_1_kb"]) == (2, 2)
    best = c.loc[("BASE_ERROR", H.BEST, "within 30 bases")]
    assert (best["places"], best["places_at_a_call_of_other_runs_only"], best["places_at_no_call"]) == (2, 1, 1)
    assert c.loc[("every class", H.EVERY_ONE, "as listed"), ["places", "findings"]].tolist() == [6, 5]

    k = table(".by_kind_of_change").set_index(["class", "of_them", "rule", "kind_of_change"])
    assert k.loc[("BASE_ERROR", H.EVERY_ONE, "within 30 bases", H.ONE_BASE), ["places", "places_at_no_call"]].tolist() == [1, 1]
    assert k.loc[("BASE_ERROR", H.EVERY_ONE, "within 30 bases", H.MORE_BASES), ["places", "places_at_a_call_of_other_runs_only", "places_at_a_call_of_at_most_1_kb"]].tolist() == [1, 1, 1]
    assert k.loc[("MISSING_ALLELE", H.EVERY_ONE, "within 1 base", H.EXCHANGED), ["places", "places_at_a_possibly_het_label_alone"]].tolist() == [1, 1]

    by = table(".by_run").set_index(["run", "rule", "class", "label"])
    assert by.loc[("nucflag_v1.0.0-a2_hifi", "within 30 bases", "every class", "any label"), ["places", "findings"]].tolist() == [3, 3]
    assert by.loc[("nucflag_v1.0.0-a2_hifi", "within 30 bases", "BASE_ERROR", "deletion"), "places"] == 1
    assert by.loc[("nucflag_v0.3.3_hifi", "as listed", "BASE_ERROR", "MISJOIN"), "compared_by_the_list"] == "yes"
    assert not (by.index.get_level_values("run") == "flagger_v1.2.1_hifi").any()  # a run with no call at a listed place has no row

    runs = table(".runs").set_index("run")  # a run of N and what is found correct are no calls of a run
    assert [int(runs.at["nucflag_v1.0.0-a2_hifi", c]) for c in ("calls", "calls_of_at_most_1_kb", "median_bases")] == [3, 3, 1]
    assert (runs.at["flagger_v1.2.1_hifi", "calls"], runs.at["flagger_v1.2.1_hifi", "median_bases"]) == (0, "")
    assert runs.at["nucflag_v0.3.3_hifi", "compared_by_the_list"] == "yes"
    assert [int(runs.at["nucflag_v0.3.3_hifi", c]) for c in ("calls", "calls_of_at_most_1_kb", "bases_of_the_longest")] == [3, 2, 5000]
    m = table(".moved").set_index(["class", "rule", "moved_by_bases"])
    # the call of thousands of bases lies at the place moved by 1,000 bases too, and the call of one base does not
    assert m.loc[("BASE_ERROR", "as listed", 0), ["places_on_their_sequence", "at_a_call_of_any_run", "at_a_call_of_at_most_1_kb"]].tolist() == [3, 1, 1]
    assert m.loc[("BASE_ERROR", "as listed", 1000), ["places_on_their_sequence", "at_a_call_of_the_two_runs_compared", "at_a_call_of_at_most_1_kb"]].tolist() == [3, 1, 0]
    assert m.loc[("BASE_ERROR", "as listed", -10000), "places_on_their_sequence"] == 1  # a place moved off its sequence is not counted

    again = pd.read_csv(out / "S.nucflag_v0.3.3_as_reissued.tsv", sep="\t").iloc[0]
    assert (again["calls_in_the_files_that_the_list_compared"], again["the_same_as_they_are"], again["the_same_when_those_compared_are_moved_one_base_down"]) == (3, 0, 3)
    assert again["listed_places_whose_labels_differ_between_the_two"] == 0

    # the list must hold, for the two runs it compared, what is read here
    t = pd.read_csv(tmp_path / "S.list.tsv", sep="\t", keep_default_na=False)
    t.loc[t["id"] == "w2", "hprc_nucflag_calls_there"] = ""
    t.to_csv(tmp_path / "S.other.tsv", sep="\t", index=False)
    with pytest.raises(SystemExit):
        H.count("S", tmp_path / "S.other.tsv", tmp_path / "S.corrections.tsv", qc, others, out)


def test_a_wrong_base_says_what_the_long_reads_of_its_sheet_hold(tmp_path):
    L = load("the_list")
    (tmp_path / "S").mkdir()
    w = _sample(tmp_path / "S")
    before = L.the_list("S", w)
    wrong = before[before["class"] == "BASE_ERROR"]
    assert len(wrong) >= 3 and (wrong["the_long_reads_here"] == "").all()  # the package's sentence alone, until the sheets are drawn
    (r1, i1), (r2, i2), (r3, i3) = list(zip(wrong["run"], wrong["id"]))[:3]
    allele = before[before["class"] == "MISSING_ALLELE"].iloc[0]
    cols = ["sample", "run", "id", "class", "long_reads_over_the_place", "reading_the_releases_sequence", "reading_something_else", "compared_where"]
    pd.DataFrame([["S", r1, i1, "BASE_ERROR", 37, 1, 36, "the positions that differ"], ["S", r2, i2, "BASE_ERROR", 9, 8, 1, "the place"],
                  ["S", allele["run"], allele["id"], "MISSING_ALLELE", 22, 1, 21, "the positions that differ"]], columns=cols).to_csv(w / "evidence.tsv", sep="\t", index=False)
    after = L.the_list("S", w, evidence=w / "evidence.tsv")
    said = after.set_index(["run", "id"])["the_long_reads_here"]
    # one long read holds the release's sequence, where the package's sentence says "in no long read"
    assert said[(r1, i1)] == "of 37 long reads over the place, 36 hold something else and 1 the release's sequence"
    assert said[(r2, i2)] == ("of 9 long reads over the place, 1 holds something else and 8 the release's sequence; "
                              "at no position do a quarter or more of them differ from the release")
    # a wrong base without a sheet says nothing, an allele says what the declared check counted, and nothing else of the list changes
    assert said[(r3, i3)] == "" and said[(allele["run"], allele["id"])] == allele["the_long_reads_here"] != ""
    same = [c for c in before.columns if c != "the_long_reads_here"]
    assert before[same].equals(after[same])


def test_the_listed_missing_alleles_are_counted_an_allele_a_row_with_the_faults_of_their_rows(tmp_path):
    M = load("missing_alleles_by_their_places")

    def here(group: str, over: int, allele: int, release: int) -> str:
        return f"{group}: of {over} long reads over the place, {allele} hold the allele and {release} the release's sequence"

    cols = ["sample", "run", "id", "class", "event", "contig", "start", "end", "listed", "a_change_in_part_of_the_cells", "the_long_reads_here"]
    no = "no: at this place no long read holds the allele"
    rows = [  # an allele at two listed places, about half each; one whose release's sequence no long read holds at one place
        ["S", "short", "a1", "MISSING_ALLELE", "allele 1", "c1", 100, 101, "yes", "no", here("about half do", 30, 14, 16)],
        ["S", "short", "a2", "MISSING_ALLELE", "allele 1", "c2", 100, 101, "yes", "no", here("about half do", 28, 15, 13)],
        ["S", "short", "b1", "MISSING_ALLELE", "allele 2", "c1", 200, 201, "yes", "no", here("nearly all do", 40, 40, 0)],
        ["S", "short", "b2", "MISSING_ALLELE", "allele 2", "c2", 200, 201, no, "no", here("no long read holds the allele", 35, 0, 35)],
        # held at one place only, where the long reads are split: nearly all hold it and three the release's sequence
        ["S", "short", "c1", "MISSING_ALLELE", "allele 3", "c1", 300, 301, "yes", "no", here("nearly all do", 33, 30, 3)],
        ["S", "short", "c2", "MISSING_ALLELE", "allele 3", "c2", 300, 301, no, "no", here("no long read holds the allele", 31, 0, 31)],
        # the same pattern at an allele that is named at one place, and listed where a minority hold it
        ["S", "short", "d1", "MISSING_ALLELE", "allele 4", "c1", 400, 401, "yes", "no", here("a minority do", 40, 4, 36)],
        # a minority at one place and one read at the other: no pattern, listed where most reads hold the release's sequence
        ["S", "short", "e1", "MISSING_ALLELE", "allele 5", "c1", 500, 501, "yes", "no", here("a minority do", 40, 5, 35)],
        ["S", "short", "e2", "MISSING_ALLELE", "allele 5", "c2", 500, 501, "no: too few long reads at this place to say", "no", here("too few reads to say", 3, 1, 2)],
        # an allele that part of the cells carry is beside the list, and a wrong base is no allele
        ["S", "short", "f1", "MISSING_ALLELE", "allele 6", "c1", 600, 601, "yes", "yes", here("about half do", 30, 14, 16)],
        ["S", "long", "w1", "BASE_ERROR", "", "c1", 700, 740, "yes", "no", ""]]
    t = pd.DataFrame(rows, columns=cols)
    a = M.places_of_alleles(t)
    alleles = M.by_allele(a).set_index("allele")
    assert list(alleles.index) == ["allele 1", "allele 2", "allele 3", "allele 4", "allele 5"]
    assert alleles["what_its_places_show"].tolist() == ["", M.NONE_FOR_THE_RELEASE, M.SPLIT, M.SPLIT, ""]
    assert alleles.at["allele 3", "its_places"] == "c1:301-301; c2:301-301" and alleles.at["allele 3", "holding_the_allele"] == "30; 0" and alleles.at["allele 3", "listed_there"] == "yes; no"
    assert alleles["listed_only_where_a_minority_of_the_long_reads_hold_it"].tolist() == ["no", "no", "no", "yes", "yes"]
    assert alleles["more_long_reads_hold_the_releases_sequence_at_every_listed_place"].tolist() == ["no", "no", "no", "yes", "yes"]
    # where an exchanged base lies by its row: a correction counts from 1, a row from 0
    cor = pd.DataFrame([["short", "a1", "MISSING_ALLELE", "c1", 101, "another base"], ["short", "a2", "MISSING_ALLELE", "c2", 100, "another base"],
                        ["short", "b1", "MISSING_ALLELE", "c1", 202, "another base"], ["short", "c1", "MISSING_ALLELE", "c1", 310, "another base"],
                        ["short", "c1", "MISSING_ALLELE", "c1", 301, "no base"], ["short", "b2", "MISSING_ALLELE", "c2", 201, "another base"],
                        ["long", "w1", "BASE_ERROR", "c1", 720, "another base"]], columns=["run", "id", "class", "contig", "position", "change"])
    bases = M.where_the_base_lies(a, cor)
    assert (bases[M.INSIDE], bases[M.BEFORE], bases[M.AT_END], bases[M.FURTHER]) == (1, 1, 1, 1)  # a place that is not listed, and a wrong base, are not counted
    c = M.counts("S", a, M.by_allele(a), bases).set_index("what")
    # places, alleles, at two places, nearly all, about half, a minority; places with more reads for the release's sequence (14 against 16 is one); minority only
    assert c["n"].tolist()[:8] == [6, 5, 1, 2, 2, 2, 3, 2]
    assert (c.at["alleles held by long reads at one place only, where 2 or more hold the allele and 2 or more the release's sequence", "n"],
            c.at["... of them named at one place only", "n"]) == (2, 1)
    assert c.at["listed places at which nearly all long reads hold the allele, of alleles with that pattern", "n"] == 1
    assert [c.at[f"... of them with {x}", "n"] for x in ("nearly all long reads at that place holding the allele", "about half", "a minority")] == [1, 0, 1]
    assert c.at["alleles with a listed place at which nearly all long reads hold the allele and none the release's sequence", "n"] == 1
    assert c.at["exchanged bases that the sheets wrote for these places", "n"] == 4
    with pytest.raises(SystemExit):  # an allele's row that does not say what the long reads at its place hold
        M.places_of_alleles(t.assign(the_long_reads_here=""))


def test_a_fetched_call_file_is_kept_when_it_is_as_the_bucket_lists_it_and_moved_aside_when_not(tmp_path, monkeypatch):
    import hashlib

    H = load("hprcs_call_sets")
    keys = {"Flagger": [f"{v}_{r}/S.{r}.hmm_flagger_{v}_prediction.canonical.no_Hap.bed" for v in ("v1.2.0", "v1.2.1") for r in ("hifi", "ont")],
            "NucFlag": ([f"v1.0.0-a2_{r}/S_{h}_NucFlag_v1.0.0-a2_{r}.bed" for r in ("hifi", "ont") for h in ("mat", "pat")]
                        + [f"v0.3.3_hifi/S_{h}_hprc_r2_v1.0.2.nucflag.bed" for h in ("mat", "pat")])}
    sent, calls = {}, []  # what the bucket sends for an address, and the addresses asked for

    def listing(prefix: str) -> list[dict]:
        tool = "Flagger" if "hmm_flagger" in prefix else "NucFlag"
        out = []
        for k in keys[tool]:
            body = f"calls of {k}\n".encode()
            sent.setdefault(f"{H.BUCKET}/{prefix}{k}", body)
            out.append({"key": k, "bytes": len(body), "last_modified": "2026-11-20T01:00:00.000Z", "etag": hashlib.md5(body).hexdigest()})
        return out

    def curl(cmd, **_):
        calls.append(cmd[-1])
        Path(cmd[cmd.index("-o") + 1]).write_bytes(sent[cmd[-1]])
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr(H, "objects", listing)
    monkeypatch.setattr(H.subprocess, "run", curl)
    log = tmp_path / "work" / "pilot" / "S" / "logs" / "other_call_sets.fetch.tsv"
    assert H.fetch(tmp_path, ["S"], "pilot") == 0 and len(calls) == 10
    first = pd.read_csv(log, sep="\t", dtype=str)
    assert len(first) == 10 and (first["size_ok"] == "True").all() and (first["md5_is_the_etag"] == "True").all() and (first["curl"] == "0").all()
    one = tmp_path / first["path_under_DATA"][0]
    assert one.read_bytes() == sent[first["url"][0]] and list(one.parent.iterdir()) == [one]  # each file in a folder of its own
    # a second call fetches nothing, and the log keeps when each file was fetched
    first.loc[0, "fetched"] = "2026-12-22 21:22:38"
    first.to_csv(log, sep="\t", index=False)
    assert H.fetch(tmp_path, ["S"], "pilot") == 0 and len(calls) == 10
    assert pd.read_csv(log, sep="\t", dtype=str)["fetched"][0] == "2026-12-22 21:22:38"
    # a file that is no longer what the bucket lists is fetched again; where the bucket then sends other bytes too, both are moved
    # aside under names of their own, none is deleted, and the call fails
    one.write_bytes(b"x" * one.stat().st_size)
    sent[first["url"][0]] = b"y" * one.stat().st_size
    assert H.fetch(tmp_path, ["S"], "pilot") == 1 and len(calls) == 11
    kept = sorted(p.read_bytes()[:1] for p in one.parent.iterdir())
    assert not one.exists() and kept == [b"x", b"y"] and all(".not_as_listed_" in p.name for p in one.parent.iterdir())
    after = pd.read_csv(log, sep="\t", dtype=str)
    assert (after["size_ok"][0], after["md5_is_the_etag"][0]) == ("True", "False") and (after["md5_is_the_etag"][1:] == "True").all()


def _row_of_a_list(L, **given) -> dict:
    """A row as a first list's table has it, every field a text."""
    row = {c: "" for c in L.COLUMNS}
    row.update({"sample": "S", "haplotype": "1", "bases_of_its_sequence": "100000", "size_of_its_sequence": "under 1 Mb", "where": "none of these",
                "a_change_in_part_of_the_cells": "no", "listed": "yes", "found_by": L.BY_SHORT, "run": "short", "the_run_with_long_reads": "long",
                "hprc_flagger_calls_there": L.NOT_LOOKED, "hprc_nucflag_calls_there": L.NOT_LOOKED, "score": "1.0"})
    row.update({k: str(v) for k, v in given.items()})
    start, end = int(row["start"]), int(row["end"])
    row.update({"bases": str(end - start), "bases_to_the_end_of_its_sequence": str(min(start, 100000 - end)),
                "place_for_a_genome_browser": f"{row['contig']}:{max(1, start - 49)}-{end + 50}"})
    return row


def _a_first_list(L, A):
    """Ten alleles and four wrong bases as a first list has them, and the positions that its sheets wrote."""
    def here(group: str, over: int, allele: int, release: int) -> str:
        return f"{group}: of {over} long reads over the place, {allele} hold the allele and {release} the release's sequence"

    def allele(i, n, contig, start, end, said, role="locus", listed="yes", cells="no"):
        return _row_of_a_list(L, id=i, contig=contig, start=start, end=end, role=role, event=f"allele {n}", allele=n, listed=listed,
                              a_change_in_part_of_the_cells=cells, in_plain_words=L.PLAIN["MISSING_ALLELE"], the_long_reads_here=said,
                              **{"class": "MISSING_ALLELE"})

    def wrong(i, start, end):
        return _row_of_a_list(L, id=i, contig="c1", start=start, end=end, run="long", found_by=L.BY_BOTH, in_plain_words=L.PLAIN["BASE_ERROR"],
                              **{"class": "BASE_ERROR"})

    none, few = L.NOT_HERE["no long read holds the allele"], L.NOT_HERE["too few reads to say"]
    rows = [  # 1: about half at two places, one read more for the allele on the twin
        allele("a1", 1, "c1", 100, 101, here("about half do", 30, 14, 16)), allele("a2", 1, "c2", 100, 101, here("about half do", 28, 15, 13), role="twin"),
        # 2: nearly all and none for the release's sequence at one place, no long read at the other
        allele("b1", 2, "c1", 200, 201, here("nearly all do", 40, 40, 0)), allele("b2", 2, "c2", 200, 201, here("no long read holds the allele", 35, 0, 35), role="twin", listed=none),
        # 3 and 4: the pattern, at an allele named at two places and at one named at one
        allele("c1", 3, "c1", 300, 301, here("nearly all do", 33, 30, 3)), allele("c2", 3, "c2", 300, 301, here("no long read holds the allele", 31, 0, 31), role="twin", listed=none),
        allele("d1", 4, "c1", 400, 401, here("a minority do", 40, 4, 36)),
        # 5: a minority at one place and one read at a place with too few to say: no pattern, and listed only where a minority hold it
        allele("e1", 5, "c1", 500, 501, here("a minority do", 40, 5, 35)), allele("e2", 5, "c2", 500, 501, here("too few reads to say", 3, 1, 2), role="twin", listed=few),
        # 6: labelled as carried by part of the cells
        allele("f1", 6, "c1", 600, 601, here("about half do", 30, 14, 16), cells="yes"),
        # 7: nearly all of few reads at one place, about half of many at the other: the group goes before the number
        allele("g1", 7, "c1", 800, 806, here("nearly all do", 12, 10, 1)), allele("g2", 7, "c2", 800, 806, here("about half do", 30, 14, 16), role="twin"),
        # 8: no position written; 9: two positions in the row; 10: listed at no place
        allele("h1", 8, "c1", 900, 903, here("nearly all do", 25, 25, 0)), allele("i1", 9, "c1", 1000, 1004, here("nearly all do", 22, 22, 0)),
        allele("j1", 10, "c1", 1100, 1101, here("no long read holds the allele", 30, 0, 30), listed=none),
        allele("j2", 10, "c2", 1100, 1101, here("too few reads to say", 4, 1, 3), role="twin", listed=few),
        wrong("w1", 700, 740), wrong("w2", 300, 331), wrong("w3", 95, 130), wrong("w4", 50000, 50040)]
    first = pd.DataFrame(rows, columns=L.COLUMNS)
    first["_s"], first["_e"] = first["start"].astype(int), first["end"].astype(int)
    first = first.sort_values(["a_change_in_part_of_the_cells", "contig", "_s", "_e"], kind="stable").reset_index(drop=True)[L.COLUMNS]
    first["group"] = A.groups(first, "S")
    cols = ["sample", "contig", "position", "to", "change", "the_release_has", "the_reads_have", "reads_with_it", "reads_with_the_releases", "reads_there",
            "how_many", "run", "id", "class", "listed", "a_change_in_part_of_the_cells", "also_named_by"]

    def position(contig, at, to, change, run, i, cls, also="", cells="no"):
        return ["S", contig, at, to, change, "A", "" if change == "no base" else "G", 20, 2, 22, "nearly all", run, i, cls, "yes", cells, also]

    cor = pd.DataFrame([
        position("c1", 101, 101, "another base", "short", "a1", "MISSING_ALLELE", also="long:w3"),  # in the row of a1, and named by a wrong base as well
        position("c2", 100, 100, "another base", "short", "a2", "MISSING_ALLELE"),  # on the base before the row of a2
        position("c2", 201, 201, "another base", "short", "b2", "MISSING_ALLELE"),  # at the place of allele 2 where no long read holds it
        position("c1", 202, 202, "another base", "short", "b1", "MISSING_ALLELE"),  # on the base after the row of b1
        position("c1", 301, 301, "no base", "short", "c1", "MISSING_ALLELE", also="long:w2"),  # of an allele with the pattern, and of a wrong base
        position("c1", 310, 310, "another base", "short", "c1", "MISSING_ALLELE"),  # of an allele with the pattern alone, 9 bases after its row
        position("c1", 501, 501, "another base", "short", "e1", "MISSING_ALLELE"),
        position("c1", 601, 601, "another base", "short", "f1", "MISSING_ALLELE", cells="yes"),
        position("c1", 720, 720, "another base", "long", "w1", "BASE_ERROR"),
        position("c1", 820, 820, "more bases before it", "short", "g1", "MISSING_ALLELE"),  # 14 bases after the row of g1
        position("c1", 1001, 1001, "another base", "short", "i1", "MISSING_ALLELE"), position("c1", 1003, 1004, "no base", "short", "i1", "MISSING_ALLELE")],
        columns=cols).astype(str)
    return first, cor


def test_a_missing_allele_is_one_row_at_the_place_its_long_reads_point_to_with_its_position_from_the_sheet(tmp_path):
    L, M, A = load("the_list"), load("missing_alleles_by_their_places"), load("an_allele_a_row")
    first, cor = _a_first_list(L, A)
    new, alleles, anew, counts = A.remake("S", first, cor)
    alleles, row = alleles.set_index("allele"), new[new["class"] == "MISSING_ALLELE"].set_index("event")
    # an allele once, whatever becomes of it: ten rows for sixteen
    assert len(first[first["class"] == "MISSING_ALLELE"]) == 16 and len(row) == 10 == len(alleles)
    assert alleles["where_it_goes"].tolist() == [A.IN_THE_LIST, A.IN_THE_LIST, A.PATTERN, A.PATTERN, A.A_MINORITY_ONLY, A.IN_THE_LIST, A.IN_THE_LIST, A.IN_THE_LIST,
                                                 A.NOT_LISTED, A.LABELLED]  # the labelled allele last: the table is in the order of the first list
    assert row["listed"].to_dict() == {"allele 1": "yes", "allele 2": "yes", "allele 3": A.NO_PATTERN, "allele 4": A.NO_PATTERN, "allele 5": A.NO_MINORITY,
                                       "allele 6": "yes", "allele 7": "yes", "allele 8": "yes", "allele 9": "yes",
                                       "allele 10": L.NOT_HERE["too few reads to say"]}
    assert row.at["allele 6", "a_change_in_part_of_the_cells"] == "yes" and (row.drop("allele 6")["a_change_in_part_of_the_cells"] == "no").all()
    # the pattern and the minority are those that were counted on 2026-12-22
    was = M.by_allele(M.places_of_alleles(first)).set_index("allele")
    assert set(was.index[was["what_its_places_show"] == M.SPLIT]) == set(alleles.index[alleles["where_it_goes"] == A.PATTERN])
    assert set(alleles.index[alleles["where_it_goes"] == A.A_MINORITY_ONLY]) == (
        set(was.index[was["listed_only_where_a_minority_of_the_long_reads_hold_it"] == "yes"]) - set(was.index[was["what_its_places_show"] == M.SPLIT]))
    # where the row lies: by the check's group, then by the long reads that hold the allele
    assert (row.at["allele 1", "id"], row.at["allele 7", "id"], row.at["allele 10", "id"]) == ("a2", "g1", "j2")
    assert row.at["allele 1", "in_plain_words"] == L.PLAIN["MISSING_ALLELE"] + A.AT_MORE_PLACES == row.at["allele 7", "in_plain_words"]
    assert row.at["allele 2", "in_plain_words"] == L.PLAIN["MISSING_ALLELE"]  # at its other place no long read holds it
    assert row.at["allele 1", "other_rows_of_the_event"] == "a1 (locus) c1:101-101: about half do: of 30 long reads over the place, 14 hold the allele and 16 the release's sequence"
    assert row.at["allele 7", "the_long_reads_here"].startswith("nearly all do: of 12") and "g2 (twin) c2:801-806: about half do" in row.at["allele 7", "other_rows_of_the_event"]
    assert alleles.at["allele 7", "its_places"] == "c1:801-806; c2:801-806" and alleles.at["allele 7", "holding_the_allele"] == "10; 14"
    # its position: from the sheet where the sheet wrote one in the row or on the base beside it
    at = {e: (row.at[e, "contig"], int(row.at[e, "start"]), int(row.at[e, "end"]), row.at[e, "position_from"]) for e in row.index}
    assert at["allele 1"] == ("c2", 99, 100, A.FROM_THE_SHEET)  # on the base before the first list's row, which was 100 to 101
    assert at["allele 2"] == ("c1", 201, 202, A.FROM_THE_SHEET)  # on the base after it
    assert at["allele 9"] == ("c1", 1000, 1004, A.FROM_THE_SHEET) and alleles.at["allele 9", "positions"] == "1001; 1003-1004"
    assert alleles.at["allele 9", "change"] == "another base; no base" and alleles.at["allele 2", "the_first_lists_row"] == "c1:201-201"
    assert at["allele 7"] == ("c1", 800, 806, A.FURTHER_ONLY) and alleles.at["allele 7", "positions_not_taken"] == "820 more bases before it, 14 bases after the row"
    assert at["allele 8"] == ("c1", 900, 903, A.NO_POSITION) and alleles.at["allele 8", "positions"] == ""
    assert alleles.at["allele 3", "positions"] == "301" and alleles.at["allele 3", "positions_not_taken"] == "310 another base, 9 bases after the row"
    assert (row.at["allele 1", "bases"], row.at["allele 1", "bases_to_the_end_of_its_sequence"], row.at["allele 1", "place_for_a_genome_browser"]) == ("1", "99", "c2:50-150")
    # every other row is the first list's, but for its group
    same = [c for c in L.COLUMNS if c != "group"]
    others = lambda t: t[t["class"] != "MISSING_ALLELE"].sort_values("id").reset_index(drop=True)  # noqa: E731
    assert others(new)[same].equals(others(first)[same]) and (others(new)["position_from"] == "").all()
    listed = new[(new["listed"] == "yes") & (new["a_change_in_part_of_the_cells"] == "no")]
    assert sorted(listed["id"]) == ["a2", "b1", "g1", "h1", "i1", "w1", "w2", "w3", "w4"]
    assert listed.set_index("id")["group"].to_dict() == {"w3": "S.g0001", "b1": "S.g0001", "w2": "S.g0001", "w1": "S.g0001", "g1": "S.g0001", "h1": "S.g0001",
                                                         "i1": "S.g0001", "w4": "S.g0002", "a2": "S.g0003"}
    assert (new.loc[~new.index.isin(listed.index), "group"] == "").all()
    # the first list's own counts are made of the new list
    c = L.counts(A.typed(new))
    in_all = c[c["found_by"] == L.IN_ALL].iloc[0]
    assert (int(in_all["places"]), int(in_all["events"])) == (9, 9)
    by_words = c[c["class"] == "MISSING_ALLELE"].set_index("in_plain_words")["places"].to_dict()
    assert by_words[L.PLAIN["MISSING_ALLELE"]] == 3 and by_words[L.PLAIN["MISSING_ALLELE"] + A.AT_MORE_PLACES] == 2
    assert by_words[A.NO_PATTERN[4:]] == 2 and by_words[A.NO_MINORITY[4:]] == 1 and by_words["an allele that part of the cells carry: no error of the release"] == 1
    # the table of corrections anew
    k = anew.set_index(["contig", "position"])
    assert len(cor) == 12 and len(anew) == 11 and ("c1", "310") not in k.index  # named by a place of an allele with the pattern alone
    assert k.loc[("c1", "301"), ["run", "id", "class", "listed", "also_named_by", "allele"]].tolist() == ["long", "w2", "BASE_ERROR", "yes", "", ""]
    assert k.loc[("c1", "101"), ["run", "id", "class", "listed", "also_named_by", "allele", "at_the_place_of_the_alleles_row",
                                 "taken_as_the_alleles_position"]].tolist() == ["long", "w3", "BASE_ERROR", "yes", "short:a1", "allele 1", "no", "no"]
    assert k.loc[("c2", "100"), ["id", "listed", "allele", "at_the_place_of_the_alleles_row", "taken_as_the_alleles_position"]].tolist() == [
        "a2", "yes", "allele 1", "yes", "yes"]
    assert k.loc[("c2", "201"), ["id", "listed", "at_the_place_of_the_alleles_row"]].tolist() == ["b2", A.ANOTHER_PLACE, "no"]
    assert k.loc[("c1", "501"), ["listed", "taken_as_the_alleles_position"]].tolist() == [A.NO_MINORITY, "yes"]
    assert k.loc[("c1", "601"), ["listed", "a_change_in_part_of_the_cells"]].tolist() == ["yes", "yes"]
    assert k.loc[("c1", "820"), ["listed", "at_the_place_of_the_alleles_row", "taken_as_the_alleles_position"]].tolist() == ["yes", "yes", "no"]
    assert k.loc[("c1", "720"), ["id", "listed", "allele"]].tolist() == ["w1", "yes", ""]
    # the counts
    n = counts.set_index("what")["n"]
    assert n.iloc[:4].tolist() == [10, 8, 5, 2]  # listed rows; their alleles; in the new list; in a table of their own
    assert n["... ... with nearly all long reads at that place holding the allele"] == 1 and n["... ... with a minority"] == 1
    assert n["alleles labelled as carried by part of the cells, beside the list, a row each"] == 1 and n["alleles of which the first list lists no place"] == 1
    assert (n["alleles in the new list that long reads hold at one place"], n["... at two places or more"]) == (3, 2)
    assert (n["alleles in the new list at whose row nearly all long reads hold the allele"], n["... and none the release's sequence"],
            n["... and one long read the release's sequence"]) == (4, 3, 1)
    assert (n["alleles in the new list with their position from the sheet of the place"], n["... several positions"]) == (3, 1)
    assert n["alleles in the new list whose row is not the first list's row"] == 2  # alleles 1 and 2; the two positions of allele 9 span its row
    assert [n[f"... the new row {x}"] for x in ("is the first list's row", "lies inside the first list's row", "begins before the first list's row",
                                               "ends after the first list's row", "begins before the first list's row and ends after it")] == [1, 0, 1, 1, 0]
    assert not counts["what"].str.contains("the two runs").any()  # this list read no call of HPRC
    assert (n["listed rows of the first list for which the sheets wrote no position"], n["listed rows of the first list with positions further away only"]) == (3, 1)
    assert (n["positions that the sheets wrote for the listed rows of the first list"], n["... further away"]) == (9, 2)
    assert n["... left out of the table anew: named only by places of alleles with the pattern"] == 1 and n["places in the new list"] == 9


def test_the_new_list_is_written_beside_the_first_and_reads_hprcs_calls_at_the_new_position(tmp_path, monkeypatch, capsys):
    L, A = load("the_list"), load("an_allele_a_row")
    first, cor = _a_first_list(L, A)
    # the groups are numbered as the list's own script numbers them
    (tmp_path / "S").mkdir()
    made = L.the_list("S", _sample(tmp_path / "S"))
    assert (made["listed"] == "yes").sum() > 3 and (A.groups(made, "S") == made["group"]).all()
    # HPRC's calls: one at the base that the sheet names and not at the first list's row, one at a wrong base
    qc = tmp_path / "qc"
    qc.mkdir()
    (qc / "S.flagger.bed").write_text("c2\t99\t100\tErr\nc1\t710\t715\tDup\n")
    (qc / "S.nucflag.bed").write_text("c1\t5000\t5001\tHET\n")
    for tool in ("flagger", "nucflag"):
        calls = L.calls_there(qc, tool)
        first[f"hprc_{tool}_calls_there"] = [L.labels_at(calls, c, int(s), int(e)) for c, s, e in zip(first["contig"], first["start"], first["end"])]
    assert first.set_index("id").at["a2", "hprc_flagger_calls_there"] == "" and first.set_index("id").at["w1", "hprc_flagger_calls_there"] == "Dup"
    (tmp_path / "first").mkdir()
    (tmp_path / "sheets").mkdir()
    first.to_csv(tmp_path / "first" / "S.not_supported_by_its_reads.tsv", sep="\t", index=False)
    cor.to_csv(tmp_path / "sheets" / "S.corrections.tsv", sep="\t", index=False)
    as_it_was = (tmp_path / "first" / "S.not_supported_by_its_reads.tsv").read_bytes()
    argv = ["an_allele_a_row.py", "S", str(tmp_path / "first" / "S.not_supported_by_its_reads.tsv"), str(tmp_path / "sheets" / "S.corrections.tsv")]
    for own in ("first", "sheets"):  # the first list and its table of corrections are not written over
        monkeypatch.setattr(sys, "argv", argv + [str(tmp_path / own), "--qc", str(qc)])
        with pytest.raises(SystemExit, match="stay as they are"):
            A.main()
    monkeypatch.setattr(sys, "argv", argv + [str(tmp_path / "anew")])  # the first list read HPRC's calls: the folder is to be given
    with pytest.raises(SystemExit, match="give --qc"):
        A.main()
    monkeypatch.setattr(sys, "argv", argv + [str(tmp_path / "anew"), "--qc", str(qc)])
    assert A.main() == 0 and "9 places in the new list, 14 in the first" in capsys.readouterr().out
    assert (tmp_path / "first" / "S.not_supported_by_its_reads.tsv").read_bytes() == as_it_was
    assert sorted(p.name for p in (tmp_path / "anew").iterdir()) == [
        "S.corrections.tsv", "S.counts.tsv", "S.missing_alleles.counts.tsv", "S.missing_alleles.set_apart.tsv", "S.missing_alleles.tsv",
        "S.not_supported_by_its_reads.bed", "S.not_supported_by_its_reads.tsv", "S.where.tsv"]
    new = pd.read_csv(tmp_path / "anew" / "S.not_supported_by_its_reads.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(new.columns) == L.COLUMNS + ["position_from"]
    assert new.set_index("id").at["a2", "hprc_flagger_calls_there"] == "Err"  # the call lies at the base, which the first list's row missed
    bed = (tmp_path / "anew" / "S.not_supported_by_its_reads.bed").read_text().splitlines()
    assert len(bed) == 9 and "c2\t99\t100\tMISSING_ALLELE" in bed and "c1\t300\t301\tMISSING_ALLELE" not in bed
    apart = pd.read_csv(tmp_path / "anew" / "S.missing_alleles.set_apart.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert apart["allele"].tolist() == ["allele 3", "allele 4"] and apart["the_checks_group_at_each"].tolist() == ["nearly all do; no long read holds the allele", "a minority do"]
    counts = pd.read_csv(tmp_path / "anew" / "S.counts.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert counts.loc[counts["found_by"] == L.IN_ALL, "places"].tolist() == ["9"]
    of_alleles = pd.read_csv(tmp_path / "anew" / "S.missing_alleles.counts.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("what")
    assert of_alleles.loc["alleles in the new list at a call of neither of the two runs that the list compares", ["n", "of"]].tolist() == ["4", "5"]
    assert of_alleles.loc["alleles in the new list at whose row nearly all long reads hold the allele and none the release's sequence, "
                          "at a call of neither of the two runs", ["n", "of"]].tolist() == ["3", "3"]
    # a made list gives its own counts again when it is read as text: the new list's counts are made that way
    assert L.counts(A.typed(first)).to_csv(sep="\t", index=False) == L.counts(A.typed(pd.read_csv(
        tmp_path / "first" / "S.not_supported_by_its_reads.tsv", sep="\t", dtype=str, keep_default_na=False))).to_csv(sep="\t", index=False)
    # calls that are not those the first list read, and a list that did not read any
    (qc / "S.flagger.bed").write_text("c1\t900\t903\tErr\n")
    with pytest.raises(SystemExit, match="are not those that the first list read"):
        A.remake("S", first, cor, qc)
    unread = first.assign(hprc_flagger_calls_there=L.NOT_LOOKED, hprc_nucflag_calls_there=L.NOT_LOOKED)
    with pytest.raises(SystemExit, match="--qc is not taken"):
        A.remake("S", unread, cor, qc)
    with pytest.raises(SystemExit, match="columns of a first list"):
        A.remake("S", unread.drop(columns=["card"]), cor)
    with pytest.raises(SystemExit, match="groups"):
        A.remake("S", unread.assign(group=""), cor)
