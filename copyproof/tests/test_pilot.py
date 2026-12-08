"""The scripts of the pilot scan (experiments/2026-12-07_pilot_scan, scripts/run_pilot.py): the draw,
the driver's order of work, and the rules of the long-read check and of the review that can be
tested without data."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
E = REPO / "experiments" / "2026-12-07_pilot_scan"
sys.path.insert(0, str(REPO / "src"))

from copyproof import calls as C  # noqa: E402


def load(name: str):
    spec = importlib.util.spec_from_file_location(f"pilot_{name}", E / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_draw_gives_the_committed_samples(tmp_path):
    out = subprocess.run([sys.executable, str(E / "draw.py"), str(tmp_path)], capture_output=True, text=True, check=True).stdout
    for name in ("draw.tsv", "samples.tsv"):
        assert (tmp_path / name).read_bytes() == (E / name).read_bytes(), name
    s = pd.read_csv(E / "samples.tsv", sep="\t")
    assert list(s["sample"][:3]) == ["HG00733", "HG02818", "NA19036"] and len(s) == 20 and s["sample"].is_unique
    drawn = s[s["chosen"] == "drawn"]
    assert len(drawn) == 17 and (drawn["both_parents_in_nygc_30x"] == "yes").all()
    assert not set(s["sample"]) & {"HG01943", "NA19240"}  # the two people copyproof had been run on
    d = pd.read_csv(E / "draw.tsv", sep="\t")
    assert len(d) == 117 and list(d["sample"][:17]) == list(drawn["sample"])
    assert d["sha256_of_seed_and_sample"].is_monotonic_increasing
    assert "seed 20261207" in out


def test_every_file_of_the_pilot_has_an_address_and_a_size():
    d = pd.read_csv(E / "downloads.tsv", sep="\t", dtype=str).fillna("")
    s = pd.read_csv(E / "samples.tsv", sep="\t", dtype=str).fillna("")
    assert set(d["sample"]) == set(s["sample"])
    assert (d["bytes"].astype(int) > 0).all() and d["url"].str.startswith("https://").all()
    crams = d[d["path_under_DATA"].str.endswith(".final.cram")]
    assert len(crams) == 20 + 2 * 19 and (crams["md5_published"].str.len() == 32).all() and (crams["reads_published"].astype(int) > 0).all()
    # HPRC's own calls are fetched after the scored run only: in the stage that plants errors, or when every scored run is done
    calls = d[d["what"].str.contains("published")]
    assert set(calls["stage"]) == {"plant", "published_calls"} and len(calls) == 80


def test_the_driver_prints_its_stages_in_order_and_runs_nothing(tmp_path):
    out = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--only",
                          "HG00733", "NA19036", "HG01175"], capture_output=True, text=True, check=True).stdout
    assert not (tmp_path / "no_such_data").exists()
    started = [tuple(line.split("] ")[1].split(" starts")[0].split(": ")) for line in out.splitlines() if " starts (" in line]
    named = ["fetch", "check", "count", "labels", "short", "score", "long", "score_long", "adjudicate", "review", "plant", "verkko", "tables"]
    assert [st for s, st in started if s == "HG00733" and st != "clean"] == named
    # without parents: one more scan for the label sets, and no hapmer audit on the Verkko assembly
    no_parents = [st for s, st in started if s == "NA19036" and st != "clean"]
    assert no_parents == [x for x in named[:5] + ["labelscan"] + named[5:] if x != "verkko"]
    assert [st for s, st in started if s == "HG01175"] == ["fetch", "check", "count", "short", "long", "adjudicate", "review", "tables"]
    # a sample is cleaned when the sample after it has finished, and the last one is left
    order = [s for s, st in started if st in ("tables", "clean")]
    assert order == ["HG00733", "NA19036", "HG00733", "HG01175", "NA19036"]
    short = [line for line in out.splitlines() if "run_sample.py --out" in line and "/short " in line]
    assert "--db mother=" in short[0] and "--db verkko=" in short[0]  # a named trio: the label sets ride along
    assert "--db mother=" not in short[1] and "--db verkko=" not in short[1] and "--asm hap1=" in short[1]  # NA19036
    assert "--db father=" in short[2] and "--db verkko=" not in short[2] and "--long-read-bam" not in short[2]
    # a named sample keeps its databases at `clean`; none of a drawn sample's is removed before its own turn
    removed = [line.split("remove ")[1] for line in out.splitlines() if line.strip().startswith("remove ")]
    assert not any(p.endswith(".cpkdb") for p in removed)
    assert any(p.endswith("HG00732.final.cram") for p in removed)  # a parent's reads go once they are counted


def test_places_whose_request_failed_are_asked_again_before_the_long_reads_are_used(tmp_path):
    out = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--only", "HG01175"],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    at = {key: next(i for i, line in enumerate(out) if key in line) for key in ("--long-read-bam", "complete_fetches.py", "adjudicate.py")}
    assert at["--long-read-bam"] < at["complete_fetches.py"] < at["adjudicate.py"]
    # the same alignment file is asked, and the run's own folder is completed
    assert out[at["complete_fetches.py"]].split("--bam ")[1].split()[0] == out[at["--long-read-bam"]].split("--long-read-bam ")[1].split()[0]
    assert "/HG01175/long " in out[at["complete_fetches.py"]]
    F = load("complete_fetches")
    assert F.sequences(_fasta(tmp_path, ">run0\nACGT\n>cn1\nTTGA\n")) == {"run0": "ACGT", "cn1": "TTGA"}
    # the table is written as the pipeline writes it: a count of reads is whole once every place has one
    t = pd.DataFrame({"name": ["run0", "run1"], "long_reads_over": [6.0, 12.0]})
    assert str(F.as_the_pipeline_writes(t.copy())["long_reads_over"].dtype).startswith("int")
    t.loc[1, "long_reads_over"] = np.nan
    assert str(F.as_the_pipeline_writes(t.copy())["long_reads_over"].dtype).startswith("float")


def _fasta(tmp_path, text: str) -> Path:
    path = tmp_path / "points.regions.fa"
    path.write_text(text)
    return path


def _database(path: Path, keys, counts) -> None:
    """A read database as `cpk count` writes it: magic, length of the header, header, then 8 + 2 bytes a k-mer."""
    import json
    header = json.dumps({"format": "cpkdb", "n_entries": len(keys)}).encode()
    entries = np.zeros(len(keys), dtype=np.dtype([("key", "<u8"), ("count", "<u2")]))
    entries["key"], entries["count"] = keys, counts
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(b"CPKDB001" + len(header).to_bytes(4, "little") + header)
        entries.tofile(f)


def test_two_counts_of_one_read_file_are_compared_k_mer_by_k_mer(tmp_path):
    R = load("rehearsal")
    rng = np.random.default_rng(7)
    keys = np.unique(rng.integers(0, 2**62, size=5000, dtype=np.uint64) << np.uint64(2))
    counts = rng.integers(2, 60, size=len(keys)).astype(np.uint16)
    # the other count: five k-mers fewer (the first and the last among them), four more, and seven counts changed, six of them by one
    drop = np.array([0, 17, len(keys) // 2, len(keys) - 2, len(keys) - 1])
    keep = np.ones(len(keys), bool)
    keep[drop] = False
    kb, cb = keys[keep].copy(), counts[keep].copy()
    change, by = np.array([3, 997, 998, 1000, 2500, 4000, len(kb) - 1]), np.array([1, -1, 1, 1, -1, 4, 1])
    cb[change] = (cb[change].astype(int) + by).astype(np.uint16)
    more = np.array([4, int(keys[100]) + 4, int(keys[-1]) + 4, int(keys[3000]) + 4], dtype=np.uint64)
    assert not np.isin(more, keys).any()
    kb, cb = np.concatenate([kb, more]), np.concatenate([cb, np.array([2, 2, 3, 2], dtype=np.uint16)])
    pa, pb = rng.permutation(len(keys)), rng.permutation(len(kb))  # a database is in the order of the engine's table, not of the hash
    _database(tmp_path / "kmerdb" / "HG01943.nygc.cpkdb", keys[pa], counts[pa])
    _database(tmp_path / "work" / "hprc_r2" / "HG01943" / "reads.sample.cpkdb", kb[pb], cb[pb])
    logs = tmp_path / "work" / "pilot_rehearsal" / "HG01943" / "logs"
    logs.mkdir(parents=True)
    (logs / "count.log").write_text("[cpk      0.0s] count: k=31 sample=1/4 threads=10 table=15.50 GB\n")
    (tmp_path / "work" / "hprc_r2" / "HG01943" / "reads.sample.count.log").write_text("[cpk      0.0s] count: k=31 sample=1/4 threads=6 table=15.50 GB\n")
    out = tmp_path / "out"
    out.mkdir()
    R.databases_k_mer_by_k_mer(tmp_path, tmp_path / "work" / "pilot_rehearsal", out, step=1000)  # the walk takes five steps
    t = pd.read_csv(out / "read_databases_compared.tsv", sep="\t").iloc[0]
    assert (t["kmers_in_the_database_of_the_rehearsal"], t["kmers_in_the_database_of_13_november"]) == (len(keys), len(kb))
    assert (t["in_both_with_the_same_count"], t["in_both_with_another_count"], t["of_them_apart_by_one"]) == (len(keys) - 12, 7, 6)
    assert t["of_them_higher_in_the_rehearsal"] == 2
    assert (t["only_in_the_database_of_the_rehearsal"], t["only_in_the_database_of_13_november"]) == (5, 4)
    assert t["their_counts_on_13_november"] == "2: 3; 3: 1"
    assert (int(t["threads_of_the_count_of_the_rehearsal"]), int(t["threads_of_the_count_of_13_november"])) == (10, 6)
    d = pd.read_csv(out / "read_databases_kmers_that_differ.tsv", sep="\t")
    assert len(d) == 16
    assert set(d.loc[d["count_on_13_november"].isna(), "hash_of_the_kmer"]) == {f"{int(k):016x}" for k in keys[drop]}
    assert set(d.loc[d["count_in_the_rehearsal"].isna(), "hash_of_the_kmer"]) == {f"{int(k):016x}" for k in more}
    # a file that is no database stops the comparison
    (tmp_path / "kmerdb" / "HG01943.nygc.cpkdb").write_bytes(b"not a database")
    with pytest.raises(SystemExit):
        R.databases_k_mer_by_k_mer(tmp_path, tmp_path / "work" / "pilot_rehearsal", out, step=1000)


def test_the_places_asked_of_the_long_reads_are_set_beside_the_stored_runs():
    R = load("rehearsal")
    cols = ["name", "contig", "start", "end", "reads", "verdict", "kmers", "kmers_carried", "long_read_kmers", "long_reads_over"]
    row = lambda i, reads, verdict, carried, over: [f"run{i}", "c1", 100 * i, 100 * i + 50, reads, verdict, 6, carried, verdict, over]  # noqa: E731
    stored = pd.DataFrame([row(1, 30, "carried", 6, 31.0), row(2, 0, R.FETCH_FAILED, 0, np.nan), row(3, 28, "not_carried", 0, 29.0),
                           row(4, 25, "carried", 6, 26.0)], columns=cols)
    first = pd.DataFrame([row(1, 30, "carried", 6, 31.0), row(2, 27, "not_carried", 0, 28.0), row(3, 0, R.FETCH_FAILED, 0, np.nan),
                          row(4, 25, "carried", 6, 26.0)], columns=cols)
    now = first.copy()
    now.loc[2] = row(3, 28, "not_carried", 0, 29)
    now["long_reads_over"] = now["long_reads_over"].astype(int)  # the completed table has whole numbers where the first had 31.0
    got = R.places_beside("S", first, now, stored)
    assert got["the_same_places_as_the_stored_run"] == "yes" and got["places_asked"] == 4
    assert (got["requests_that_failed_in_the_rehearsal"], got["requests_that_failed_in_the_stored_run"], got["failed_in_both"]) == (1, 1, 0)
    assert (got["answered_at_once_in_both"], got["of_them_the_same_cell_by_cell"]) == (2, 2)
    assert got["left_without_an_answer_after_asking_again"] == 0
    assert (got["answered_in_the_stored_run"], got["of_them_the_same_in_the_completed_table"]) == (3, 3)
    changed = now.copy()
    changed.loc[0, "reads"] = 31
    assert R.places_beside("S", first, changed, stored)["of_them_the_same_in_the_completed_table"] == 2
    assert R.places_beside("S", first.iloc[:3], now.iloc[:3], stored)["the_same_places_as_the_stored_run"] == "no"


def test_a_run_of_alleles_is_the_packages_missing_haplotype():
    A = load("adjudicate")
    rows = []
    for i, start in enumerate([1000, 3000, 9000, 30_000, 31_000, 60_000, 61_000, 62_000, 80_000]):
        rows.append({"cluster": i, "kind": "MISSING_ALLELE", "contig": "h1" if i < 8 else "h2", "start": start, "end": start + 1, "size": 0,
                     "contig2": "", "pos2": -1, "n_reads_locus": 8, "tracked_kmers": 7, "median_count": 9.0, "other_loci": "", "twin_group": i})
    rows.append({**rows[-1], "cluster": 9, "kind": "MISSING_SEQUENCE", "contig": "h1", "start": 63_000, "end": 63_001, "tracked_kmers": 60, "twin_group": 9})
    c = pd.DataFrame(rows)
    runs = A.haplotype_runs(c)
    made = C.issues_from_missing(c, 4)
    hap = made[made["class"] == "MISSING_HAPLOTYPE"]
    assert sorted((r["contig"], r["start"], r["end"]) for r in runs) == sorted(zip(hap["contig"], hap["start"], hap["end"]))
    assert [r["clusters"] for r in runs] == [[0, 1, 2], [5, 6, 7]]  # 10 kb apart at most; a long stretch of new sequence is no allele


def test_kmers_are_counted_on_both_strands():
    A = load("adjudicate")
    rng = np.random.default_rng(3)
    seq = "".join(rng.choice(list("ACGT"), 200))
    rc = seq[::-1].translate(str.maketrans("ACGT", "TGCA"))
    codes, ok = A.kmer_codes(seq, 31)
    assert ok.all() and len(codes) == 170
    assert (np.sort(A.kmer_codes(rc, 31)[0]) == np.sort(codes)).all()
    assert not A.kmer_codes(seq[:50] + "N" + seq[51:], 31)[1][20:51].any()
    target = np.unique(codes[:10])
    n = A.count_in_reads(target, [("a", seq), ("b", rc), ("c", seq[100:])], 31)
    assert (n == 2).all()
    assert A.merge([("x", 10, 20), ("x", 15, 30), ("x", 40, 50), ("y", -5, 3)]) == [("x", 10, 30), ("x", 40, 50), ("y", 0, 3)]
    assert A.stretches_of({"x": np.array([100, 150, 5000, 5100])}, 31) == [("x", 100, 181), ("x", 5000, 5131)]


def test_the_rule_for_holds_is_the_held_out_tests():
    T = load("tables")
    v = pd.read_csv(REPO / "experiments" / "2026-11-14_na19240_heldout" / "verdicts.tsv", sep="\t", dtype={"score": str})
    for r in v.itertuples(index=False):
        (k0, n0), (k, n) = (map(int, r.predicted.split(" of "))), (map(int, r.NA19240.split(" of ")))
        p, h = T.holds(k, n, k0, n0)
        assert (p, h) == (pytest.approx(r.p_lower_one_sided, abs=1e-4), r.holds)
    assert T.holds(0, 0, 7, 12) == (pytest.approx(float("nan"), nan_ok=True), "no count")
    assert T.interval(0, 17)[0] == 0.0 and T.interval(17, 17)[1] == 1.0
    p = pd.read_csv(E / "predictions.tsv", sep="\t", dtype={"id": str}).set_index("id")
    assert (int(p.at["label", "predicted_count"]), int(p.at["label", "predicted_of"])) == (694, 698)
    assert [int(p.at[s, "predicted_count"]) for s in ("1", "2 gain", "2 loss", "3a", "3b", "3c", "3d")] == [74, 1, 117, 46, 25, 34, 7]


def test_the_review_takes_its_cards_turn_by_turn(tmp_path):
    R = load("review")
    samples = ["S1", "S2", "S3"]
    pd.DataFrame({"sample": samples}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    for s in samples:
        w = tmp_path / s
        (w / "adjudication").mkdir(parents=True)
        (w / "short").mkdir()
        n = 30 if s == "S1" else 4
        v = pd.DataFrame({"id": [f"cp{i:06d}" for i in range(n)], "sequence": "h1", "start": range(0, 1000 * n, 1000), "end": range(500, 1000 * n + 500, 1000),
                          "class": "EXPANSION", "role": "locus", "label": "", "answer": [R.SHOWS if i % 2 else R.NOT for i in range(n)],
                          "what_the_long_reads_hold": "x"})
        twin = v.iloc[:2].assign(id=["cp900000", "cp900001"], role="twin", **{"class": "MISSING_ALLELE"})
        pd.concat([v, twin]).to_csv(w / "adjudication" / "verdicts.tsv", sep="\t", index=False)
        v.rename(columns={"sequence": "contig"}).assign(confidence="high", score=1.0, channel="S1").to_csv(w / "short" / "issues.tsv", sep="\t", index=False)
        R.candidates(s, w, w / "review")
        c = pd.read_csv(w / "review" / "candidates.tsv", sep="\t")
        assert (c.groupby(["class", "answer"]).size() <= R.PER_SAMPLE).all() and "MISSING_ALLELE" not in set(c["class"])  # a twin is not drawn
    R.select(tmp_path, tmp_path / "samples.tsv", tmp_path / "out")
    key = pd.read_csv(tmp_path / "out" / "review_key.tsv", sep="\t")
    sheet = pd.read_csv(tmp_path / "out" / "review_sheet.tsv", sep="\t")
    assert len(key) == 16 and list(sheet["card"]) == [f"card_{i:03d}" for i in range(1, 17)]
    assert not {"answer", "score", "confidence", "id"} & set(sheet.columns)  # what the reviewer does not get
    by = key.groupby(["answer", "sample"]).size()
    # 8 shown and 6 not shown, turn by turn: the two small samples give their two of each, the large one the rest;
    # the 2 that "cannot say" has no issue for go to the class's other answers
    assert by[(R.SHOWS, "S2")] == 2 and by[(R.SHOWS, "S3")] == 2 and by[(R.NOT, "S2")] == 2
    assert key.groupby("answer").size().to_dict() == {R.SHOWS: 10, R.NOT: 6}


def test_part_one_is_the_first_five_samples_of_the_list(tmp_path):
    out = subprocess.run([sys.executable, str(REPO / "scripts" / "run_pilot.py"), str(tmp_path / "no_such_data"), "--dry-run", "--first", "5"],
                         capture_output=True, text=True, check=True).stdout
    started = [tuple(line.split("] ")[1].split(" starts")[0].split(": ")) for line in out.splitlines() if " starts (" in line]
    five = ["HG00733", "HG02818", "NA19036", "HG01175", "HG01109"]
    assert list(dict.fromkeys(s for s, _ in started)) == five == list(pd.read_csv(E / "samples.tsv", sep="\t")["sample"][:5])
    # the fifth sample's large files stay until part 2 runs on, or until they are cleaned by hand
    assert [s for s, st in started if st == "clean"] == five[:4]


def test_the_long_reads_show_a_copy_change_only_when_two_measures_do_not_disagree():
    A = load("adjudicate")
    ask = A.answer_on_copies
    # both measures: one at two thirds or more of the way to the call, the other not under a third
    assert ask(1.0, 0.9, True, False) == A.SHOWS and ask(0.59, 1.05, True, False) == A.SHOWS
    assert ask(0.1, 0.0, True, False) == A.NOT and ask(0.2, 0.5, True, False) == A.NOT
    # sequence that long reads hold thinly: fewer reads by the whole release's measure, the release's copies by the locus's own
    assert ask(0.9, 0.2, True, False) == A.CANNOT and ask(1.4, -0.6, True, False) == A.CANNOT
    assert ask(0.5, 0.5, True, False) == A.CANNOT
    # without the locus's own depth a call of fewer copies cannot be shown, unless the issue's own k-mers are held once
    assert ask(1.0, None, True, False) == A.CANNOT and ask(1.0, None, True, True) == A.SHOWS
    assert ask(1.0, None, False, False) == A.SHOWS and ask(0.1, None, True, False) == A.NOT and ask(0.5, None, False, True) == A.CANNOT
