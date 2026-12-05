"""Smaller pieces: intervals, the two-state hapmer decoder, the segment classifier's building
blocks, truth labels, and the long-read join audit on a simulated scaffold."""

import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from copyproof import sim
from copyproof.cn import viterbi_star
from copyproof.copies import copy_loci
from copyproof.hapmers import HapParams, audit, pieces_of, readable_windows, viterbi_two_state
from copyproof.hmm import transition_matrix, viterbi
from copyproof.intervals import IntervalSet
from copyproof.missing import low_complexity
from copyproof.kmers import encode
from copyproof.windows import Windows, count_sites, pair_weights, unsupported_clusters


def test_intervals():
    s = IntervalSet.from_rows([("a", 10, 20), ("a", 15, 30), ("a", 50, 60), ("b", 0, 5)])
    assert s.by["a"].tolist() == [[10, 30], [50, 60]] and s.total() == 35 and len(s) == 3
    assert s.overlap("a", 0, 100) == 30 and s.overlap("a", 25, 55) == 10 and s.overlap("c", 0, 9) == 0
    assert np.allclose(s.window_fraction("a", 65, 10), [0, 1, 1, 0, 0, 1, 0])
    u = s.union(IntervalSet.from_rows([("a", 28, 52), ("c", 1, 2)]))
    assert u.by["a"].tolist() == [[10, 60]] and u.total() == 50 + 5 + 1
    assert s.pad(5).by["b"].tolist() == [[0, 10]]


def test_star_viterbi_matches_the_general_one():
    rng = np.random.default_rng(3)
    for _ in range(20):
        n, k = 300, 5
        ll = rng.normal(0, 1, size=(n, k))
        a, b = sorted(rng.integers(0, n, size=2))
        ll[a:b, 2] += 2.5  # a stretch that favours one event state
        p_enter, p_leave = 1e-3, 0.05
        T = transition_matrix(k, p_enter, p_leave)
        start = np.r_[1.0, np.full(k - 1, p_enter / (k - 1))]
        assert viterbi_star(ll, p_enter, p_leave).tolist() == viterbi(ll, T, start).tolist()


def test_two_state_decoder_finds_a_switch():
    a = np.zeros(200, dtype=np.int64)
    b = np.zeros(200, dtype=np.int64)
    a[::5] = 1  # parent 1 sites along the sequence ...
    a[80:120] = 0
    b[80:120:4] = 1  # ... except a stretch that carries parent 2
    b[30] = 1  # one stray site must not make a switch
    path = viterbi_two_state(a, b, err=0.02, p_switch=1e-3)
    assert path[:76].sum() == 0 and path[125:].sum() == 0
    assert path[84:117].min() == 1


def test_pieces_and_sites():
    assert pieces_of(1000, [(100, 200), (500, 505)]) == [(0, 100), (200, 1000)]
    assert pieces_of(1000, [(0, 50), (900, 1000)]) == [(50, 900)]
    pos = np.array([10, 14, 18, 100, 104, 400])
    win = pos // 100
    mask = np.array([True, True, True, True, True, True])
    assert count_sites(pos, win, mask, 31, 5).tolist() == [1, 1, 0, 0, 1]


def test_pair_weights_match_brute_force():
    rng = np.random.default_rng(1)
    key = np.sort(rng.choice(5000, size=400, replace=False)).astype(np.int64)
    brute = np.array([sum(max(0.0, 1 - abs(int(x) - int(y)) / 121) for y in key) for x in key])
    assert np.allclose(pair_weights(key, 121), brute)


def test_unsupported_clusters():
    pos = np.arange(0, 2000, 4)
    zero = np.zeros(len(pos), dtype=bool)
    zero[100:108] = True  # eight tracked k-mers in a row without reads
    zero[300] = True  # a lone one is not a cluster
    copies = np.where(zero, 0.0, 1.0)
    got = unsupported_clusters(pos, zero, copies, 31, 4, "c", mult=np.ones(len(pos), dtype=int))
    assert len(got) == 1
    contig, start, end, n, tracked, flank, nflank, single = got[0]
    assert single == 8
    assert (contig, start, end, n, tracked) == ("c", 400, 428 + 31, 8, 8) and flank == 1.0 and nflank > 50


def test_low_complexity():
    k = 31
    plain = "ACGTTGCAAGGCTTAACGGACGATCGATCGC"
    homo = "ACGTTGCAAGGAAAAAAAACGATCGATCGCA"
    dinuc = "ACGTTGCACACACACACACGATCGATCGCAT"
    assert len(plain) == len(homo) == len(dinuc) == k
    x = np.array([encode(plain), encode(homo), encode(dinuc)], dtype=np.uint64)
    assert low_complexity(x, k).tolist() == [False, True, True]


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("samtools")), reason="needs minimap2 and samtools")
def test_join_audit(tmp_path):
    """Two scaffolds with a 100-N join: one joins truly adjacent sequence, one joins sequence from
    two different molecules. Long reads link the first and not the second."""
    from copyproof.joins import audit_joins, issues_from_joins

    rng = np.random.default_rng(5)
    a, b = sim.random_sequence(60_000, rng), sim.random_sequence(60_000, rng)
    asm = {"good": a[:30_000] + "N" * 100 + a[30_000:], "bad": a[:30_000] + "N" * 100 + b[30_000:]}
    sim.write_fasta(tmp_path / "asm.fa", asm)
    reads = sim.simulate_reads({"a": a, "b": b}, depth=20, rng=rng, read_len=12_000, err=0.002)
    with open(tmp_path / "reads.fa", "w") as f:
        for i, r in enumerate(reads):
            f.write(f">r{i}\n{r}\n")
    sam = subprocess.run(["minimap2", "-a", "-x", "map-hifi", "-t", "2", str(tmp_path / "asm.fa"), str(tmp_path / "reads.fa")],
                         capture_output=True, check=True).stdout
    subprocess.run(["samtools", "sort", "-o", str(tmp_path / "aln.bam"), "-"], input=sam, check=True, capture_output=True)
    subprocess.run(["samtools", "index", str(tmp_path / "aln.bam")], check=True)
    gaps = pd.DataFrame({"contig": ["good", "bad"], "start": [30_000, 30_000], "end": [30_100, 30_100]})
    j = audit_joins(gaps, str(tmp_path / "aln.bam"), tmp_path, lengths={"good": 60_100, "bad": 60_100}).set_index("contig")
    assert j.loc["good", "verdict"] == "linked" and j.loc["good", "linking_reads"] >= 5
    assert j.loc["bad", "verdict"] == "unsupported" and j.loc["bad", "linking_reads"] == 0
    assert j.loc["bad", "clips_left"] + j.loc["bad", "clips_right"] >= 5
    iss = issues_from_joins(j.reset_index())
    assert iss["contig"].tolist() == ["bad"] and iss["class"].tolist() == ["UNSUPPORTED_JOIN"]


def test_copy_loci():
    """Hits of a 10-kb segment at mat:50,000: itself, a copy on the other haplotype with a 40-bp
    deletion, a reversed partial copy, and scattered repeats that are no copy."""
    rng = np.random.default_rng(3)
    q = np.sort(rng.choice(10_000 - 31, 1500, replace=False))
    rows = [("mat", 50_000 + x, "+", x) for x in q]
    rows += [("pat", 70_000 + x - (40 if x > 6_000 else 0), "+", x) for x in q[::2]]
    rows += [("extra", 9_000 - x, "-", x) for x in q[q < 4_000]]
    rows += [("chr9", int(rng.integers(0, 10**6)), "+", x) for x in q[:15]]
    h = pd.DataFrame(rows, columns=["contig", "pos", "strand", "qpos"])
    loci = copy_loci(h, "mat", 50_000, 60_000, 31)
    assert [d["contig"] for d in loci] == ["pat", "extra"]
    pat, extra = loci
    assert pat["strand"] == "+" and abs(pat["start"] - 70_000) < 60 and abs(pat["end"] - 79_960) < 60
    assert pat["kmers"] == len(q[::2])
    assert extra["strand"] == "-" and 5_000 <= extra["start"] < 5_100 and extra["end"] <= 9_031
    assert extra["q_start"] < 100 and 3_900 < extra["q_end"] <= 4_031
    # a tandem copy inside the segment itself is not listed
    assert copy_loci(h[h["contig"] == "mat"], "mat", 50_000, 60_000, 31) == []


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("samtools")), reason="needs minimap2 and samtools")
def test_long_reads_adjudicate_unread_kmers(tmp_path):
    """Assembly k-mers that short reads lack, at three places: correct sequence (long reads carry
    the k-mers), a false join (they do not, and no read runs through), and a wrong base (they do
    not, but reads run through)."""
    from copyproof.joins import adjudicate_cn, audit_points, issues_from_points

    rng = np.random.default_rng(9)
    a, b, c, d = (sim.random_sequence(60_000, rng) for _ in range(4))
    wrong = "A" if d[45_000] != "A" else "C"
    asm = {"right": c, "joined": a[:30_000] + b[30_000:], "typo": d[:45_000] + wrong + d[45_001:]}
    sim.write_fasta(tmp_path / "asm.fa", asm)
    reads = sim.simulate_reads({"a": a, "b": b, "c": c, "d": d}, depth=25, rng=rng, read_len=12_000, err=0.002)
    with open(tmp_path / "reads.fa", "w") as f:
        for i, r in enumerate(reads):
            f.write(f">r{i}\n{r}\n")
    sam = subprocess.run(["minimap2", "-a", "-x", "map-hifi", "-t", "2", str(tmp_path / "asm.fa"), str(tmp_path / "reads.fa")],
                         capture_output=True, check=True).stdout
    subprocess.run(["samtools", "sort", "-o", str(tmp_path / "aln.bam"), "-"], input=sam, check=True, capture_output=True)
    subprocess.run(["samtools", "index", str(tmp_path / "aln.bam")], check=True)
    pts = pd.DataFrame({"name": ["p_right", "p_join", "p_typo"], "contig": ["right", "joined", "typo"],
                        "start": [19_970, 29_970, 44_970], "end": [20_031, 30_031, 45_031]})
    kmers = {n: [asm[c][i : i + 31] for i in range(s + 2, s + 30, 4)] for n, c, s in zip(pts["name"], pts["contig"], pts["start"])}
    out = audit_points(pts, str(tmp_path / "aln.bam"), tmp_path, kmers_of=kmers).set_index("name")
    assert out.loc["p_right", "long_read_kmers"] == "carried" and out.loc["p_right", "kmers_carried"] == 7
    assert out.loc["p_join", "long_read_kmers"] == "not_carried" and out.loc["p_join", "spanning"] == 0
    assert out.loc["p_typo", "long_read_kmers"] == "not_carried" and out.loc["p_typo", "spanning"] >= 3
    iss = issues_from_points(out.reset_index()).set_index("contig")
    assert iss.loc["joined", "class"] == "FALSE_JOIN" and iss.loc["typo", "class"] == "BASE_ERROR" and "right" not in iss.index
    # a short copy-number loss whose k-mers long reads carry is dropped; one they lack becomes firm
    cn = pd.DataFrame({"contig": ["right", "typo"], "start": [19_970, 44_970], "end": [20_031, 45_031], "class": "EXPANSION",
                       "role": "locus", "confidence": "low", "score": 30.0, "channel": "S1", "summary": "x; only 2 assessed windows",
                       "evidence": "delta=-1;low_because=short"})
    kept = adjudicate_cn(cn, out.reset_index())
    assert kept["contig"].tolist() == ["typo"] and kept["confidence"].tolist() == ["high"]
    assert "low_because" not in kept.iloc[0]["evidence"] and "in_long_reads=0" in kept.iloc[0]["evidence"]


def test_hapmer_audit_needs_readable_parents_and_dense_sites():
    """One 1-Mb sequence of the first parent with three stretches that carry the other parent's
    sites: a real switch (dense sites, both parents covered), a stretch the first parent's reads do
    not cover, and a few stray sites spread over 300 kb that has none of its own."""
    nw, cap = 1000, 8
    hap = np.zeros((nw, 3), dtype=np.int32)
    hap[:, 0] = 1  # the sequence's own parent: one site per window
    hap[100:130, 0], hap[100:130, 1] = 0, 2  # a switch
    hap[400:420, 0], hap[400:420, 1] = 0, 2  # the same, where the first parent has no reads
    hap[600:900, 0] = 0
    hap[[620, 700, 780, 860], 1] = 2  # stray sites
    n = np.zeros((nw, cap + 1), dtype=np.int32)
    n[:, 2] = 200
    par = np.full((nw, 2), 200 * 27.0, dtype=np.float32)
    par[400:420, 0] *= 0.1
    contigs = pd.DataFrame({"name": ["seq"], "group": ["hap1"], "length": [nw * 1000], "win_start": [0], "n_win": [nw]})
    zeros = np.zeros((nw, cap + 1), dtype=np.float32)
    w = Windows(W=1000, cap=cap, lam=13.5, contigs=contigs, contig=np.zeros(nw, dtype=np.int32), start=np.arange(nw) * 1000, n=n,
                S=zeros, n_sp=n, S_sp=zeros, zero=n, V=zeros, n_all=n.sum(axis=1), gc=np.full(nw, 0.4, dtype=np.float32),
                acgt=np.full(nw, 1000, dtype=np.int32), hap=hap, par=par)
    gaps = pd.DataFrame(columns=["contig", "start", "end"])
    assert int((~readable_windows(w, HapParams())).sum()) == 20
    _, _, sw = audit(w, gaps, ("mother", "father"))
    assert len(sw) == 1 and (sw.iloc[0]["start"], sw.iloc[0]["end"]) == (100_000, 130_000)
    assert sw.iloc[0]["sites_segment_parent"] == 60 and sw.iloc[0]["segment_parent"] == "father"
    # without the two conditions all three stretches are called
    _, _, raw = audit(w, gaps, ("mother", "father"), HapParams(parent_depth=(0.0, 1e9), min_density=0.0))
    assert sorted(raw["start"]) == [100_000, 400_000, 620_000]


def test_a_missing_allele_in_neither_parents_reads_is_worded_apart_and_called_alike():
    """Six alleles, 20 kb apart so that none joins another into a missing haplotype. The summary
    gains one sentence where no k-mer of the allele is in either parent's reads, whatever the
    strength of the call. Class, role, confidence and score are those of the same table without
    the parents' reads, and the evidence differs by the parents' shares alone."""
    from copyproof.calls import issues_from_missing

    lead = "reads carry an allele here that no sequence in the release holds"
    sentence = ("; these k-mers are in neither parent's reads: not by itself an error of the release, since a change carried "
                "by part of the cells looks the same")
    rows = [  # reads, tracked k-mers, size, share of the k-mers in the first and in the second parent's reads
        (9, 7, 0, 0.0, 0.0),  # in neither parent's reads
        (9, 7, 0, 1.0, 0.0),  # inherited from the first parent
        (9, 7, 0, 0.0, 1.0),  # inherited from the second
        (9, 7, 0, 0.143, 0.0),  # one k-mer of seven in a parent's reads: the sentence asks for none
        (4, 3, 0, 0.0, 0.0),  # in neither, and too weak for high confidence
        (9, 7, 45, 0.0, 0.0),  # in neither, with a difference in length
    ]
    with_parents = pd.DataFrame({
        "cluster": range(len(rows)), "kind": "MISSING_ALLELE", "contig": "mat", "start": [20_000 * (i + 1) for i in range(len(rows))],
        "end": [20_000 * (i + 1) + 1 for i in range(len(rows))], "size": [r[2] for r in rows], "contig2": None, "pos2": -1,
        "n_reads_locus": [r[0] for r in rows], "tracked_kmers": [r[1] for r in rows], "median_count": 8.0,
        "frac_in_parent1": [r[3] for r in rows], "frac_in_parent2": [r[4] for r in rows], "other_loci": "",
        "twin_group": range(len(rows)),
    })
    without = with_parents.assign(frac_in_parent1=np.nan, frac_in_parent2=np.nan)
    a, b = issues_from_missing(with_parents, sample=4), issues_from_missing(without, sample=4)

    assert b["summary"].tolist() == [lead] * 5 + [lead + " (the reads have 45 bases fewer between the flanks)"]
    assert a["summary"].tolist() == [s + (sentence if r[3] == 0.0 and r[4] == 0.0 else "") for s, r in zip(b["summary"], rows)]
    assert [sentence in s for s in a["summary"]] == [True, False, False, False, True, True]
    # the call is the same with and without the sentence
    same = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]
    pd.testing.assert_frame_equal(a[same], b[same])
    assert a["class"].tolist() == ["MISSING_ALLELE"] * 6
    assert a["confidence"].tolist() == ["high", "high", "high", "high", "low", "high"]
    assert a["evidence"].tolist() == [f"{e};in_parent1={r[3]};in_parent2={r[4]}" for e, r in zip(b["evidence"], rows)]
    # a card prints the first 147 characters of a summary: the sentence up to its caution
    assert (lead + sentence)[:147].endswith("not by itself an error of the release")


def allele_table(rows):
    """A cluster table as `missing.py` writes it, from (kind, sequence, start, reads, tracked
    k-mers, read count, share of the k-mers in the first parent's reads, in the second's, event)."""
    return pd.DataFrame({
        "cluster": range(len(rows)), "kind": [r[0] for r in rows], "contig": [r[1] for r in rows], "start": [r[2] for r in rows],
        "end": [r[2] + 1 for r in rows], "size": 0, "contig2": [("pat" if r[0] == "MISSING_JUNCTION" else None) for r in rows],
        "pos2": [(500_000 if r[0] == "MISSING_JUNCTION" else -1) for r in rows], "n_reads_locus": [r[3] for r in rows],
        "tracked_kmers": [r[4] for r in rows], "median_count": [r[5] for r in rows], "frac_in_parent1": [r[6] for r in rows],
        "frac_in_parent2": [r[7] for r in rows], "other_loci": "", "twin_group": [r[8] for r in rows],
    })


CALL = ["contig", "start", "end", "class", "role", "confidence", "score", "channel"]


def test_part_of_cells_is_an_allele_in_neither_parents_reads_with_a_read_count_below_one_copy():
    """The label needs both terms: no k-mer of the allele in either parent's reads, and a read
    count below the depth of one copy. It is a column of its own. The call (class, role,
    confidence, score) is the one made without the rule, and the summary and the evidence only
    grow, behind what was there."""
    from copyproof.calls import issues_from_missing

    one_copy = 13.638
    rows = [  # 20 kb apart, so that none joins another into a missing haplotype
        ("MISSING_ALLELE", "mat", 20_000, 9, 7, 8.0, 0.0, 0.0, 0),  # both terms hold
        ("MISSING_ALLELE", "mat", 40_000, 9, 7, 13.5, 0.0, 0.0, 1),  # the highest read count below one copy
        ("MISSING_ALLELE", "mat", 60_000, 9, 7, 14.0, 0.0, 0.0, 2),  # in neither parent's reads, at one copy or more
        ("MISSING_ALLELE", "mat", 80_000, 9, 7, 8.0, 0.143, 0.0, 3),  # one k-mer of seven in a parent's reads
        ("MISSING_ALLELE", "mat", 100_000, 9, 7, 8.0, 0.0, 1.0, 4),  # inherited
        ("MISSING_ALLELE", "mat", 120_000, 4, 3, 8.0, 0.0, 0.0, 5),  # both terms hold, and the call is weak
        ("MISSING_SEQUENCE", "mat", 140_000, 9, 7, 8.0, 0.0, 0.0, 6),  # one-sided sequence is never labelled
        ("MISSING_JUNCTION", "mat", 160_000, 9, 7, 8.0, 0.0, 0.0, 7),  # nor is a junction
    ]
    table = allele_table(rows)
    off, on = issues_from_missing(table, sample=4), issues_from_missing(table, sample=4, depth_per_copy=one_copy)

    assert on["label"].tolist() == ["part_of_cells", "part_of_cells", "", "", "", "part_of_cells", "", ""]
    assert off["label"].tolist() == [""] * 8  # without the depth of one copy the rule is not applied
    assert list(on.columns) == list(off.columns) and on.columns[-1] == "label"
    # the call is the same with and without the rule
    pd.testing.assert_frame_equal(on[CALL], off[CALL])
    assert on["confidence"].tolist() == ["high", "high", "high", "high", "high", "low", "low", "high"]
    # text is added behind what was there, and only where the allele is in neither parent's reads
    labelled = f"; their read count, {{}}, is below the depth of one copy, {one_copy}: labelled part_of_cells on the parents' reads and the read count alone"
    left = f"; their read count, 14, is not below the depth of one copy, {one_copy}: not labelled as such a change"
    more = [labelled.format("8"), labelled.format("13.5"), left, "", "", labelled.format("8"), "", ""]
    assert on["summary"].tolist() == [s + m for s, m in zip(off["summary"], more)]
    assert on["evidence"].tolist() == [e + (f";depth_per_copy={one_copy}" if m else "") for e, m in zip(off["evidence"], more)]
    assert [s[:147] for s in on["summary"]] == [s[:147] for s in off["summary"]]  # what a card prints
    # the label's name is in the text of the labelled issues only, so a search for it finds those
    assert (on["summary"].str.contains("part_of_cells") == (on["label"] == "part_of_cells")).all()
    assert on.attrs["part_of_cells"] == {"missing_alleles": 6, "in_neither_parents_reads": 4, "below_one_copy": 3}

    # "below" is strict, against the number that is given
    assert issues_from_missing(table, sample=4, depth_per_copy=14.0)["label"].tolist()[:3] == ["part_of_cells", "part_of_cells", ""]
    assert issues_from_missing(table, sample=4, depth_per_copy=13.5)["label"].tolist()[:3] == ["part_of_cells", "", ""]
    assert issues_from_missing(table, sample=4, depth_per_copy=14.5)["label"].tolist()[:3] == ["part_of_cells"] * 3

    # without the parents' reads the rule cannot apply: nothing is labelled and no text is added
    orphan = table.assign(frac_in_parent1=np.nan, frac_in_parent2=np.nan)
    a, b = issues_from_missing(orphan, sample=4, depth_per_copy=one_copy), issues_from_missing(orphan, sample=4)
    pd.testing.assert_frame_equal(a, b)
    assert a["label"].tolist() == [""] * len(a) and not a["summary"].str.contains("part_of_cells").any()
    assert a.attrs["part_of_cells"] == {"missing_alleles": 6, "in_neither_parents_reads": 0, "below_one_copy": 0}


def test_part_of_cells_on_both_places_of_an_event_and_never_on_a_missing_haplotype():
    """An allele whose flanks exist on both haplotypes is listed on both. Each row is judged by
    itself and both carry the label; the twin's pointer stays where it was, before the added
    key. Three alleles within 10 kb are reported once, as a missing haplotype, which the rule
    does not label."""
    from copyproof.calls import combine, issues_from_missing, part_of_cells_summary

    rows = [
        ("MISSING_ALLELE", "mat", 20_000, 9, 7, 8.0, 0.0, 0.0, 0),
        ("MISSING_ALLELE", "pat", 20_500, 9, 7, 8.0, 0.0, 0.0, 0),  # the same event on the other haplotype
        ("MISSING_ALLELE", "mat", 100_000, 9, 7, 8.0, 0.0, 0.0, 1),
        ("MISSING_ALLELE", "mat", 104_000, 9, 7, 8.0, 0.0, 0.0, 2),
        ("MISSING_ALLELE", "mat", 108_000, 9, 7, 8.0, 0.0, 0.0, 3),
    ]
    s2 = issues_from_missing(allele_table(rows), sample=4, depth_per_copy=13.638)
    assert s2["class"].tolist() == ["MISSING_HAPLOTYPE", "MISSING_ALLELE", "MISSING_ALLELE"]
    assert s2["role"].tolist() == ["locus", "locus", "twin"] and s2["label"].tolist() == ["", "part_of_cells", "part_of_cells"]
    assert s2.iloc[2]["evidence"].endswith(";twin_of=mat:20000;depth_per_copy=13.638")
    assert s2.attrs["part_of_cells"] == {"missing_alleles": 2, "in_neither_parents_reads": 2, "below_one_copy": 2}

    # in the issue list every row has the column, also the rows of channels that give no label
    cn = pd.DataFrame({"contig": ["mat"], "start": [300_000], "end": [320_000], "class": ["COLLAPSE"], "role": ["locus"],
                       "confidence": ["high"], "score": [80.0], "channel": ["S1"], "summary": ["x"], "evidence": ["delta=1"]})
    issues = combine(cn, s2)
    assert list(issues.columns)[-1] == "label" and len(issues.columns) == 12
    assert issues["label"].tolist() == ["part_of_cells", "", "", "part_of_cells"] and issues["class"].tolist()[2] == "COLLAPSE"
    assert combine(cn)["label"].tolist() == [""] and list(combine().columns)[-1] == "label"

    # the tally for summary.json: labelled issues stay issues, and are counted beside them
    got = part_of_cells_summary(issues, s2, parents=True)
    assert got == {"applied": True, "missing_alleles": 2, "in_neither_parents_reads": 2, "of_them_below_one_copy": 2,
                   "of_them_at_one_copy_or_more": 0, "labelled": 2,
                   "labelled_by_class": [{"class": "MISSING_ALLELE", "role": "locus", "confidence": "high", "n": 1},
                                         {"class": "MISSING_ALLELE", "role": "twin", "confidence": "high", "n": 1}]}
    assert part_of_cells_summary(issues, s2, parents=False) == {"applied": False, "why": "the rule needs both parents' reads"}
    assert part_of_cells_summary(issues, None, parents=True)["applied"] is False
