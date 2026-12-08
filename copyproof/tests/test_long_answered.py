"""The script that completes a run's table of long-read answers and compares the run made again
with the stored one (experiments/2026-11-14_na19240_heldout/long_answered.py).

No alignment file is read here. `ask` is run as a program against a stand-in for the package
whose `audit_points` gives the answers a file lists, so that only the script's own steps are
tested: which rows it asks about, what it writes back and how, and when it refuses."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "experiments" / "2026-11-14_na19240_heldout" / "long_answered.py"
spec = importlib.util.spec_from_file_location("long_answered", SCRIPT)
la = importlib.util.module_from_spec(spec)
spec.loader.exec_module(la)

COLUMNS = ["name", "contig", "start", "end", "spanning", "spanning_mapq", "clipped", "reads", "verdict", "kmers", "kmers_carried",
           "long_read_kmers", "long_reads_over"]
ANSWERED = [{"name": "run0", "contig": "c1", "start": 100, "end": 180, "spanning": 4, "spanning_mapq": 4, "clipped": 0, "reads": 9,
             "verdict": "spanned", "kmers": 12, "kmers_carried": 12, "long_read_kmers": "carried", "long_reads_over": 7},
            {"name": "cn0", "contig": "c2", "start": 5000, "end": 9000, "spanning": 0, "spanning_mapq": 0, "clipped": 0, "reads": 3,
             "verdict": "unclear", "kmers": 0, "kmers_carried": 0, "long_read_kmers": "unclear", "long_reads_over": 2}]
FAILED = {"name": "run1", "contig": "c1", "start": 400, "end": 470, "spanning": 0, "spanning_mapq": 0, "clipped": 0, "reads": 0,
          "verdict": "fetch_failed", "kmers": 0, "kmers_carried": 0, "long_read_kmers": "fetch_failed"}
ANSWER = {"name": "run1", "contig": "c1", "start": 400, "end": 470, "spanning": 6, "spanning_mapq": 6, "clipped": 0, "reads": 10,
          "verdict": "spanned", "kmers": 6, "kmers_carried": 0, "long_read_kmers": "not_carried", "long_reads_over": 8}

# A stand-in for the package: the "alignment file" is a JSON file that lists the answers.
STAND_IN = {
    "__init__.py": '__version__ = "stand-in"\n',
    "track.py": "class Scan:\n    def __init__(self, prefix):\n        self.prefix = prefix\n",
    "joins.py": '''import json
import pandas as pd


def unread_kmers(sc, regions, seqs, cap=8):
    counts = json.load(open(sc.prefix + ".kmers.json"))
    return {str(r.name): ["A" * 31] * counts[str(r.name)] for r in regions.itertuples(index=False)}


def audit_points(points, bam, workdir, threads=8, kmers_of=None):
    answers = json.load(open(bam))
    rows = []
    for r in points.itertuples(index=False):
        row = {"name": r.name, "contig": r.contig, "start": int(r.start), "end": int(r.end), "spanning": 0, "spanning_mapq": 0,
               "clipped": 0, "reads": 0, "verdict": "fetch_failed", "kmers": 0, "kmers_carried": 0, "long_read_kmers": "fetch_failed"}
        if r.name in answers:
            row.update(answers[r.name], kmers=len(kmers_of[r.name]))
        rows.append(row)
    return pd.DataFrame(rows)
''',
}


@pytest.fixture
def run_copy(tmp_path):
    """A copy of a run as `ask` reads it: the table with one place without an answer, as the pipeline
    writes it, the run's parameters, the stretches cut out for the audit, and the stand-in package."""
    run = tmp_path / "run"
    (run / "joins").mkdir(parents=True)
    pd.DataFrame(ANSWERED + [FAILED], columns=COLUMNS).to_csv(run / "unsupported_points.tsv", sep="\t", index=False)
    (run / "run.json").write_text(json.dumps({"parameters": {"cap": 8}}))
    (run / "joins" / "points.regions.fa").write_text(">run0\nACGT\n>run1\nACGT\n>cn0\nACGT\n")
    (run / "scan.kmers.json").write_text(json.dumps({"run0": 12, "run1": 6, "cn0": 0}))
    src = tmp_path / "src" / "copyproof"
    src.mkdir(parents=True)
    for name, text in STAND_IN.items():
        (src / name).write_text(text)
    answers = tmp_path / "answers.json"
    answers.write_text(json.dumps({"run1": {k: ANSWER[k] for k in ("spanning", "spanning_mapq", "clipped", "reads", "verdict", "kmers_carried",
                                                                    "long_read_kmers", "long_reads_over")}}))
    return run, tmp_path / "src", answers


def ask(run, src, bam, *more):
    return subprocess.run([sys.executable, str(SCRIPT), "ask", str(run), "--src", str(src), "--bam", str(bam), *more],
                          capture_output=True, text=True)


def test_a_whole_number_is_the_same_however_it_is_written():
    assert [la.number(x) for x in ("8.0", "8", "-3.0", "8.5", "0.0", "fetch_failed", "1e3", "")] == ["8", "8", "-3", "8.5", "0", "fetch_failed", "1e3", ""]


def test_the_stored_table_writes_whole_numbers_with_a_point_while_a_row_has_none(run_copy):
    run, _, _ = run_copy
    text = (run / "unsupported_points.tsv").read_text().splitlines()
    assert text[1].endswith("\t7.0") and text[3].endswith("\tfetch_failed\t")


def test_ask_writes_the_answer_back_as_the_pipeline_writes_a_complete_table(run_copy):
    run, src, answers = run_copy
    before = (run / "unsupported_points.tsv").read_text()
    p = ask(run, src, answers)
    assert p.returncode == 0, p.stderr
    assert "3 places asked; 1 without an answer" in p.stdout
    # the k-mers are made again on the sequence of the place without an answer: run0 lies there, cn0 does not
    assert "k-mers made again for 2 places on 1 sequences; 1 of 1 places with an answer" in p.stdout
    # the table is what the pipeline writes when no request fails: the same rows, whole numbers without a point
    complete = pd.DataFrame(ANSWERED + [ANSWER], columns=COLUMNS).to_csv(sep="\t", index=False)
    assert (run / "unsupported_points.tsv").read_text() == complete
    assert (run / "unsupported_points.first.tsv").read_text() == before
    log = pd.read_csv(run / "asked_again.tsv", sep="\t")
    assert log[["name", "round", "long_read_kmers", "long_reads_over"]].values.tolist() == [["run1", 1, "not_carried", 8]]
    # asked a second time, there is nothing to ask and nothing changes
    p = ask(run, src, answers)
    assert p.returncode == 0 and "0 without an answer" in p.stdout
    assert (run / "unsupported_points.tsv").read_text() == complete


def test_ask_leaves_the_table_alone_when_no_answer_comes(run_copy):
    run, src, answers = run_copy
    answers.write_text("{}")
    before = (run / "unsupported_points.tsv").read_text()
    p = ask(run, src, answers, "--rounds", "1")
    assert p.returncode == 3
    assert (run / "unsupported_points.tsv").read_text() == before
    log = pd.read_csv(run / "asked_again.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert log[["name", "round", "long_read_kmers"]].values.tolist() == [["run1", "", "fetch_failed"]]


def test_ask_refuses_when_the_kmers_are_not_those_of_the_run(run_copy):
    run, src, answers = run_copy
    (run / "scan.kmers.json").write_text(json.dumps({"run0": 11, "run1": 6, "cn0": 0}))  # the table says 12 at run0
    before = (run / "unsupported_points.tsv").read_text()
    p = ask(run, src, answers)
    assert p.returncode == 2 and "run0" in p.stderr
    assert (run / "unsupported_points.tsv").read_text() == before
    assert not (run / "asked_again.tsv").exists()


def test_tables_are_compared_as_bags_of_rows():
    a = pd.DataFrame({"x": ["1", "1", "2", "3"], "y": ["a", "a", "b", "c"]})
    b = pd.DataFrame({"x": ["1", "2", "2", "4"], "y": ["a", "b", "b", "d"]})
    assert la.rows_compared(a, b) == {"rows_in_the_stored_run": 4, "rows_with_every_request_answered": 4, "the_same": 2,
                                      "only_in_the_stored_run": 2, "only_with_every_request_answered": 2}
    assert la.rows_compared(a, b, ["y"])["the_same"] == 2
    assert la.rows_compared(a, a)["only_in_the_stored_run"] == 0


def test_cells_of_a_table_with_named_rows():
    committed = "what\tNA19240_short\tNA19240_long\nissues\t2438\t2970\nseconds_total\t1167.4\t1250.6\nunsupported_runs_fetch_failed\t\t3\n"
    again = "what\tNA19240_short\tNA19240_long\nissues\t2438\t2971\nseconds_total\t1167.4\t300.2\n"
    n, differ = la.cells_compared("runs.tsv", committed, again)
    assert n == 6
    assert differ == [
        {"file": "runs.tsv", "row": "issues", "column": "NA19240_long", "committed": "2970", "made_again": "2971", "kind": "count"},
        {"file": "runs.tsv", "row": "seconds_total", "column": "NA19240_long", "committed": "1250.6", "made_again": "300.2", "kind": "time"},
        {"file": "runs.tsv", "row": "unsupported_runs_fetch_failed", "column": "NA19240_long", "committed": "3", "made_again": "", "kind": "count"},
    ]
    assert la.cells_compared("runs.tsv", committed, committed) == (6, [])


def test_cells_of_a_table_without_named_rows_and_of_another_shape():
    committed = "a\tb\n1\t2.0\n3\t4\n"
    n, differ = la.cells_compared("verdicts.tsv", committed, "a\tb\n1\t2\n3\t5\n")
    assert n == 4 and differ == [{"file": "verdicts.tsv", "row": "row 2", "column": "b", "committed": "4", "made_again": "5", "kind": "count"}]
    n, differ = la.cells_compared("verdicts.tsv", committed, "a\tb\n1\t2\n")
    assert [d["kind"] for d in differ] == ["shape"]


def test_cells_of_a_summary():
    committed = {"issues": 2970, "joins": {"unsupported_runs": {"carried": 505, "fetch_failed": 3}},
                 "issues_by_class": [{"class": "BASE_ERROR", "role": "locus", "confidence": "high", "n": 560}],
                 "groups": [{"label": "pat", "bases": 10}], "timings": {"total_s": 1250.6}, "finished": "2026-11-14 11:14:04"}
    again = json.loads(json.dumps(committed))
    again["issues"], again["issues_by_class"][0]["n"], again["timings"]["total_s"] = 2971, 561, 300.2
    del again["joins"]["unsupported_runs"]["fetch_failed"]
    again["finished"] = "2026-12-08 12:00:00"
    n, differ = la.cells_compared("summary_long.json", json.dumps(committed), json.dumps(again))
    assert n == 11
    assert {(d["row"], d["committed"], d["made_again"], d["kind"]) for d in differ} == {
        ("issues", "2970", "2971", "count"), ("joins.unsupported_runs.fetch_failed", "3", "", "count"),
        ("issues_by_class[BASE_ERROR,locus,high].n", "560", "561", "count"), ("timings.total_s", "1250.6", "300.2", "time"),
        ("finished", "2026-11-14 11:14:04", "2026-12-08 12:00:00", "date")}
    assert "groups[pat].bases" in dict(la.leaves(committed))


# ---- the comparison as a whole, on two tiny runs ----------------------------------------------

ISSUE_COLUMNS = ["id", "contig", "start", "end", "class", "role", "confidence", "score", "channel", "summary", "evidence"]


def write_run(folder: Path, points: list[dict], issues: list[list]) -> None:
    folder.mkdir(parents=True)
    pd.DataFrame(points, columns=COLUMNS).to_csv(folder / "unsupported_points.tsv", sep="\t", index=False)
    pd.DataFrame(issues, columns=ISSUE_COLUMNS).to_csv(folder / "issues.tsv", sep="\t", index=False)
    for name in ("joins.tsv", "cn_segments.tsv", "depth_anomalies.tsv", "hapmer_sequences.tsv", "hapmer_pieces.tsv", "hapmer_switches.tsv",
                 "missing_clusters.tsv"):
        (folder / name).write_text("contig\tstart\nc1\t1\n")
    for name in ("cn_scores", "missing_clusters", "unread_kmers", "segments"):
        Path(f"{folder}.eval.{name}.tsv").write_text("labels\tn\nboth\t1\n")
    Path(f"{folder}.eval.cn_issues.tsv").write_text(f"id\tcontig\n{issues[-1][0]}\tc2\n")


@pytest.fixture
def two_runs(tmp_path):
    data, root, again, out = (tmp_path / n for n in ("data", "root", "again", "record"))
    first = ["cp000001", "c1", 100, 180, "BASE_ERROR", "locus", "high", 12.0, "S1+S4", "text", "long_reads_over=7.0"]
    last = ["c2", 5000, 9000, "EXPANSION", "locus", "low", 3.5, "S1", "text", "windows=4"]
    new = ["cp000002", "c1", 400, 470, "BASE_ERROR", "locus", "high", 6.0, "S1+S4", "text", "long_reads_over=8"]
    write_run(data / "work" / "rung6" / "NA19240_long", ANSWERED + [FAILED], [first, ["cp000002"] + last])
    write_run(root / "work" / "rung6" / "NA19240_long", ANSWERED + [ANSWER], [first[:10] + ["long_reads_over=7"], new, ["cp000003"] + last])
    for folder in (again, out):
        folder.mkdir()
        (folder / "verdicts.tsv").write_text("score\tNA19240\n1\t46 of 81\n")
        (folder / "summary_long.json").write_text(json.dumps({"issues": 2, "timings": {"total_s": 9.5}}))
        (folder / "run_long.json").write_text(json.dumps({"asm": [{"label": "pat", "path": "DATA/hprc_r2/pat.fa.gz"}], "finished": "2026-11-14 11:14:04"}))
        (folder / "run_short.json").write_text(json.dumps({"asm": [{"label": "pat", "path": "DATA/hprc_r2/pat.fa.gz"}]}))
        (folder / "runs.tsv").write_text("what\tNA19240_short\tNA19240_long\nissues\t1\t2\n")
    # as the scripts leave them: the summary and parameters of the run made again; the scored run's parameters with the real data root
    (again / "summary_long.json").write_text(json.dumps({"issues": 3, "timings": {"total_s": 2.5}}))
    (again / "run_long.json").write_text(json.dumps({"asm": [{"label": "pat", "path": "DATA/hprc_r2/pat.fa.gz"}], "finished": "2026-12-08 12:00:00"}))
    (again / "run_short.json").write_text(json.dumps({"asm": [{"label": "pat", "path": f"{data}/hprc_r2/pat.fa.gz"}]}))
    (again / "runs.tsv").write_text("what\tNA19240_short\tNA19240_long\nissues\t1\t3\n")
    return data, root, again, out


def tables(data, root, again, out):
    return subprocess.run([sys.executable, str(SCRIPT), "tables", str(data), str(root), str(again), str(out)], capture_output=True, text=True)


def test_the_two_runs_and_the_record_are_set_side_by_side(two_runs):
    data, root, again, out = two_runs
    p = tables(data, root, again, out)
    assert p.returncode == 0, p.stderr
    places = pd.read_csv(out / "long_answered_places.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert places[["name", "table", "long_read_kmers", "long_reads_over", "issue_at_this_place"]].values.tolist() == [
        ["run1", "stored run", "fetch_failed", "", "none"],
        ["run1", "every request answered", "not_carried", "8", "BASE_ERROR, high, score 6.0, S1+S4 (cp000002)"]]
    run = pd.read_csv(out / "long_answered_run.tsv", sep="\t").set_index(["table", "compared"])
    points = run.loc[("unsupported_points.tsv", "every column")]
    assert (points["rows_in_the_stored_run"], points["the_same"], points["only_in_the_stored_run"]) == (3, 2, 1)
    call = "the call: sequence, place, class, role, confidence, score and channel"
    row = run.loc[("issues.tsv", call)]
    assert (row["rows_in_the_stored_run"], row["rows_with_every_request_answered"], row["the_same"], row["only_with_every_request_answered"]) == (2, 3, 2, 1)
    assert run.loc[("issues.tsv", "the call and the text of summary and evidence"), "the_same"] == 1  # 7.0 and 7 are two texts
    assert run.loc[("NA19240_long.eval.cn_issues.tsv", "every column but the issue's number in its list"), "the_same"] == 1
    record = pd.read_csv(out / "long_answered_record.tsv", sep="\t").set_index("file")
    assert record["the_same_byte_for_byte"].to_dict() == {"run_long.json": "no", "run_short.json": "yes", "runs.tsv": "no",
                                                          "summary_long.json": "no", "verdicts.tsv": "yes"}
    assert record.loc["summary_long.json", ["cells", "cells_that_differ", "of_them_counts", "of_them_times_and_dates"]].tolist() == [2, 2, 1, 1]
    cells = pd.read_csv(out / "long_answered_cells.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert cells[["file", "row", "committed", "made_again", "kind"]].values.tolist() == [
        ["run_long.json", "finished", "2026-11-14 11:14:04", "2026-12-08 12:00:00", "date"],
        ["runs.tsv", "issues", "2", "3", "count"],
        ["summary_long.json", "issues", "2", "3", "count"],
        ["summary_long.json", "timings.total_s", "9.5", "2.5", "time"]]
    assert json.loads((out / "summary_long_answered.json").read_text())["issues"] == 3
    assert json.loads((out / "run_long_answered.json").read_text())["finished"] == "2026-12-08 12:00:00"


def test_a_table_of_the_scored_run_that_differs_is_an_error(two_runs):
    data, root, again, out = two_runs
    (again / "verdicts.tsv").write_text("score\tNA19240\n1\t45 of 81\n")
    p = tables(data, root, again, out)
    assert p.returncode == 1 and "verdicts.tsv" in p.stderr
    record = pd.read_csv(out / "long_answered_record.tsv", sep="\t").set_index("file")
    assert record.loc["verdicts.tsv", "cells_that_differ"] == 1
