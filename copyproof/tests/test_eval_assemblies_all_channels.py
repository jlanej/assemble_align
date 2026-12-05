"""The scorer's companion (scripts/eval_assemblies_all_channels.py): the tables of the frozen
scorer, with the copy-number issues that a long-read audit has marked S1+S4 counted as well.

The synthetic trio of test_eval_assemblies.py again, scored against the same two "assemblies".
No long reads are simulated: one high-confidence copy-number issue of the run is marked S1+S4 by
hand, as the audit marks an issue it has looked at."""

import filecmp
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from copyproof import sim
from copyproof.pipeline import Config, run
from copyproof.reads import ReadSource

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
TABLES = ("cn_scores.tsv", "cn_issues.tsv", "segments.tsv", "missing_clusters.tsv", "unread_kmers.tsv")
CN_CLASSES = ["COLLAPSE", "EXPANSION", "UNSUPPORTED"]


def test_issues_marked_by_the_long_read_audit_are_counted(tmp_path, cpk):
    d = tmp_path
    rng = np.random.default_rng(11)
    c = sim.make_case(rng)
    paths = sim.write_case(c, d, rng)
    child, mother = c["child_truth"], c["mother"]
    sim.write_fasta(d / "good.fa", {"A": child["A"], "B": child["B"]})
    sim.write_fasta(d / "shared.fa", {"A": mother["A"], "B": child["B"]})
    for name in ("good", "shared"):
        subprocess.run([cpk, "count", "--exact", "true", "--out", str(d / name), "--k", "31", "--sample", "4", "--threads", "2",
                        "--genome-size", "4m", str(d / f"{name}.fa")], check=True, capture_output=True)
    cfg = Config(
        out=str(d / "out"), asm=[("mat", str(paths["mat"])), ("pat", str(paths["pat"]))],
        reads=ReadSource([str(paths["child"])]),
        parents={"mat": ReadSource([str(paths["mother"])]), "pat": ReadSource([str(paths["father"])]),
                 "good": str(d / "good.cpkdb"), "shared": str(d / "shared.cpkdb")},
        genome_size="4m", threads=4, cards=0,
    )
    run(cfg)

    # the same run as a long-read audit would leave it: one high-confidence copy-number issue marked S1+S4
    marked = d / "marked_run"
    marked.mkdir()
    for name in ("summary.json", "cannot_assess.bed", "missing_clusters.tsv"):
        shutil.copy(d / "out" / name, marked / name)
    issues = pd.read_csv(d / "out" / "issues.tsv", sep="\t")
    high = issues[(issues["channel"] == "S1") & issues["class"].isin(CN_CLASSES) & (issues["confidence"] == "high")]
    assert len(high) >= 2
    issues.loc[high.index[0], "channel"] = "S1+S4"
    issues.to_csv(marked / "issues.tsv", sep="\t", index=False)

    def score(script: str, run_dir: Path, prefix: Path) -> None:
        subprocess.run([sys.executable, str(SCRIPTS / script), "--run", str(run_dir), "--scan", str(d / "out" / "scan"),
                        "--refs", "good", "shared", "--out", str(prefix)], check=True, capture_output=True)

    def high_confidence(prefix: str) -> int:
        return json.loads((d / f"{prefix}.json").read_text())["high_confidence_cn_issues"]

    score("eval_assemblies.py", d / "out", d / "plain")
    score("eval_assemblies.py", marked, d / "marked")
    frozen = {t: (d / f"marked.{t}").read_bytes() for t in TABLES}
    score("eval_assemblies_all_channels.py", marked, d / "marked")  # writes marked.all_channels.*
    score("eval_assemblies_all_channels.py", d / "out", d / "plain")  # writes plain.all_channels.*

    # the frozen scorer leaves the marked issue out; the companion counts it
    assert high_confidence("plain") == len(high)
    assert high_confidence("marked") == len(high) - 1
    assert high_confidence("marked.all_channels") == len(high)
    for t in TABLES:
        # with the mark counted, every table is the one the frozen scorer writes for the run without the mark
        assert filecmp.cmp(d / f"plain.{t}", d / f"marked.all_channels.{t}", shallow=False), t
        # where no issue is marked, the two scripts write the same tables
        assert filecmp.cmp(d / f"plain.{t}", d / f"plain.all_channels.{t}", shallow=False), t
        # and the companion writes beside the frozen scorer's tables, not over them
        assert (d / f"marked.{t}").read_bytes() == frozen[t], t
