#!/usr/bin/env python3
"""Where other assemblies of the person hold another number of copies than the release: what the sample's own reads hold there.

  discordances_by_the_reads.py SAMPLE SEGMENTS RUN_DIR OUT_DIR [--labels both]
                               [--release DIR --indexes DIR --reference FASTA]

Added on 2026-12-22, after the results of the three named samples had been seen. The comparison
"2 loss" of section 3.2 of the pre-registration (of the surplus copies of 5 kb and more that both
other assemblies lack, those the package finds) did not hold on any of the three, and this script
was written to see what the missed ones are. What it gives was looked at afterwards: it is no
declared number, it changes no call, and the declared verdicts stand as they are.

Why. The frozen scorer marks a discordance where the other assemblies hold the same number of
copies of most k-mers of a run of windows and that number is not the release's ("loss": they hold
fewer, a surplus copy in the release; "gain": more, a copy that the release lacks). A discordance
is found when copy-number issues cover half of it. One that is missed can be an error that the
package did not call, or a place where the other assemblies are wrong and the release is right.
The sample's own short reads can say which. The scored run keeps, for every window of 1 kb and
every number of copies m that the release holds of a k-mer, the number of such k-mers and the sum
of their read counts, and the depth of one copy. From these, over the windows of a discordance:

  reads_over_the_releases_copies                  the sum of the read counts over (the depth of one copy x the release's
                                                  copies): 1 where the reads hold what the release holds
  the_other_assemblies_over_the_releases_copies   the same for the other assemblies' copies, from the scorer's mean difference
  towards_the_release                             where the reads lie between the two: 0 at the other assemblies' number,
                                                  1 at the release's
  the_reads_hold                                  "the release's number" from 0.75 to 1.5, "the other assemblies' number" from
                                                  -0.5 to 0.25, "between" between the two, and "beyond" either outside them

The table also says whether one of the package's own copy-number segments of that direction
(`cn_segments.tsv`: the segments that became issues and those that it kept as anomalies of depth)
covers half of the discordance, and of what kind the one is that covers most.

The record of the held-out test on NA19240 looked at its twelve missed discordances the same way
(`../2026-11-14_na19240_heldout/after.py`, `after_missed_summary.tsv`), with the same two ratios.
Two columns here follow that record's rules, so that the tables can be set beside its own:
`reads_nearer_to` (the release or the other assemblies, by the midpoint) and
`copy_number_channel_holds` (the kind of the package's segments, of either direction as in that
record, that covers most of the discordance, or "no segment" where they cover under a tenth of it).

A discordance is no finding by itself, and its bases are not the bases of an error. The scorer
marks every stretch of the release whose k-mers the other assemblies hold at another number: where
the release holds one copy too many, the copy that is surplus and the copies that are not are all
marked. Which copy the reads point to is said by the package's issue and the list, once an event.

With --release, --indexes and --reference it says whether a discordance lies in one of the three
immunoglobulin loci. The samples are B-cell lines: in those loci the cells' own rearrangements
remove DNA, and the cells of a line need not all carry the same one, so a difference there between
assemblies, or between an assembly and the reads, is no plain assembly error. A discordance lies in
a locus when half or more of it aligns inside the locus on GRCh38 (minimap2 -x asm20; alignments of
1 kb or more at 95% identity or more). The loci are those of NCBI Gene on GRCh38.p14: IGK (gene
50802) NC_000002.12:88,857,361-90,235,368; IGH (3492) NC_000014.9:105,586,437-106,879,844; IGL
(3535) NC_000022.11:22,026,076-22,922,913. Each is cut out of the reference with 250 kb either side.

Reads SEGMENTS (the scorer's `*.segments.tsv`), RUN_DIR/windows.w1000.npz with its table of contigs,
RUN_DIR/summary.json (the depth of one copy) and RUN_DIR/cn_segments.tsv; so it runs before the
sample is cleaned. --indexes is a folder in which
the release's two indexes are, or are made (the sheets' folder; nothing is written beside the
release). Writes, into OUT_DIR:
  SAMPLE.discordances_by_the_reads.tsv          a row an assessable discordance of 5 kb and more by the labels asked for
  SAMPLE.discordances_by_the_reads.counts.tsv   by direction, found or missed, in a locus or not: what the reads hold
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
LARGE = 5_000  # the size from which section 3.2 counts a discordance
ASSESSABLE = 0.5  # under this share of it in the run's cannot-assess mask, as the scorer has it
HALF = 0.5
TENTH = 0.1  # the record of 2026-11-14: under this share covered, the copy-number channel holds no segment there
PAD = 250_000
LOCI = {"IGK": ("chr2", 88_857_361, 90_235_368), "IGH": ("chr14", 105_586_437, 106_879_844), "IGL": ("chr22", 22_026_076, 22_922_913)}  # 1-based, both ends in
IDENTITY, LONG_ENOUGH = 0.95, 1000
HOLD = ["beyond the other assemblies' number", "the other assemblies' number", "between", "the release's number", "beyond the release's number"]
NOT_LOOKED = "not looked at"
CHANNEL = ["CN", "CN_OR_DEPTH", "DEPTH", "IRREGULAR", "ABSENT", "no segment"]  # the kinds of the package's segments; it makes issues of the first two and of ABSENT


def the_reads_hold(towards: float) -> str:
    if not np.isfinite(towards):
        return ""
    if towards < -0.5:
        return HOLD[0]
    if towards <= 0.25:
        return HOLD[1]
    if towards < 0.75:
        return HOLD[2]
    return HOLD[3] if towards <= 1.5 else HOLD[4]


def by_the_reads(seg: pd.DataFrame, W: int, lam: float, n: np.ndarray, S: np.ndarray, win_start: dict[str, int]) -> pd.DataFrame:
    """For each discordance: the reads' copies and the other assemblies' copies, each over the release's copies."""
    m = np.arange(n.shape[1], dtype=float)  # column m: the k-mers that the release holds m times
    rows = []
    for r in seg.itertuples():
        a, b = win_start[r.contig] + r.start // W, win_start[r.contig] + -(-r.end // W)
        kmers, copies = float(n[a:b].sum()), float((n[a:b] * m).sum())
        reads = float(S[a:b].sum()) / (lam * copies) if copies else np.nan
        others = 1 + r.mean_delta * r.kmers / copies if copies else np.nan
        towards = (reads - others) / (1 - others) if copies and others != 1 else np.nan
        nearer = "" if not copies else ("the release" if abs(reads - 1) <= abs(reads - others) else "the other assemblies")
        rows.append({"mean_copies_in_the_release": round(copies / kmers, 2) if kmers else np.nan, "reads_over_the_releases_copies": round(reads, 3),
                     "the_other_assemblies_over_the_releases_copies": round(others, 3), "towards_the_release": round(towards, 3),
                     "the_reads_hold": the_reads_hold(towards), "reads_nearer_to": nearer})
    return pd.DataFrame(rows, index=seg.index)


def covered(seg: pd.DataFrame, cn: pd.DataFrame) -> pd.DataFrame:
    """The share of each discordance that the package's own segments of its direction cover, the kind of the one that covers most,
    and, as the record of 2026-11-14 has it, the kind whose segments together cover most (none where they cover under a tenth)."""
    by = {key: g for key, g in cn.groupby(["contig", "direction"])}
    either = {key: g for key, g in cn.groupby("contig")}  # that record took the segments of either direction
    over = lambda g, r: (np.minimum(g["end"].to_numpy(), r.end) - np.maximum(g["start"].to_numpy(), r.start)).clip(min=0)  # noqa: E731
    rows = []
    for r in seg.itertuples():
        g, e = by.get((r.contig, r.direction)), either.get(r.contig)
        ov = over(g, r) if g is not None else np.zeros(1)
        length = max(r.end - r.start, 1)
        share = float(ov.sum()) / length
        by_kind = pd.Series(over(e, r), index=e["kind"].to_numpy()).groupby(level=0).sum() if e is not None else pd.Series(dtype=float)
        holds = by_kind.idxmax() if len(by_kind) and by_kind.max() >= TENTH * length else "no segment"
        rows.append({"covered_by_the_packages_own_segments": round(share, 3), "kind_of_the_one_that_covers_most": g["kind"].iloc[int(ov.argmax())] if share > 0 else "",
                     "copy_number_channel_holds": holds})
    return pd.DataFrame(rows, index=seg.index)


def in_a_locus(paf_lines: list[str], offsets: dict[str, tuple[str, int]]) -> dict[str, tuple[str, float]]:
    """From alignments to the loci cut out of the reference (PAF): per stretch, the locus inside which most of it aligns, and that share.
    `offsets`: the name of a stretch cut out of the reference -> (locus, the 0-based position at which the stretch starts)."""
    cover: dict[tuple[str, str], np.ndarray] = {}
    for line in paf_lines:
        f = line.split("\t")
        if len(f) < 11:
            continue
        q, qlen, qs, qe, t, ts, te, match, block = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        locus, off = offsets[t]
        _, first, last = LOCI[locus]
        if block < LONG_ENOUGH or match < IDENTITY * block or te + off < first or ts + off >= last:
            continue  # short, unlike, or in the padding beside the locus
        cover.setdefault((q, locus), np.zeros(qlen, dtype=bool))[qs:qe] = True
    best: dict[str, tuple[str, float]] = {}
    for (q, locus), c in cover.items():
        if q not in best or c.mean() > best[q][1]:
            best[q] = (locus, round(float(c.mean()), 3))
    return best


def place(seg: pd.DataFrame, release: Path, indexes: Path, reference: Path) -> pd.DataFrame:
    """Each discordance against the three loci: its sequence cut out of the release, the loci out of the reference, and the two aligned."""
    sys.path.insert(0, str(HERE))
    from evidence_sheet import release_sequence, sh  # noqa: E402

    with tempfile.TemporaryDirectory() as tmp:
        loci, stretches, offsets = Path(tmp) / "loci.fa", Path(tmp) / "stretches.fa", {}
        regions = []
        for locus, (chrom, first, last) in LOCI.items():
            start = max(first - PAD, 1)
            length = int(next(line.split("\t")[1] for line in open(str(reference) + ".fai") if line.split("\t")[0] == chrom))
            regions.append(f"{chrom}:{start}-{min(last + PAD, length)}")
            offsets[regions[-1]] = (locus, start - 1)
        loci.write_text(sh(["samtools", "faidx", reference] + regions))
        with open(stretches, "w") as out:
            for i, r in zip(seg.index, seg.itertuples()):
                out.write(f">{i}\n{release_sequence(release, r.contig, r.start, r.end, indexes)}\n")
        paf = subprocess.run(["minimap2", "-x", "asm20", "-c", "--secondary=no", "-t", "4", str(loci), str(stretches)], capture_output=True, text=True, check=True).stdout
    best = in_a_locus(paf.splitlines(), offsets)
    found = [best.get(str(i), ("", 0.0)) for i in seg.index]
    return pd.DataFrame({"share_aligned_in_an_immunoglobulin_locus": [share for _, share in found],
                         "in_an_immunoglobulin_locus": [locus if share >= HALF else ("part of it" if share > 0 else "no") for locus, share in found]}, index=seg.index)


def counts(t: pd.DataFrame) -> pd.DataFrame:
    """By direction, found or missed, and in a locus or not: the discordances, their bases, and what the reads hold."""
    rows = []
    in_locus = t["in_an_immunoglobulin_locus"].isin(list(LOCI))
    looked = (t["in_an_immunoglobulin_locus"] != NOT_LOOKED).any()
    groups = [("every", pd.Series(True, index=t.index))] + ([("in an immunoglobulin locus", in_locus), ("in none", ~in_locus)] if looked else [])
    for direction in ("loss", "gain"):
        for found in ("every", "found", "missed"):
            for where, chosen in groups:
                g = t[(t["direction"] == direction) & chosen & ((found == "every") | (t["found"] == (found == "found")))]
                rows.append({"sample": t["sample"].iloc[0] if len(t) else "", "direction": direction,
                             "in_words": "the other assemblies hold fewer copies: a surplus copy in the release" if direction == "loss"
                             else "the other assemblies hold more copies: a copy that the release lacks",
                             "found_by_the_package": found, "where": where, "discordances": len(g), "bases": int(g["len"].sum()),
                             **{"the_reads_hold_" + h.replace("'", "").replace(" ", "_"): int((g["the_reads_hold"] == h).sum()) for h in HOLD},
                             "reads_nearer_to_the_release": int((g["reads_nearer_to"] == "the release").sum()),
                             "half_or_more_covered_by_the_packages_own_segments": int((g["covered_by_the_packages_own_segments"] >= HALF).sum()),
                             **{"channel_holds_" + k.replace(" ", "_"): int((g["copy_number_channel_holds"] == k).sum()) for k in CHANNEL}})
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sample")
    ap.add_argument("segments", type=Path, help="the scorer's table of discordances (*.segments.tsv)")
    ap.add_argument("run_dir", type=Path, help="the scored run's folder")
    ap.add_argument("out", type=Path)
    ap.add_argument("--labels", default="both", help="the label set of the scorer to take: both (two other assemblies agree) or one assembly's name")
    ap.add_argument("--release", type=Path, help="the folder of the release's FASTA files")
    ap.add_argument("--indexes", type=Path, help="a folder with the release's two indexes, or in which they are made")
    ap.add_argument("--reference", type=Path, help="GRCh38, indexed, with chromosomes named chr2, chr14 and chr22")
    a = ap.parse_args()
    seg = pd.read_csv(a.segments, sep="\t")
    seg = seg[(seg["labels"] == a.labels) & (seg["len"] >= LARGE) & (seg["masked"] < ASSESSABLE)].reset_index(drop=True)
    z = np.load(a.run_dir / "windows.w1000.npz")
    contigs = pd.read_csv(a.run_dir / "windows.w1000.contigs.tsv", sep="\t", dtype={"name": str})
    depth = float(json.loads((a.run_dir / "summary.json").read_text())["depth_per_copy"])  # the run's own depth of one copy, as that record took it
    t = pd.concat([seg[["contig", "start", "end", "direction", "len", "kmers", "frac", "mean_delta", "masked", "found", "found_high"]],
                   by_the_reads(seg, int(z["W"]), depth, z["n"], z["S"], dict(zip(contigs["name"], contigs["win_start"].astype(int)))),
                   covered(seg, pd.read_csv(a.run_dir / "cn_segments.tsv", sep="\t"))], axis=1)
    if a.release and a.indexes and a.reference:
        a.indexes.mkdir(parents=True, exist_ok=True)
        t = pd.concat([t, place(seg, a.release, a.indexes, a.reference)], axis=1)
    else:
        t["share_aligned_in_an_immunoglobulin_locus"], t["in_an_immunoglobulin_locus"] = "", NOT_LOOKED
    t.insert(0, "sample", a.sample)
    t.insert(1, "labels", a.labels)
    a.out.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out / f"{a.sample}.discordances_by_the_reads.tsv", sep="\t", index=False, lineterminator="\n")
    c = counts(t)
    c.to_csv(a.out / f"{a.sample}.discordances_by_the_reads.counts.tsv", sep="\t", index=False, lineterminator="\n")
    for direction in ("loss", "gain"):
        g = t[t["direction"] == direction]
        missed = g[~g["found"]]
        print(f"{a.sample}: {direction}: {int(g['found'].sum())} of {len(g)} found; of the {len(missed)} missed the reads hold the other assemblies' number at "
              f"{int(missed['the_reads_hold'].isin(HOLD[:2]).sum())} and the release's at {int(missed['the_reads_hold'].isin(HOLD[3:]).sum())}; "
              f"in an immunoglobulin locus: {int(g['in_an_immunoglobulin_locus'].isin(list(LOCI)).sum())} ({int(missed['in_an_immunoglobulin_locus'].isin(list(LOCI)).sum())} of the missed)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
