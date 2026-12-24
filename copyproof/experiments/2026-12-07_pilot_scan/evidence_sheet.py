#!/usr/bin/env python3
"""The release's own long reads at a listed place, base by base: one sheet a place.

  evidence_sheet.py SAMPLE SAMPLE_DIR RELEASE_DIR LIST.tsv OUT_DIR [--fetch] [--id ID ...] [--limit N] [--tables-only]

Added on 2026-12-21, after the pre-registration (PREREGISTRATION.md, section 7). It makes no call
and applies no rule. It shows, for a place that `the_list.py` lists, what a reader would otherwise
have to open a genome browser for: HPRC's own alignment of the release's HiFi reads to the release,
over the place and some bases either side, with

  - the release's sequence, and each alignment of a long read as a row: where it holds the
    release's base, where another, where none, where more, and where it is cut off;
  - every position of the drawn stretch at which a quarter or more of the reads there, and two at
    least, do not hold the release's base. The aligner may put a difference some bases aside of
    the place the k-mers name, above all an insertion in a repeat, so the whole stretch is searched;
  - the versions that the reads hold at those positions and 3 bases either side, written out, each
    with its number of reads. A read holds the release's sequence when it does so at all of them;
    what a read holds between two such positions that lie apart is not compared, so that a chance
    error of one read is not counted. Where no position differs, the reads are compared over the
    place itself, and a read that differs anywhere in it is counted as holding something else;
  - the sentence of the short reads, and the answer of the declared long-read check.

Why. The package's card of a wrong base, a missing allele or a join shows the 20 kb around the
place and a mark at it, and nothing of the claim itself.

Which places. `BASE_ERROR` and `MISSING_ALLELE` of the scored run are drawn from the reads that the
long-read check fetched and keeps (`adjudication/reads_at_placements.bam`): no track is needed. The
places that only the run with long reads has, its wrong bases and its joins, have no kept reads.
With --fetch their reads are read once from HPRC's alignment, some 150 bases around each place,
into OUT_DIR/reads_at_places.bam, by the function the long-read check itself fetches with. A place
is drawn only where the reads used were fetched for the whole stretch drawn, by the list of
stretches that the fetch wrote beside them: a sheet without reads would read as "no read lies
here". A join is drawn over a wider stretch and without letters; one too long to draw whole gets a
sheet for each of its edges. Missing haplotypes are not drawn here.

Reads and alignments. A read that the aligner split in two pieces is one read. At a join it is
counted once: as running through if a piece of it runs through the whole stretch drawn, else as cut
off if a piece is cut off in it, else as ending in it. At a base-level place it is counted by its
primary piece.

Positions. The list's `start` and `end` count from 0 and leave the end out, as a BED file does, and
this script's table repeats them so. Every other position, on the sheets and in the table, counts
from 1 and includes the end, as a genome browser shows it.

Nothing is written beside the release's files or the kept reads: the indexes that samtools needs
of the release's sequences are made in OUT_DIR.

A copy-number issue (`EXPANSION`, `COLLAPSE`, `UNSUPPORTED`) gets another sheet, its depth: along
every stretch of the release that holds the issue's k-mers, how many of the long reads lie there,
set against the long reads' count of one copy in ordinary sequence. The reads are those the
long-read check fetched for its copy check and keeps (`adjudication/reads_at_copies.bam`: each read
once, where HPRC's alignment puts it). Where a release holds a copy more than its reads, the reads
of the true copies are spread over one stretch too many, and the depth shows it.

The corrections. At a wrong base or a missing allele the sheet's positions are also written as a
table, a row a position: what the release has, what the commonest other version of the reads is,
and how many of the reads there hold it (SAMPLE.corrections.tsv). Where nearly all reads hold the
other version, over three quarters of them, the reads' version is what the release should hold at
that position. Bases of the release that the reads lack one after the other are one row, from the
first to the last. A position that two rows of the list name is written once. With --tables-only
the tables are written and no sheet is drawn.

Writes OUT_DIR/SAMPLE.RUN.ID.reads.png or .depth.png, and OUT_DIR/SAMPLE.evidence.tsv: per place,
how many long reads lie at it, how many cover the positions compared, how many of those hold the
release's sequence there, the commonest other version and its reads, and the positions that differ;
for a join, over the stretch drawn, the reads that run through all of it, are cut off in it or end
in it; for a copy-number issue the depth of each stretch as a share of one copy.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import re
import subprocess
import sys
import textwrap
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
COLOUR = {"A": "#2e8b57", "C": "#1f5fbf", "G": "#b8860b", "T": "#c0392b", "N": "#555555"}
BASES, JOINS, COPIES = ("BASE_ERROR", "MISSING_ALLELE"), ("FALSE_JOIN", "UNSUPPORTED_JOIN"), ("EXPANSION", "COLLAPSE", "UNSUPPORTED")
MAX_STRETCHES, BINS = 6, 240  # stretches drawn for a copy-number issue, the longest first after its own; points along each
MAX_ROWS = 36  # alignments drawn; the counts are of all
MARGIN, LETTERS = 30, 160  # bases drawn either side of a base-level place; the widest stretch that is drawn with its letters
JOIN_MARGIN, MAX_JOIN_COLUMNS = 150, 1500
LONG_JOIN_EDGE = 300  # of a join longer than can be drawn, this many bases inside each edge are drawn, and JOIN_MARGIN outside
WRITTEN_OUT = 60  # the reads' versions are written on the sheet where the stretches compared are no longer than this
EDGE = 3  # bases either side of a position that differs (or, where none does, of the place) over which the reads' versions are compared
CLIP = 20  # a read is taken as cut off where its alignment leaves this many of its bases out
SHARE = 0.25  # a position is named when this share of the reads there does not hold the release's base
NEARLY_ALL = 0.75  # over this share of the reads there, a version is held by nearly all of them (as in the long-read record)
CORRECTIONS = ["sample", "contig", "position", "to", "change", "the_release_has", "the_reads_have", "reads_with_it", "reads_with_the_releases", "reads_there",
               "how_many", "run", "id", "class", "listed", "a_change_in_part_of_the_cells", "also_named_by"]
AROUND = 150  # bases fetched either side of a place that has no kept reads
COLUMNS = ["sample", "run", "id", "class", "contig", "start", "end", "drawn_from", "drawn_to", "long_reads_at_the_place", "compared_at", "compared_where",
           "long_reads_over_the_place", "reading_the_releases_sequence", "reading_something_else", "the_releases_version",
           "commonest_other_version", "its_reads", "cut_off_at_the_place", "ending_at_the_place", "lowest_mapping_quality",
           "positions_that_differ", "stretches_that_hold_its_kmers", "long_reads_over_each_stretch_as_a_share_of_one_copy", "sheet"]


def sh(cmd: list) -> str:
    return subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=True).stdout


def release_sequence(release_dir: Path, contig: str, a: int, b: int, own: Path) -> str:
    """A stretch of the release. Nothing is written beside the release's files: left to itself, samtools writes a
    block index (.gzi) beside a compressed file that has none, and writes the file's .fai again with it. So the
    two indexes that samtools reads are made once in `own`, the folder of the sheets, and it is told where they are."""
    for fa in sorted(release_dir.glob("*.fa.gz")):
        if contig in {line.split("\t")[0] for line in open(str(fa) + ".fai")}:
            fai, gzi = own / (fa.name + ".fai"), own / (fa.name + ".gzi")
            if not (fai.is_file() and gzi.is_file()):
                for index in (fai, gzi):
                    index.unlink(missing_ok=True)
                sh(["samtools", "faidx", "--fai-idx", fai, "--gzi-idx", gzi, fa])  # with neither index there, samtools makes both
                if fai.read_bytes() != Path(str(fa) + ".fai").read_bytes():
                    print(f"note: the index that samtools makes of {fa.name} differs from the one beside the file; the sheets use the one made here", file=sys.stderr)
            return "".join(sh(["samtools", "faidx", "--fai-idx", fai, "--gzi-idx", gzi, fa, f"{contig}:{a + 1}-{b}"]).split("\n")[1:]).upper()
    raise SystemExit(f"{contig} is in no file of {release_dir}")


def read_row(fields: list[str], a: int, b: int, ref: str) -> dict | None:
    """One alignment record over [a, b): per position what the read holds ('.' the release's base, a letter another,
    '-' none), what it holds more (insertions, before a position), and where it is cut off."""
    flag, pos, mapq, cigar, seq = int(fields[1]), int(fields[3]) - 1, int(fields[4]), fields[5], fields[9]
    cells, ins, clips, r, q = {}, {}, [], pos, 0
    ops = [(int(n), o) for n, o in CIGAR.findall(cigar)]
    for n, o in ops:
        if o in "SH":
            if n >= CLIP and a <= r < b:
                clips.append(r)
            q += n if o == "S" else 0
        elif o in "=XM":
            lo, hi = max(r, a), min(r + n, b)
            for p in range(lo, hi):
                base = seq[q + p - r] if seq != "*" else "?"
                cells[p] = "." if (o == "=" or (o == "M" and base == ref[p - a])) else base
            r += n
            q += n
        elif o == "I":
            if a <= r < b:
                ins[r] = seq[q:q + n] if seq != "*" else "?" * n
            q += n
        elif o in "DN":
            for p in range(max(r, a), min(r + n, b)):
                cells[p] = "-"
            r += n
    if not cells:
        return None
    return {"name": fields[0], "strand": "-" if flag & 16 else "+", "mapq": mapq, "supplementary": bool(flag & 0x800), "cells": cells, "ins": ins,
            "clips": clips, "start": pos, "end": r}


def reads_over(bam: Path, contig: str, a: int, b: int, ref: str) -> list[dict]:
    """Every primary or supplementary record of a local BAM over [a, b)."""
    rows = [read_row(line.split("\t"), a, b, ref) for line in sh(["samtools", "view", "-F", "0x100", bam, f"{contig}:{a + 1}-{b}"]).splitlines()]
    return [r for r in rows if r is not None]


def fetched_regions(bam: Path) -> dict[str, list[tuple[int, int]]]:
    """The stretches whose reads a local BAM holds, as the function that fetched it wrote them down beside it."""
    out: dict[str, list[tuple[int, int]]] = {}
    bed = bam.with_suffix(".regions.bed")
    if bed.is_file():
        for line in open(bed):
            c, s, e = line.rstrip("\n").split("\t")[:3]
            out.setdefault(c, []).append((int(s), int(e)))
    return out


def holds(regions: dict, contig: str, a: int, b: int) -> bool:
    """Were the reads over all of [a, b) fetched?"""
    return any(s <= a and b <= e for s, e in regions.get(contig, []))


def one_a_read(rows: list[dict]) -> list[dict]:
    """Each read once: one that is aligned in two pieces over the same stretch is taken by its primary piece."""
    seen, out = set(), []
    for r in sorted(rows, key=lambda r: r["supplementary"]):
        if r["name"] not in seen:
            seen.add(r["name"])
            out.append(r)
    return out


def where_reads_differ(rows: list[dict], a: int, n: int) -> list[int]:
    """The positions of the drawn stretch at which a quarter or more of the reads there, and two at least, do not hold the
    release's base, or hold more before it. What reads hold before the first drawn base is not asked: the base before it
    is not drawn."""
    out = []
    for p in range(a, a + n):
        there = [r for r in rows if p in r["cells"]]
        other = sum(1 for r in there if r["cells"][p] != ".")
        more = sum(1 for r in there if p in r["ins"]) if p > a else 0
        if there and max(other, more) >= max(2, SHARE * len(there)):
            out.append(p)
    return out


def compared(apart: list[int], a: int, b: int, start: int, end: int) -> list[tuple[int, int]]:
    """The stretches over which the reads' versions are compared: EDGE bases either side of every position that differs,
    joined where they meet. Where no position differs, the place itself with EDGE bases either side."""
    if not apart:
        return [(max(a, start - EDGE), min(b, max(end, start + 1) + EDGE))]
    out: list[tuple[int, int]] = []
    for p in apart:
        lo, hi = max(a, p - EDGE), min(b, p + EDGE + 1)
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


def version(row: dict, ref: str, a: int, spans: list[tuple[int, int]]) -> str | None:
    """What a read holds over the stretches compared, insertions in lower case and '..' between stretches that lie
    apart; None when it does not cover all of them."""
    parts = []
    for lo, hi in spans:
        out = []
        for p in range(lo, hi):
            c = row["cells"].get(p)
            if c is None:
                return None
            if p in row["ins"] and p > lo:
                out.append(row["ins"][p].lower())
            out.append("" if c == "-" else (ref[p - a] if c == "." else c))
        parts.append("".join(out))
    return "..".join(parts)


def differs(row: dict, spans: list[tuple[int, int]]) -> bool:
    return any(row["cells"].get(p, ".") != "." or (p in row["ins"] and p > lo) for lo, hi in spans for p in range(lo, hi))


def differences(over: list[dict], ref: str, a: int, spans: list[tuple[int, int]]) -> list[dict]:
    """Every position of the stretches at which a quarter or more of the reads there, and two at least, differ from the
    release: what the release has, and what the reads have, the commonest first."""
    out = []
    for lo, hi in spans:
        for p in range(lo, hi):
            there = [r for r in over if p in r["cells"]]
            c = Counter(r["cells"][p] for r in there)
            n = len(there)
            if n and n - c["."] >= max(2, SHARE * n):
                out.append({"position": p + 1, "change": "another base", "the_release_has": ref[p - a], "reads_there": n, "reads_with_the_releases": c["."],
                            "the_reads_have": [(k, v) for k, v in c.most_common() if k != "."]})
            more = Counter(r["ins"][p] for r in there if p in r["ins"] and p > lo)
            if sum(more.values()) >= max(2, SHARE * n):
                out.append({"position": p + 1, "change": "more bases before it", "the_release_has": "", "reads_there": n,
                            "reads_with_the_releases": n - sum(more.values()), "the_reads_have": more.most_common()})
    return out


def positions_that_differ(over: list[dict], ref: str, a: int, spans: list[tuple[int, int]]) -> list[str]:
    """The same in words."""
    said = []
    have = lambda v: "has" if v == 1 else "have"  # noqa: E731
    for d in differences(over, ref, a, spans):
        if d["change"] == "another base":
            what = ", ".join(f"{v} {have(v)} {k}" if k != "-" else f"{v} {have(v)} no base there" for k, v in d["the_reads_have"])
            said.append(f"at {d['position']:,} the release has {d['the_release_has']}; of {d['reads_there']} reads, {d['reads_with_the_releases']} "
                        f"{have(d['reads_with_the_releases'])} {d['the_release_has']}, {what}")
        else:
            said.append(f"before {d['position']:,}: {sum(v for _, v in d['the_reads_have'])} of {d['reads_there']} reads hold bases that the release lacks")
    return said


def corrections(it: dict, sample: str, contig: str, found: list[dict]) -> list[dict]:
    """What the reads have where the release has something else, a row a position: the commonest other version at the
    position and how many of the reads there hold it. Nearly all is over three quarters of them, as in the long-read
    record; a position is named from a quarter."""
    out: list[dict] = []
    for d in found:
        version, n = d["the_reads_have"][0]
        row = {"sample": sample, "contig": contig, "position": d["position"], "to": d["position"], "change": "no base" if version == "-" else d["change"],
               "the_release_has": d["the_release_has"], "the_reads_have": "" if version == "-" else version, "reads_with_it": n,
               "reads_with_the_releases": d["reads_with_the_releases"], "reads_there": d["reads_there"],
               "how_many": "nearly all" if n > NEARLY_ALL * d["reads_there"] else "about half or fewer",
               "run": it["run"], "id": it["id"], "class": it["class"], "listed": it.get("listed", ""),
               "a_change_in_part_of_the_cells": it.get("a_change_in_part_of_the_cells", "")}
        last = out[-1] if out else None
        # bases that the reads lack one after the other are one row: the fewest reads that lack one, of the most that lie there
        if last and row["change"] == last["change"] == "no base" and row["position"] == last["to"] + 1 and row["how_many"] == last["how_many"]:
            last.update(to=row["position"], the_release_has=last["the_release_has"] + row["the_release_has"], reads_with_it=min(last["reads_with_it"], n),
                        reads_with_the_releases=max(last["reads_with_the_releases"], row["reads_with_the_releases"]),
                        reads_there=max(last["reads_there"], row["reads_there"]))
        else:
            out.append(row)
    return out


def summarise(rows: list[dict], ref: str, a: int, start: int, end: int, join: bool) -> dict:
    """The counts of a place, in reads. For a join: over the whole stretch drawn, the reads that run through all of it,
    those that are cut off in it, and those that end in it. For a base-level place: the reads that cover the positions
    compared, and what they hold there."""
    b = a + len(ref)
    names = {r["name"] for r in rows}
    if join:
        through = {r["name"] for r in rows if not r["clips"] and r["start"] <= a and r["end"] >= b}
        cut = {r["name"] for r in rows if r["clips"]} - through
        return {"long_reads_at_the_place": len(names), "long_reads_over_the_place": len(through), "cut_off_at_the_place": len(cut),
                "ending_at_the_place": len(names - through - cut), "lowest_mapping_quality": min((r["mapq"] for r in rows), default=""),
                "other": [r for r in rows if r["name"] not in through], "same": [r for r in rows if r["name"] in through],
                "said": positions_that_differ(rows, ref, a, [(a, b)]), "versions": Counter()}
    apart = where_reads_differ(rows, a, len(ref))
    spans = compared(apart, a, b, start, end)
    over = one_a_read([r for r in rows if version(r, ref, a, spans) is not None])
    other, same = [r for r in over if differs(r, spans)], [r for r in over if not differs(r, spans)]
    versions = Counter(version(r, ref, a, spans) for r in over)
    release = "..".join(ref[lo - a:hi - a] for lo, hi in spans)
    top = next(((v, n) for v, n in versions.most_common() if v != release), ("", 0))
    return {"long_reads_at_the_place": len(names), "long_reads_over_the_place": len(over), "compared_at": "; ".join(f"{lo + 1}-{hi}" for lo, hi in spans),
            "differences": differences(over, ref, a, spans),
            "compared_where": "the positions that differ" if apart else "the place", "reading_the_releases_sequence": len(same),
            "reading_something_else": len(other), "the_releases_version": release, "commonest_other_version": top[0], "its_reads": top[1],
            "said": positions_that_differ(over, ref, a, spans), "lowest_mapping_quality": min((r["mapq"] for r in over), default=""),
            "other": other, "same": same, "versions": versions}


def ticks(a: int, n: int) -> tuple[list[int], list[str]]:
    """Ticks at round positions that count from 1, for an axis that counts from 0."""
    step = next((s for s in (5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000) if n / s <= 9), 100000)
    xs = [x for x in range(a, a + n) if (x + 1) % step == 0]
    return xs, [f"{x + 1:,}" for x in xs]


def draw(path: Path, head: list[str], contig: str, a: int, ref: str, start: int, end: int, s: dict, join: bool, place: tuple[int, int] | None = None) -> None:
    """One sheet of reads over [a, a + len(ref)); [start, end) is the part of the place that lies in it, `place` the whole place."""
    n_cols = len(ref)
    letters = n_cols <= LETTERS
    shown = (s["other"] + s["same"])[:MAX_ROWS]
    fig_w = max(11, n_cols * 0.105) if letters else 14
    lines = [x for t in head for x in textwrap.wrap(t, width=int(fig_w * 14.5), subsequent_indent="      ")]
    for t in s["said"][:4]:
        lines += textwrap.wrap("  " + t, width=int(fig_w * 14.5), subsequent_indent="      ")
    if len(s["said"]) > 4:
        lines.append(f"  and {len(s['said']) - 4} more positions, in the table")
    release = s.get("the_releases_version", "")
    if s["versions"] and len(release) > WRITTEN_OUT:
        lines.append(f"  (the reads' versions over {len(release)} bases are not written out: see the rows)")
    elif s["versions"]:
        short = lambda v: v if len(v) <= 120 else v[:117] + "..."  # noqa: E731
        at = re.sub(r"\d+", lambda m: f"{int(m.group()):,}", s["compared_at"])
        lines += textwrap.wrap(f"what the reads hold at {at}, {s['compared_where']} and {EDGE} bases either side (insertions in lower case"
                               + ("; '..' between stretches that lie apart" if ".." in release else "") + "):", width=int(fig_w * 14.5), subsequent_indent="      ")
        lines += ["    " + f"{short(v)}  in {n} read{'s' if n != 1 else ''}" + ("   (the release's own sequence)" if v == release else "") for v, n in s["versions"].most_common(4)]
        if release not in s["versions"]:
            lines.append(f"    {short(release)}  in 0 reads   (the release's own sequence)")
    head_h = 0.25 + 0.135 * len(lines)
    fig_h = head_h + 1.55 + 0.17 * (len(shown) + 2)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.set_xlim(a - 0.5, a + n_cols - 0.5)
    ax.set_ylim(-(len(shown) + 1.6), 1.6)
    ax.axvspan(start - 0.5, max(end, start + 1) - 0.5, color="#f3e9c6", zorder=0)  # the columns start to end - 1 hold the place
    size = 7.5 if n_cols <= 110 else 6
    if letters:
        for p in range(a, a + n_cols):
            ax.text(p, 0.6, ref[p - a], ha="center", va="center", fontsize=size, family="monospace", color=COLOUR.get(ref[p - a], "#555"), fontweight="bold")
    else:  # too wide for letters: the release is a line, red where it holds N
        for p in range(a, a + n_cols):
            if ref[p - a] == "N":
                ax.plot([p - 0.5, p + 0.5], [0.6, 0.6], color="#c0392b", lw=3, solid_capstyle="butt")
        if "N" in ref:
            ax.text(a + n_cols - 1, 1.15, "red on the release's line: N", ha="right", va="center", fontsize=6.5, color="#c0392b")
        ax.plot([a - 0.5, a + n_cols - 0.5], [0.6, 0.6], color="#888", lw=1, zorder=0)
    ax.text(a - 0.012 * n_cols, 0.6, "the release", ha="right", va="center", fontsize=8)
    for y, r in enumerate(shown, start=1):
        xs = sorted(r["cells"])
        ax.plot([xs[0] - 0.4, xs[-1] + 0.4], [-y, -y], color="#d9d9d4", lw=5.5, solid_capstyle="butt", zorder=1)
        for p, c in r["cells"].items():
            if c == "-":
                ax.plot([p - 0.5, p + 0.5], [-y, -y], color="white", lw=5.5, solid_capstyle="butt", zorder=2)
                ax.plot([p - 0.5, p + 0.5], [-y, -y], color="black", lw=1.6, zorder=3)
            elif c != ".":
                if letters:
                    ax.text(p, -y, c, ha="center", va="center", fontsize=size, family="monospace", color="white", zorder=4,
                            bbox=dict(boxstyle="square,pad=0.12", fc=COLOUR.get(c, "#555"), ec="none"))
                else:
                    ax.plot([p, p], [-y - 0.36, -y + 0.36], color=COLOUR.get(c, "#555"), lw=1.4, zorder=4)
        for p, seq in r["ins"].items():
            ax.plot([p - 0.5, p - 0.5], [-y - 0.42, -y + 0.42], color="#7b2d8e", lw=2.2 if letters else 1.2, zorder=5)
            if letters:
                ax.text(p - 0.5, -y + 0.05, f"+{len(seq)}" if len(seq) > 3 else "+" + seq, ha="left", va="center", fontsize=5.5, color="#7b2d8e", zorder=5)
        for p in r["clips"]:
            ax.plot([p, p], [-y - 0.45, -y + 0.45], color="#c0392b", lw=2.5, zorder=6)
        if join:  # the label is of this alignment; the counts above are of reads
            label = "cut off" if r["clips"] else ("runs through" if r["start"] <= a and r["end"] >= a + n_cols else "ends here")
        else:
            label = "differs" if r in s["other"] else "as the release"
        ax.text(a - 0.012 * n_cols, -y, f"{label}  {r['strand']}  q{r['mapq']}", ha="right", va="center", fontsize=6, color="#8a4b00" if r in s["other"] else "#555")
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    legend = ("Each row is one alignment of a long read, and a read that is aligned in two pieces has two rows: grey where it holds the release's base, "
              + ("a letter" if letters else "a coloured mark")
              + " where it holds another, a black line where it has none, a purple mark where it holds more, a red bar where it is cut off. "
              "Left of a row: + or - is the strand, q the aligner's mapping quality (low where both haplotypes of the release hold the same sequence).")
    legend = textwrap.wrap(legend, width=int(fig_w * 13))
    whole = place or (start, end)
    shaded = f"the place of the issue is shaded: {start + 1:,}-{end:,}" if whole == (start, end) else (
        f"the place of the issue, {whole[0] + 1:,}-{whole[1]:,}, is shaded where it lies in the stretch drawn")
    ax.set_xlabel(f"{contig}, position ({shaded})\n" + "\n".join(legend), fontsize=7.2)
    xs, labels = ticks(a, n_cols)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels)
    ax.tick_params(axis="x", labelsize=7)
    fig.text(0.01, 1 - 0.06 / fig_h, "\n".join(lines), ha="left", va="top", fontsize=7.6, family="monospace")
    fig.subplots_adjust(top=1 - head_h / fig_h, bottom=1.15 / fig_h, left=0.16, right=0.99)
    if len(s["other"]) + len(s["same"]) > len(shown):
        ax.text(a + n_cols - 1, -(len(shown) + 1.1), f"{len(s['other']) + len(s['same']) - len(shown)} more alignments not drawn", ha="right", fontsize=6.5, color="#555")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def depth_along(bam: Path, contig: str, start: int, end: int) -> np.ndarray:
    """How many of the kept long reads lie over each base of a stretch."""
    d = np.zeros(max(end - start, 1), dtype=np.int32)
    for line in sh(["samtools", "depth", "-a", "-r", f"{contig}:{start + 1}-{end}", bam]).splitlines():
        _, pos, n = line.split("\t")
        if start < int(pos) <= end:
            d[int(pos) - 1 - start] = int(n)
    return d


def draw_depth(path: Path, head: list[str], stretches: list[tuple], depths: list[np.ndarray], one_copy: float, own: tuple) -> None:
    fig_w = 12
    lines = [x for t in head for x in textwrap.wrap(t, width=int(fig_w * 14.5), subsequent_indent="      ")]
    head_h = 0.25 + 0.135 * len(lines)
    fig_h = head_h + 0.9 + 1.25 * len(stretches)
    fig, axes = plt.subplots(len(stretches), 1, figsize=(fig_w, fig_h), squeeze=False)
    top = max([one_copy * 2.2] + [float(np.percentile(d, 99)) * 1.1 for d in depths])
    for ax, (contig, start, end), d in zip(axes[:, 0], stretches, depths):
        step = max(1, len(d) // BINS)
        binned = d[:len(d) // step * step].reshape(-1, step).mean(axis=1) if len(d) >= step else d.astype(float)
        x = start + 1 + (np.arange(len(binned)) + 0.5) * step  # positions that count from 1
        ax.fill_between(x, binned, step="mid", color="#9fb6cd", lw=0)
        for share, style in ((1.0, "-"), (0.5, "--")):
            ax.axhline(one_copy * share, color="#444", lw=0.8, ls=style)
        if top <= one_copy * 12:  # on a taller axis the two lines lie on the floor and their names on each other
            ax.text(end, one_copy, " one copy", va="center", ha="left", fontsize=6.5, color="#444")
            ax.text(end, one_copy / 2, " half", va="center", ha="left", fontsize=6.5, color="#444")
        ax.set_xlim(start + 1, end)
        ax.set_ylim(0, top)
        ax.set_ylabel("long reads", fontsize=7)
        ax.tick_params(labelsize=6.5)
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        mine = " (the place of the issue)" if (contig, start, end) == own else ""
        ax.set_title(f"{contig}:{start + 1:,}-{end:,}{mine}: {float(d.mean()) / one_copy:.2f} of one copy on average", fontsize=7.5, loc="left", pad=2)
        for side in ("right", "top"):
            ax.spines[side].set_visible(False)
    fig.text(0.01, 1 - 0.06 / fig_h, "\n".join(lines), ha="left", va="top", fontsize=7.6, family="monospace")
    fig.subplots_adjust(top=1 - (head_h + 0.25) / fig_h, bottom=0.35 / fig_h, left=0.07, right=0.93, hspace=0.75)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def window(start: int, end: int, join: bool) -> tuple[int, int]:
    """The stretch drawn for a place: the place and a margin either side. A base-level place is drawn whole, however
    long it is; of a join, at most MAX_JOIN_COLUMNS around its middle (a longer one is drawn edge by edge, see main)."""
    if not join:
        return max(0, start - MARGIN), end + MARGIN
    if end - start + 2 * JOIN_MARGIN <= MAX_JOIN_COLUMNS:
        return max(0, start - JOIN_MARGIN), end + JOIN_MARGIN
    mid = (start + end) // 2
    return max(0, mid - MAX_JOIN_COLUMNS // 2), mid + MAX_JOIN_COLUMNS // 2


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("sample")
    ap.add_argument("sample_dir")
    ap.add_argument("release_dir")
    ap.add_argument("list", help="SAMPLE.not_supported_by_its_reads.tsv of the_list.py")
    ap.add_argument("out_dir")
    ap.add_argument("--fetch", action="store_true", help="read the long reads at the places that have no kept reads from HPRC's alignment")
    ap.add_argument("--id", nargs="*", default=[], help="these issues only (RUN:ID, or ID for the scored run)")
    ap.add_argument("--limit", type=int, default=0, help="at most this many places")
    ap.add_argument("--tables-only", action="store_true", help="write the tables and draw no sheet")
    a = ap.parse_args()
    w, release_dir, out = Path(a.sample_dir), Path(a.release_dir), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(a.list, sep="\t", dtype=str).fillna("")
    t = t[t["class"].isin(BASES + JOINS + COPIES)]
    if a.id:
        want = {tuple(x.split(":", 1)) if ":" in x else ("short", x) for x in a.id}
        t = t[[(r, i) in want for r, i in zip(t["run"], t["id"])]]
    if a.limit:
        t = t.head(a.limit)
    kept, fetched = w / "adjudication" / "reads_at_placements.bam", out / "reads_at_places.bam"
    alignment = next(iter(sorted((w / "adjudication").glob("*.bam.bai"))), Path("?")).name.replace(".bai", "")
    need = t[t["run"] == "long"]
    if a.fetch and len(need):
        spec = importlib.util.spec_from_file_location("adjudicate", HERE / "adjudicate.py")
        adjudicate = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(adjudicate)
        address = need["long_read_alignment"].iloc[0]
        index = w / "adjudication" / (alignment + ".bai")
        if index.is_file() and not (out / index.name).exists():  # the index the long-read check cached: it is not read again
            (out / index.name).write_bytes(index.read_bytes())
        info = adjudicate.fetch(address, [(c, int(s) - AROUND, int(e) + AROUND) for c, s, e in zip(need["contig"], need["start"], need["end"])], fetched,
                                primary_only=False)
        print(f"{a.sample}: {info['records']} records at {info['regions']} stretches, in {info['seconds']} s")
    have = {"short": fetched_regions(kept) if kept.is_file() else {}, "long": fetched_regions(fetched) if fetched.is_file() else {}}
    rows: list[dict] = []
    changes: list[dict] = []
    copies_bam, stretches_of = w / "adjudication" / "reads_at_copies.bam", {}
    if (w / "adjudication" / "copies.stretches.bed").is_file():
        for line in open(w / "adjudication" / "copies.stretches.bed"):
            c, s0, e0, iid = line.rstrip("\n").split("\t")[:4]
            stretches_of.setdefault(iid, []).append((c, int(s0), int(e0)))
    info = w / "adjudication" / "adjudication.json"
    one_copy = float(json.loads(info.read_text()).get("long_read_count_of_one_copy", 0) or 0) if info.is_file() else 0.0
    for it in t.to_dict("records"):
        contig, start, end, join = it["contig"], int(it["start"]), int(it["end"]), it["class"] in JOINS
        if it["class"] in COPIES:
            mine = stretches_of.get(it["id"], [])
            if it["run"] != "short" or not mine or not copies_bam.is_file() or not one_copy:
                continue
            # the stretch that holds the place of the issue first, then the longest of the others
            overlap = lambda x: max(0, min(x[2], end) - max(x[1], start)) if x[0] == contig else 0  # noqa: E731
            own = max(mine, key=overlap)
            chosen = [own] + sorted((x for x in mine if x != own), key=lambda x: x[1] - x[2])[:MAX_STRETCHES - 1]
            depths = [depth_along(copies_bam, *x) for x in chosen]
            head = [f"{a.sample}  {it['run']} run, {it['id']}  {it['in_plain_words']}", f"found by the short reads: {it['what_was_found']}  ({it['short_read_numbers']})",
                    f"long reads, HPRC's alignment of the release's HiFi reads ({alignment}), each read once where the alignment puts it. The check's answer: "
                    f"{it['what_the_long_reads_hold']}. One copy in ordinary sequence is {one_copy:g} in the long reads. Below: the long reads over "
                    + ("the one stretch of the release that holds the issue's k-mers" if len(mine) == 1 else
                       f"each of the {len(mine)} stretches of the release that hold the issue's k-mers")
                    + (f" (its own and the {len(chosen) - 1} longest of the others)" if len(mine) > len(chosen) else "") + "."]
            name = f"{a.sample}.{it['run']}.{it['id']}.depth.png"
            if not a.tables_only:
                draw_depth(out / name, head, chosen, depths, one_copy, own)
            rows.append({"sample": a.sample, "run": it["run"], "id": it["id"], "class": it["class"], "contig": contig, "start": start, "end": end,
                         "stretches_that_hold_its_kmers": len(mine),
                         "long_reads_over_each_stretch_as_a_share_of_one_copy": "; ".join(f"{x[0]}:{x[1] + 1}-{x[2]} {float(d.mean()) / one_copy:.2f}"
                                                                                           for x, d in zip(chosen, depths)), "sheet": name})
            continue
        bam = kept if it["run"] == "short" else fetched
        if not bam.is_file():
            continue  # a place of the run with long reads, and its reads were not fetched
        # a join across a run of N longer than the stretch that can be drawn: its two edges, a sheet each
        edges = [("", start, end)] if not join or end - start <= MAX_JOIN_COLUMNS - 2 * JOIN_MARGIN else [
            (".left", start, start + 2 * LONG_JOIN_EDGE), (".right", end - 2 * LONG_JOIN_EDGE, end)]
        for suffix, part_start, part_end in edges:
            one_sheet(a.sample, it, contig, part_start, part_end, start, end, suffix, join, bam, have[it["run"]], release_dir, alignment, out, rows, changes,
                      drawn=not a.tables_only)
    with open(out / f"{a.sample}.evidence.tsv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", restval="", extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)
    # the corrections: each position once, though two rows of the list can name it (a wrong base, and the allele that the reads hold there)
    first: dict[tuple, dict] = {}
    for c in changes:
        key = (c["contig"], c["position"], c["to"], c["change"], c["the_reads_have"])
        if key in first:
            first[key]["also_named_by"] = (first[key]["also_named_by"] + "; " if first[key]["also_named_by"] else "") + f"{c['run']}:{c['id']}"
        else:
            first[key] = dict(c, also_named_by="")
    with open(out / f"{a.sample}.corrections.tsv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=CORRECTIONS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(sorted(first.values(), key=lambda c: (c["contig"], c["position"])))
    print(f"{a.sample}: {len(rows)} sheets {'counted, none drawn,' if a.tables_only else 'drawn'} into {out}; "
          f"{len(t) - len({(r['run'], r['id']) for r in rows})} places are left out for want of kept reads"
          + ("" if a.fetch else " (use --fetch)") + f"; {len(first)} positions at which the reads have something else than the release, "
          f"{sum(1 for c in first.values() if c['how_many'] == 'nearly all')} of them in nearly all reads")
    return 0


def one_sheet(sample: str, it: dict, contig: str, part_start: int, part_end: int, start: int, end: int, suffix: str, join: bool, bam: Path, regions: dict,
              release_dir: Path, alignment: str, out: Path, rows: list, changes: list, drawn: bool = True) -> bool:
    """One sheet of reads: a base-level place, a join, or one edge of a join too long to draw whole. No sheet, and
    False, where the reads over the whole stretch were not fetched."""
    lo, hi = window(part_start, part_end, join)
    ref = release_sequence(release_dir, contig, lo, hi, out)
    hi = lo + len(ref)  # the sequence ends before the window does
    if not ref or not holds(regions, contig, lo, hi):
        return False
    reads = reads_over(bam, contig, lo, hi, ref)
    shaded = (max(start, lo), min(end, hi))
    s = summarise(reads, ref, lo, shaded[0], shaded[1], join)
    cells = " [labelled: carried by part of the cells]" if it["a_change_in_part_of_the_cells"] == "yes" else ""
    edge = f", the {suffix[1:]} edge of a place of {end - start:,} bases" if suffix else ""
    found = "found by the short reads" if it["run"] == "short" else "found in the run with long reads"
    head = [f"{sample}  {it['run']} run, {it['id']}  {it['in_plain_words']}{cells}",
            f"{found}: {it['what_was_found']}" + (f"  ({it['short_read_numbers']})" if it["short_read_numbers"] else "")]
    if join:
        lie = "1 read lies" if s["long_reads_at_the_place"] == 1 else f"{s['long_reads_at_the_place']} reads lie"
        head.append(f"long reads, HPRC's alignment of the release's HiFi reads ({alignment}), over the stretch drawn{edge}: {lie} "
                    f"there; running through all of it: {s['long_reads_over_the_place']}; cut off in it: {s['cut_off_at_the_place']}; ending in it: "
                    f"{s['ending_at_the_place']}. The run with long reads: {it['what_the_long_reads_hold']}")
    else:
        if s["compared_where"] == "the place":  # no position is named: the count is of reads that differ anywhere in the place
            counts = (f"at no position do a quarter or more of the reads differ from the release. Of the {s['long_reads_over_the_place']} reads that cover the "
                      f"place and {EDGE} bases either side, {s['reading_the_releases_sequence']} hold the release's sequence throughout and "
                      f"{s['reading_something_else']} differ from it somewhere. ")
        else:
            counts = (f"{s['long_reads_over_the_place']} reads cover the positions compared; {s['reading_the_releases_sequence']} hold the release's sequence "
                      f"there, {s['reading_something_else']} hold something else. ")
        head.append(f"long reads, HPRC's alignment of the release's HiFi reads ({alignment}): " + counts
                    + ("The check's answer" if it["run"] == "short" else "The run with long reads") + f": {it['what_the_long_reads_hold']}")
        if it["class"] == "MISSING_ALLELE" and it.get("the_long_reads_here"):  # what the declared check counts at this place, by the allele's k-mers
            head.append(f"the check at this place, by the allele's k-mers: {it['the_long_reads_here']}")
    name = f"{sample}.{it['run']}.{it['id']}{suffix}.reads.png"
    if drawn:
        draw(out / name, head, contig, lo, ref, shaded[0], shaded[1], s, join, place=(start, end))
    rows.append({"sample": sample, "run": it["run"], "id": it["id"], "class": it["class"], "contig": contig, "start": start, "end": end, "drawn_from": lo + 1,
                 "drawn_to": hi, **s, "positions_that_differ": " | ".join(s["said"]), "sheet": name})
    if not join:
        changes += corrections(it, sample, contig, s["differences"])
    return True


if __name__ == "__main__":
    raise SystemExit(main())
