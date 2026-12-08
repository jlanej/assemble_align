#!/usr/bin/env python3
"""What the release's own long reads hold at the high-confidence issues of one run.

  adjudicate.py SHORT_RUN OUT_DIR --bam ADDRESS --data DATA [--long-run LONG_RUN]
                [--parts alleles,copies,points,pieces] [--reads-at-placements BAM]

SHORT_RUN is the scored run (short reads; the parents' reads where there are any). ADDRESS is the
release's own long reads aligned to the release, indexed; it can stay remote, and only the places
asked about are read. LONG_RUN is the same run made again with `--long-read-bam ADDRESS`.

Every rule here is in PREREGISTRATION.md, section 4, and was fixed before the first pilot sample
was run. Nothing here changes a call: the script reads a finished run and writes tables.

  alleles   MISSING_ALLELE, MISSING_HAPLOTYPE, MISSING_JUNCTION. At every placement the long reads
            that cover it are sorted by whether they hold the allele or the release's sequence,
            with the functions of the record of 2026-11-14 (`placements.py`), unchanged: the block
            "Sorting" of NOTEBOOK entry u. A junction is asked by content alone.
  copies    COLLAPSE, EXPANSION, UNSUPPORTED. The tracked k-mers of the issue's commonest class
            are counted in the long reads that align to the issue or to any other place of the
            release where those k-mers lie. The count is set against the count of one copy twice:
            in ordinary sequence of the whole release, and at the locus itself, from the k-mers
            that the release holds once inside the same stretches. Some sequence is read thinly by
            long and short reads alike; there the first measure sees fewer copies and the second
            does not. The long reads show a call when the two measures do not speak against each
            other.
  BASE_ERROR is answered within `alleles`: such an issue is a run of the release's k-mers that no
  short read holds, with an allele of the reads beside it, and the long reads at that allele say
  whether they hold the release's sequence there.
  points    beside that answer: what LONG_RUN's own audit found at the same run of unread k-mers.
  pieces    MISPLACED_PIECE. Whether any long read links the joins at the piece's two ends, from
            LONG_RUN's join audit.

PHASE_SWITCH is not checked: no rule for it exists that was tested where the answer is known.

Writes, into OUT_DIR: placements.tsv, events.tsv, missing_haplotypes.tsv, junctions.tsv,
copy_number.tsv, controls.tsv, base_errors.tsv, pieces.tsv, verdicts.tsv (one row per
high-confidence issue of SHORT_RUN) and adjudication.json. Fetched reads are kept beside them
without base qualities, so that the tables can be made again without the network.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(HERE.parent / "2026-11-14_missing_alleles_long_reads"))
import placements as P  # noqa: E402  (the sorting of NOTEBOOK entry u; not changed)
from copyproof.track import Scan  # noqa: E402

# ---- the three answers every check gives, and the one for a class without a check -----------------
SHOWS, NOT, CANNOT, UNCHECKED = "the long reads show it", "the long reads do not show it", "cannot say", "not checked"
BESIDE = (P.GROUPS[1], P.GROUPS[2])  # a minority or about half of the long reads hold the allele

# ---- numbers of the rules (PREREGISTRATION.md, section 4) -------------------------------------------
RUN_GAP, RUN_MIN, SMALL = 10_000, 3, 50  # a missing haplotype, as `issues_from_missing` makes one
MEMBERS_NEEDED = 3  # sorted alleles a missing haplotype needs for an answer
REACH, CARRIED, NOT_CARRIED, IN_READS, MIN_READS = 2000, 0.8, 0.2, 2, 5  # content rule, as `audit_points` of the package
MIN_KMERS = 50  # k-mers of the commonest class an issue needs for an answer on copies
MIN_AT_THE_LOCUS = 20  # k-mers held once inside the issue's stretches from which the locus's own depth is taken
MAX_SPAN, MAX_STRETCHES, MAX_ISSUE = 3_000_000, 300, 1_000_000  # more than this is not fetched
JOIN_STRETCH = 2000  # places of an issue's k-mers closer than this are fetched as one stretch
N_CONTROLS, CONTROL_BP, CONTROL_MIN_LENGTH, CONTROL_AWAY = 200, 10_000, 1_000_000, 50_000
ALLELE_NEAR = 60  # an allele this close to a run of unread k-mers makes it a BASE_ERROR (`issues_from_unsupported`)
NEAR, FAR = 2 / 3, 1 / 3  # where between the release's copies (0) and the call's (1) the long reads stand
CN_CLASSES = ("COLLAPSE", "EXPANSION", "UNSUPPORTED")
STRIP = r"""BEGIN { FS = OFS = "\t" } /^@/ { print; next } { $11 = "*"; print }"""


def log(msg: str) -> None:
    print(f"[{time.strftime('%F %T')}] {msg}", file=sys.stderr, flush=True)


# ---- reads through the index of the alignment ---------------------------------------------------------

def merge(regions) -> list[tuple[str, int, int]]:
    out: list[list] = []
    for c, s, e in sorted((str(c), max(int(s), 0), int(e)) for c, s, e in regions):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return [tuple(x) for x in out]


def fetch(address: str, regions, bam: Path, primary_only: bool, tries: int = 4) -> dict:
    """The records that overlap `regions`, each once, into a local indexed BAM without base
    qualities and without the `cs` tag. A fetch that is whole and of the same regions is kept."""
    regions = merge(regions)
    if not regions:  # an empty list would ask for the whole file
        raise SystemExit(f"adjudicate.py: nothing to fetch into {bam.name}")
    bed = "".join(f"{c}\t{s}\t{e}\n" for c, s, e in regions)
    stamp = hashlib.md5((address + bed + str(primary_only)).encode()).hexdigest()
    done = bam.with_suffix(".fetch.json")
    if done.is_file() and bam.is_file() and Path(str(bam) + ".bai").is_file() and json.loads(done.read_text()).get("stamp") == stamp:
        return json.loads(done.read_text())
    bam.parent.mkdir(parents=True, exist_ok=True)
    bam.with_suffix(".regions.bed").write_text(bed)
    flags = "0x904" if primary_only else "0x4"
    tmp = bam.with_suffix(".tmp.bam")
    cmd = (f"samtools view -h -M -L '{bam.with_suffix('.regions.bed').name}' -F {flags} -x cs '{address}' | awk '{STRIP}' "
           f"| samtools view -b -o '{tmp.name}' -")
    t0, started = time.time(), time.strftime("%F %T %Z")
    for attempt in range(1, tries + 1):  # a remote file fails now and then: a fetch counts only when it is whole
        with open(bam.with_suffix(".fetch.log"), "a") as err:
            got = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], cwd=bam.parent, stderr=err)
        if got.returncode == 0 and subprocess.run(["samtools", "quickcheck", tmp.name], cwd=bam.parent).returncode == 0:
            break
        log(f"fetch into {bam.name} failed (attempt {attempt} of {tries})")
        time.sleep(20 * attempt)
    else:
        raise SystemExit(f"adjudicate.py: could not fetch {len(regions)} regions of {address}")
    tmp.rename(bam)
    subprocess.run(["samtools", "index", bam.name], check=True, cwd=bam.parent)
    n = int(subprocess.run(["samtools", "view", "-c", bam.name], capture_output=True, text=True, check=True, cwd=bam.parent).stdout)
    info = {"address": address, "stamp": stamp, "started": started, "seconds": round(time.time() - t0, 1), "regions": len(regions),
            "bases_asked_for": int(sum(e - s for _, s, e in regions)), "records": n, "primary_only": primary_only,
            "bam_bytes": bam.stat().st_size}
    done.write_text(json.dumps(info, indent=1) + "\n")
    return info


def reads_at(bam: Path, regions) -> list[tuple[str, str]]:
    """(name, sequence) of the records of a local BAM that overlap `regions`, each read once, from
    its primary record: a secondary record carries no sequence and a supplementary one a part."""
    regions = merge(regions)
    if not regions:
        return []
    proc = subprocess.run(["samtools", "view", "-M", "-L", "-", str(bam)], input="".join(f"{c}\t{s}\t{e}\n" for c, s, e in regions),
                          capture_output=True, text=True, check=True)
    seen, out = set(), []
    for line in proc.stdout.splitlines():
        t = line.split("\t", 10)
        if t[0] not in seen and t[9] != "*" and not int(t[1]) & 0x900:
            seen.add(t[0])
            out.append((t[0], t[9].upper()))
    return out


# ---- k-mers as numbers ----------------------------------------------------------------------------------
_CODE = np.full(256, 4, np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    _CODE[_ch] = _i


def kmer_codes(seq: str, k: int) -> tuple[np.ndarray, np.ndarray]:
    """The canonical 2-bit code of every k-mer of `seq`, and which of them are free of N."""
    c = _CODE[np.frombuffer(seq.encode(), np.uint8)]
    n = len(c) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, bool)
    bad = c > 3
    cc = np.where(bad, 0, c).astype(np.uint64)
    fw, rv = np.zeros(n, np.uint64), np.zeros(n, np.uint64)
    for j in range(k):
        fw = (fw << np.uint64(2)) | cc[j:j + n]
        rv |= (np.uint64(3) - cc[j:j + n]) << np.uint64(2 * j)
    nb = np.concatenate([[0], np.cumsum(bad)])
    return np.minimum(fw, rv), (nb[k:k + n] - nb[:n]) == 0


def count_in_reads(codes: np.ndarray, reads: list[tuple[str, str]], k: int) -> np.ndarray:
    """How often each code of the sorted, distinct array `codes` occurs in the reads."""
    counts = np.zeros(len(codes), dtype=np.int64)
    for _, seq in reads:
        got, ok = kmer_codes(seq, k)
        got = got[ok]
        i = np.searchsorted(codes, got)
        i[i == len(codes)] = 0
        hit = codes[i] == got
        np.add.at(counts, i[hit], 1)
    return counts


# ---- the cluster table and the issues made from it -----------------------------------------------------

def load_clusters(run: Path) -> tuple[pd.DataFrame, bool]:
    c = pd.read_csv(run / "missing_clusters.tsv", sep="\t")
    c["strength"] = np.where((c["n_reads_locus"] >= 6) & (c["tracked_kmers"] >= 5), "strong", "weak")
    parents = {"frac_in_mother", "frac_in_father"} <= set(c.columns) and c[["frac_in_mother", "frac_in_father"]].notna().all().all()
    if parents:
        c["parent_max"] = c[["frac_in_mother", "frac_in_father"]].max(axis=1)
        c["in_a_parents_reads"] = np.where(c["parent_max"] >= 0.5, "yes", "no")
    else:
        c["parent_max"], c["in_a_parents_reads"] = np.nan, "no parents' reads"
    return c, bool(parents)


def haplotype_runs(clusters: pd.DataFrame) -> list[dict]:
    """The runs of alleles that `issues_from_missing` of the package reports as one MISSING_HAPLOTYPE."""
    placed = clusters[clusters["contig"].notna()]
    local = placed[(placed["kind"] == "MISSING_ALLELE") | ((placed["kind"] == "MISSING_SEQUENCE") & (placed["tracked_kmers"] < SMALL))]
    local = local.sort_values(["contig", "start"])
    runs = []
    for contig, g in local.groupby("contig", sort=False):
        starts = g["start"].values
        for idx in np.split(np.arange(len(g)), np.flatnonzero(np.diff(starts) > RUN_GAP) + 1):
            if len(idx) >= RUN_MIN:
                sub = g.iloc[idx]
                runs.append({"contig": contig, "start": int(sub["start"].min()), "end": int(sub["end"].max()), "clusters": sub["cluster"].tolist()})
    return runs


def compare_without_parents(table: pd.DataFrame, rec) -> pd.DataFrame:
    """`placements.compare` for a run without parents' reads: every field but the two parents'."""
    rows = []
    for r in table.itertuples(index=False):
        ris, ks, idx, kind, start = rec.members[int(r.cluster)]
        first = rec.reads.loc[idx].drop_duplicates("ri")
        fwd = int((first["strand"] == "+").sum())
        rows.append({"cluster": int(r.cluster), "reads": len(ris) == int(r.n_reads_locus), "tracked_kmers": len(ks) == int(r.tracked_kmers),
                     "strands": fwd == int(r.reads_fwd) and len(ris) - fwd == int(r.reads_rev),
                     "read_count": float(np.median(rec.counts[ks, 0])) == float(r.median_count), "start": start == int(r.start)})
    return pd.DataFrame(rows)


# ---- alleles: the sorting of entry u at every placement ----------------------------------------------

def alleles(run: Path, out: Path, address: str, data: Path, local_bam: Path | None, issues: pd.DataFrame, info: dict) -> dict:
    table, parents = load_clusters(run)
    if not len(table):
        return {}
    rec = P.recover(run)
    chk = P.compare(table, rec) if parents else compare_without_parents(table, rec)
    fields = [c for c in chk.columns if c not in ("cluster", "kind", "strength")]
    info["cluster_rows"] = len(table)
    info["cluster_rows_recovered_the_same"] = int(chk[fields].all(axis=1).sum())
    info["kmer_list_of_the_missing_folder_is_the_scans"] = bool(rec.kmer_list_is_the_runs)
    # the recovered reads and k-mers must be those the table was made from: the record of entry u had all rows the same
    if info["cluster_rows_recovered_the_same"] != len(table) or not rec.kmer_list_is_the_runs:
        log(f"WARNING: {len(table) - info['cluster_rows_recovered_the_same']} rows of the cluster table are not recovered the same")

    strong = P.strong_alleles(table)
    events = set(strong["twin_group"])
    runs = haplotype_runs(table)
    in_run = {c: i for i, r in enumerate(runs) for c in r["clusters"]}
    junction_issues = issues[(issues["class"] == "MISSING_JUNCTION") & (issues["confidence"] == "high")]
    junctions = table[(table["kind"] == "MISSING_JUNCTION") & table["contig"].notna()].merge(
        junction_issues[["contig", "start", "id"]], on=["contig", "start"])
    # the alleles beside a high-confidence BASE_ERROR, as `issues_from_unsupported` of the package finds them
    base_errors = issues[(issues["class"] == "BASE_ERROR") & (issues["confidence"] == "high")]
    al_rows = table[(table["kind"] == "MISSING_ALLELE") & table["contig"].notna()]
    al_by = {c: g.sort_values("start") for c, g in al_rows.groupby("contig")}
    beside: dict = {}
    for r in base_errors.itertuples(index=False):
        g = al_by.get(r.contig)
        if g is not None:
            near = g[(g["start"] >= int(r.start) - ALLELE_NEAR) & (g["start"] <= int(r.end) + ALLELE_NEAR)]
            beside[r.id] = near["cluster"].tolist()
    near_clusters = {c for v in beside.values() for c in v}
    todo = table[table["contig"].notna() & (table["twin_group"].isin(events) | table["cluster"].isin(list(in_run))
                                            | table["cluster"].isin(list(near_clusters)))]
    if not len(todo) and not len(junctions):
        return {}
    lengths = dict(pd.read_csv(run / "scan.contigs.tsv", sep="\t", dtype={"name": str})[["name", "length"]].itertuples(index=False))

    bam = local_bam
    if bam is None:
        regions = [(r.contig, int(r.start) - 1 - P.PAD, int(r.end) + P.PAD) for r in todo.itertuples(index=False)]
        for r in junctions.itertuples(index=False):
            regions.append((r.contig, int(r.start) - REACH, int(r.end) + REACH))
            if isinstance(r.contig2, str) and r.contig2 in lengths and int(r.pos2) >= 0:
                regions.append((r.contig2, int(r.pos2) - REACH, int(r.pos2) + REACH))
        bam = out / "reads_at_placements.bam"
        info["fetch_at_placements"] = fetch(address, regions, bam, primary_only=False)
    reg = pd.DataFrame({"name": todo["cluster"].astype(str), "contig": todo["contig"], "start": (todo["start"] - P.FLANK).clip(lower=0),
                        "end": [min(int(e) + P.FLANK, int(lengths[c])) for e, c in zip(todo["end"], todo["contig"])]})
    seqs = P.release_sequences(data, run, reg, out / "release")
    wstart = dict(zip(reg["name"], reg["start"]))

    rows = []
    for r in todo.itertuples(index=False):
        c = int(r.cluster)
        window, w0 = seqs[str(c)], int(wstart[str(c)])
        allele = P.decode_kmers(rec.kmers[rec.members[c][1]], rec.k)
        release = P.release_kmers_there(rec, c, int(r.start), int(r.end), window, w0)
        lr = P.long_reads_at(bam, r.contig, int(r.start), int(r.end), allele, release, rec.k)
        either, sh = P.share_of(lr["hold_the_allele"], lr["hold_the_release"], lr["hold_both"])
        rows.append({"cluster": c, "kind": r.kind, "strength": r.strength, "sequence": r.contig, "start": int(r.start), "end": int(r.end),
                     "event": int(r.twin_group), "in_a_parents_reads": r.in_a_parents_reads, "parent_max": r.parent_max,
                     "reads": int(r.n_reads_locus), "tracked_kmers": int(r.tracked_kmers), "read_count": float(r.median_count),
                     "missing_haplotype": in_run.get(c, -1), "release_kmers_there": len(release),
                     **{f"long_reads_{k}": v for k, v in lr.items() if k != "bases"}, "long_reads_hold_either": either,
                     "share_with_the_allele": round(sh, 3) if either and release else "",
                     # where the release has no k-mer of that kind, no read can hold its sequence: too few to say
                     "long_read_group": P.group_of(lr["hold_the_allele"], either) if release else P.GROUPS[4]})
    pl = pd.DataFrame(rows)

    # the label of the run, placement by placement: each missing-allele issue is one row of the table
    al = issues[issues["class"] == "MISSING_ALLELE"][["contig", "start", "id", "role", "confidence", "label"]]
    pl = pl.merge(al.rename(columns={"contig": "sequence"}), on=["sequence", "start"], how="left", validate="many_to_one")
    pl.loc[pl["kind"] != "MISSING_ALLELE", ["id", "role", "confidence", "label"]] = np.nan
    pl["labelled"] = pl["label"] == "part_of_cells"
    pl.to_csv(out / "placements.tsv", sep="\t", index=False)

    # an event: every row that carries its number, of any kind and strength (entry u)
    one_copy = float(json.loads((run / "summary.json").read_text())["depth_per_copy"])
    ev = []
    for e, g in pl[pl["event"].isin(events)].groupby("event"):
        s = g[(g["kind"] == "MISSING_ALLELE") & (g["strength"] == "strong")]
        group = P.event_group(list(g["long_read_group"]))
        k, why = int(s["labelled"].sum()), ""
        if k == 0 and parents:  # one reason per event, as the label's record gives it: the first that holds for all its strong placements
            term_a, term_b, own = s["parent_max"] == 0, s["read_count"] < one_copy, s["missing_haplotype"] < 0
            if (~term_a).all():
                why = "a k-mer in a parent's reads"
            elif (term_a & ~term_b).all():
                why = "read count at one copy or more"
            elif (~own).all():
                why = "inside a missing haplotype"
            else:
                why = "its placements for different reasons"
        ev.append({"event": int(e), "in_a_parents_reads": s["in_a_parents_reads"].iloc[0], "one_class": s["in_a_parents_reads"].nunique() == 1,
                   "strong_placements": len(s), "rows": len(g), "labelled_placements": k, "not_labelled_because": why,
                   "read_count_lowest": float(s["read_count"].min()), "event_group": group,
                   "pattern": " + ".join(sorted(g["long_read_group"], key=P.GROUPS.index))})
    E = pd.DataFrame(ev)
    E.to_csv(out / "events.tsv", sep="\t", index=False)
    group_of_event = dict(zip(E["event"], E["event_group"])) if len(E) else {}

    # a missing haplotype: its alleles, one by one
    hrows, verdict = [], {}
    hap_issues = issues[issues["class"] == "MISSING_HAPLOTYPE"]
    key = {(r.contig, int(r.start), int(r.end)): r for r in hap_issues.itertuples(index=False)}
    by_cluster = pl.drop_duplicates("cluster").set_index("cluster")
    for i, r in enumerate(runs):
        iss = key.get((r["contig"], r["start"], r["end"]))
        m = by_cluster.loc[[c for c in r["clusters"] if c in by_cluster.index]]
        sortable = m[m["long_read_group"] != P.GROUPS[4]]
        held = sortable[sortable["long_read_group"] != P.GROUPS[0]]
        if len(sortable) < MEMBERS_NEEDED:
            v = CANNOT
        elif len(held) * 2 >= len(sortable):
            v = SHOWS
        elif len(held) == 0:
            v = NOT
        else:
            v = CANNOT
        row = {"run_of_alleles": i, "id": iss.id if iss is not None else "", "sequence": r["contig"], "start": r["start"], "end": r["end"],
               "role": iss.role if iss is not None else "", "confidence": iss.confidence if iss is not None else "",
               "alleles": len(r["clusters"]), "alleles_sorted": len(sortable), "long_reads_hold_the_allele_at": len(held),
               "of_them_nearly_all": int((held["long_read_group"] == P.GROUPS[3]).sum()),
               "of_them_beside_the_release": int(held["long_read_group"].isin(BESIDE).sum()),
               "in_a_parents_reads": int((m["in_a_parents_reads"] == "yes").sum()), "in_neither": int((m["in_a_parents_reads"] == "no").sum()),
               "answer": v}
        hrows.append(row)
        if iss is not None:
            verdict[iss.id] = (v, f"{len(held)} of {len(sortable)} sorted alleles in the long reads")
    H = pd.DataFrame(hrows)
    H.to_csv(out / "missing_haplotypes.tsv", sep="\t", index=False)
    info["missing_haplotype_issues"] = len(hap_issues)
    info["of_them_made_again_as_a_run_of_alleles"] = int((H["id"] != "").sum()) if len(H) else 0

    # a missing allele takes the answer of its event
    for r in pl[pl["id"].notna() & (pl["confidence"] == "high")].itertuples(index=False):
        g = group_of_event.get(int(r.event), r.long_read_group)
        v = CANNOT if g == P.GROUPS[4] else (NOT if g == P.GROUPS[0] else SHOWS)
        verdict[r.id] = (v, g)

    # a junction: are its k-mers in the long reads there? Asked by content, as the package's own audit asks
    jrows = []
    for r in junctions.itertuples(index=False):
        c = int(r.cluster)
        ks = P.decode_kmers(rec.kmers[rec.members[c][1]], rec.k)
        regions = [(r.contig, int(r.start) - REACH, int(r.end) + REACH)]
        if isinstance(r.contig2, str) and r.contig2 in lengths and int(r.pos2) >= 0:
            regions.append((r.contig2, int(r.pos2) - REACH, int(r.pos2) + REACH))
        reads = [s for _, s in reads_at(bam, regions)]
        carried = sum(1 for kmer in ks if sum(1 for s in reads if kmer in s or P.revcomp(kmer) in s) >= IN_READS)
        if ks and carried >= CARRIED * len(ks):
            v = SHOWS
        elif ks and carried <= NOT_CARRIED * len(ks) and len(reads) >= MIN_READS:
            v = NOT
        else:
            v = CANNOT
        jrows.append({"id": r.id, "sequence": r.contig, "start": int(r.start), "mate": f"{r.contig2}:{int(r.pos2)}", "kmers": len(ks),
                      "kmers_in_two_long_reads_or_more": carried, "long_reads_there": len(reads), "answer": v})
        verdict[r.id] = (v, f"{carried} of {len(ks)} junction k-mers in the long reads")
    pd.DataFrame(jrows, columns=["id", "sequence", "start", "mate", "kmers", "kmers_in_two_long_reads_or_more", "long_reads_there",
                                 "answer"]).to_csv(out / "junctions.tsv", sep="\t", index=False)

    # a BASE_ERROR: nearly all long reads hold the allele beside it and not the release's sequence, or they hold the release's
    brows = []
    group_at = dict(zip(by_cluster.index, by_cluster["long_read_group"]))
    for r in base_errors.itertuples(index=False):
        groups = [group_at[c] for c in beside.get(r.id, []) if c in group_at]
        g = P.event_group(groups) if groups else P.GROUPS[4]
        v = CANNOT if g == P.GROUPS[4] else (SHOWS if g == P.GROUPS[3] else NOT)
        brows.append({"id": r.id, "sequence": r.contig, "start": int(r.start), "end": int(r.end), "alleles_beside_it": len(groups),
                      "long_reads_at_the_allele": g, "answer": v})
        verdict[r.id] = (v, f"at the allele beside it: {g}")
    pd.DataFrame(brows, columns=["id", "sequence", "start", "end", "alleles_beside_it", "long_reads_at_the_allele", "answer"]).to_csv(
        out / "base_errors.tsv", sep="\t", index=False)
    return verdict


# ---- copies: the issue's k-mers counted in the long reads -----------------------------------------------

def stretches_of(positions: dict[str, np.ndarray], k: int) -> list[tuple[str, int, int]]:
    out = []
    for contig, pos in positions.items():
        pos = np.unique(pos)
        cut = np.flatnonzero(np.diff(pos) > JOIN_STRETCH) + 1
        for part in np.split(pos, cut):
            out.append((contig, int(part[0]), int(part[-1]) + k))
    return out


def control_windows(sc: Scan, mask: pd.DataFrame, issues: pd.DataFrame, sample: str) -> list[tuple[str, int, int]]:
    """Ordinary sequence: windows of the release that the run could assess, away from every issue,
    taken in the order of a hash so that the choice does not depend on anything seen."""
    busy = defaultdict(list)
    for c, s, e in zip(mask["contig"], mask["start"], mask["end"]):
        busy[c].append((int(s), int(e)))
    for c, s, e in zip(issues["contig"], issues["start"], issues["end"]):
        busy[c].append((int(s) - CONTROL_AWAY, int(e) + CONTROL_AWAY))
    spans = {c: (np.array(sorted(v))[:, 0], np.maximum.accumulate(np.array(sorted(v))[:, 1])) for c, v in busy.items()}
    cand = []
    for r in sc.contigs.itertuples(index=False):
        if int(r.length) < CONTROL_MIN_LENGTH:
            continue
        for w in range(int(r.length) // CONTROL_BP - 1):
            cand.append((hashlib.sha256(f"{sample}:{r.name}:{w}".encode()).hexdigest(), r.name, w * CONTROL_BP))
    out = []
    for _, name, s in sorted(cand):
        e = s + CONTROL_BP
        if name in spans:
            starts, ends = spans[name]
            i = np.searchsorted(starts, e)  # the spans that begin before the window ends
            if i > 0 and ends[i - 1] > s:
                continue
        out.append((name, s, e))
        if len(out) == N_CONTROLS:
            break
    return out


def answer_on_copies(by_the_release: float, by_the_locus: float | None, fewer: bool, one_copy_class: bool) -> str:
    """The answer from the two measures, each a place between the release's copies (0) and the call's (1).

    `by_the_release` rests on the count of one copy in ordinary sequence, `by_the_locus` on the k-mers
    held once at the locus itself (None when there are too few, or when the issue's own class is held once).
    With both: the long reads show the call when one measure stands at two thirds or more and the other
    not under a third; they do not show it when one stands at a third or less and the other not above two
    thirds; a measure on either side is no answer. Without the second: a call of fewer copies cannot be
    shown, because fewer reads cannot be told from sequence that is read thinly, unless the issue's own
    k-mers are held once (then nothing at the locus could be the measure)."""
    if by_the_locus is None:
        if by_the_release <= FAR:
            return NOT
        if by_the_release >= NEAR and (not fewer or one_copy_class):
            return SHOWS
        return CANNOT
    low, high = min(by_the_release, by_the_locus), max(by_the_release, by_the_locus)
    if high >= NEAR and low > FAR:
        return SHOWS
    if low <= FAR and high < NEAR:
        return NOT
    return CANNOT


def copies(run: Path, out: Path, address: str, data: Path, issues: pd.DataFrame, info: dict, local_bam: Path | None = None,
           controls_bed: Path | None = None, every_confidence: bool = False) -> dict:
    high = issues[issues["class"].isin(CN_CLASSES) & ((issues["confidence"] == "high") | every_confidence)]
    if not len(high):
        pd.DataFrame().to_csv(out / "copy_number.tsv", sep="\t", index=False)
        return {}
    sc = Scan(str(run / "scan"))
    k = sc.k
    summary = json.loads((run / "summary.json").read_text())
    cap = int(summary["multiplicity_cap"])
    sample = Path(json.loads((run / "run.json").read_text())["asm"][0]["path"]).name.split("_")[0]
    segs = pd.read_csv(run / "cn_segments.tsv", sep="\t", dtype={"contig": str})
    seg_at = {(r.contig, int(r.start), int(r.end)): r for r in segs.itertuples(index=False)}
    query_at = {}
    if (run / "copies.regions.bed").is_file():
        for line in (run / "copies.regions.bed").read_text().splitlines():
            c, s, e, q = line.split("\t")
            query_at[(c, int(s), int(e))] = int(q)
    mask_path = run / "cannot_assess.bed"
    mask = (pd.read_csv(mask_path, sep="\t", names=["contig", "start", "end"], dtype={"contig": str}) if mask_path.stat().st_size
            else pd.DataFrame(columns=["contig", "start", "end"]))
    if controls_bed is not None:  # a trial on an alignment that holds reads at few places: ordinary sequence is named by hand
        controls = [(t[0], int(t[1]), int(t[2])) for t in (ln.split("\t") for ln in controls_bed.read_text().splitlines() if ln.strip())]
    else:
        controls = control_windows(sc, mask, issues, sample)

    # what is asked of each issue: its commonest class, the release's copies of it and the call's
    asked = []
    for r in high.itertuples(index=False):
        seg = seg_at.get((r.contig, int(r.start), int(r.end)))
        row = {"id": r.id, "sequence": r.contig, "start": int(r.start), "end": int(r.end), "class": r.cls, "role": r.role,
               "confidence": r.confidence, "why_not": "", "query": query_at.get((r.contig, int(r.start), int(r.end)), -1)}
        if seg is None or not (1 <= int(seg.dominant_m) <= cap):
            row["why_not"] = "no segment of the run at the issue" if seg is None else "the commonest class is outside 1 to the cap"
        else:
            m = int(seg.dominant_m)
            row.update(kind=seg.kind, copies_in_the_release=m, copies_by_the_call=0 if seg.kind == "ABSENT" else m + int(seg.delta))
            if row["copies_by_the_call"] == m:
                row["why_not"] = "the call names no other number of copies"
        asked.append(row)

    # the k-mers: tracked positions of the issue whose copies in the release number the commonest class
    regions = pd.DataFrame([{"name": a["id"], "contig": a["sequence"], "start": a["start"], "end": min(a["end"], a["start"] + MAX_ISSUE) + k - 1}
                            for a in asked if not a["why_not"]]
                           + [{"name": f"control{i}", "contig": c, "start": s, "end": e + k - 1} for i, (c, s, e) in enumerate(controls)])
    seqs = P.release_sequences(data, run, regions, out / "copies")
    hits = None
    need = {a["query"] for a in asked if not a["why_not"] and a["copies_in_the_release"] > 1 and a["query"] >= 0}
    if need:
        parts = [ch[ch["query"].isin(need)] for ch in pd.read_csv(run / "copies.hits.tsv", sep="\t", chunksize=2_000_000,
                                                                  dtype={"query": np.int64, "contig": str, "strand": str})]
        hits = pd.concat(parts, ignore_index=True)
    by_contig = defaultdict(list)
    for a in asked:
        if not a["why_not"]:
            by_contig[a["sequence"]].append(a)
    control_kmers = []
    for i, (c, s, e) in enumerate(controls):
        by_contig[c].append({"control": i, "start": s, "end": e})
    to_fetch = []
    for contig, items in by_contig.items():
        pos, mm, _ = sc.records(contig)  # one read of the sequence's track for everything asked on it
        mt = mm.sum(axis=1, dtype=np.int64)
        for a in items:
            s, e = a["start"], min(a["end"], a["start"] + MAX_ISSUE)
            i, j = np.searchsorted(pos, [s, e])
            if "control" in a:
                p = pos[i:j][mt[i:j] == 1]
                seq = seqs[f"control{a['control']}"]
                codes, ok = kmer_codes(seq, k)
                p = p[ok[p - s]]
                control_kmers.append((contig, s, e, np.unique(codes[p - s])))
                continue
            m = a["copies_in_the_release"]
            p = pos[i:j][mt[i:j] == m]
            codes, ok = kmer_codes(seqs[a["id"]], k)
            p = p[ok[p - s]]
            a["kmers_of_the_class"] = len(p)
            places = {contig: p}
            if m > 1:
                h = hits[(hits["query"] == a["query"]) & hits["qpos"].isin(p - s)] if hits is not None and a["query"] >= 0 else None
                if h is None or not len(h):
                    a["why_not"] = "the other copies of the sequence were not located by the run"
                    continue
                # a k-mer counts when every place the release holds it is known: then every read that holds it is fetched
                n_places = h.groupby("qpos").size()
                whole = n_places.index[n_places.values == m]
                p = p[np.isin(p - s, whole)]
                h = h[h["qpos"].isin(whole)]
                places = {c2: g["pos"].values.astype(np.int64) for c2, g in h.groupby("contig")}
            a["kmers_with_every_place_known"] = len(p)
            if len(p) < MIN_KMERS:
                a["why_not"] = f"fewer than {MIN_KMERS} k-mers of the commonest class with every place known"
                continue
            st = stretches_of(places, k)
            a["stretches"], a["stretch_bases"] = len(st), int(sum(y - x for _, x, y in st))
            if len(st) > MAX_STRETCHES or a["stretch_bases"] > MAX_SPAN:
                a["why_not"] = "its k-mers lie at too many places of the release to fetch"
                continue
            a["_stretches"], a["_codes"] = st, np.unique(codes[p - s])
            to_fetch += st
    del pos, mm, mt

    # The depth of the locus itself: the k-mers that the release holds once, inside the same stretches. Sequence that
    # both kinds of read hold thinly lowers these as it lowers the issue's own k-mers; a copy too many does not.
    rows = [{"name": f"{a['id']}.{i}", "contig": c, "start": x, "end": y + k - 1}
            for a in asked for i, (c, x, y) in enumerate(a.get("_stretches", [])) if a["copies_in_the_release"] > 1]
    if rows:
        sseqs = P.release_sequences(data, run, pd.DataFrame(rows), out / "copies_at_the_locus")
        by_c = defaultdict(list)
        for a in asked:
            if a["copies_in_the_release"] > 1:
                for i, (c, x, y) in enumerate(a.get("_stretches", [])):
                    by_c[c].append((a, i, x, y))
        for contig, items in by_c.items():
            pos, mm, _ = sc.records(contig)
            mt = mm.sum(axis=1, dtype=np.int64)
            for a, i, x, y in items:
                lo, hi = np.searchsorted(pos, [x, y])
                p1 = pos[lo:hi][mt[lo:hi] == 1]
                codes, ok = kmer_codes(sseqs[f"{a['id']}.{i}"], k)
                p1 = p1[p1 - x < len(ok)]
                p1 = p1[ok[p1 - x]]
                a.setdefault("_one", []).append(np.unique(codes[p1 - x]))
        del pos, mm, mt

    with open(out / "copies.stretches.bed", "w") as f:  # where each issue's k-mers lie in the release
        for a in asked:
            for c, x, y in a.get("_stretches", []):
                f.write(f"{c}\t{x}\t{y}\t{a['id']}\n")
    bam = local_bam
    if bam is None:
        bam = out / "reads_at_copies.bam"
        info["fetch_at_copies"] = fetch(address, to_fetch + [(c, s, e) for c, s, e, _ in control_kmers], bam, primary_only=True)

    # the count of one copy in the long reads: k-mers that the release holds once, in ordinary sequence
    crow, per_window = [], []
    for c, s, e, codes in control_kmers:
        n = count_in_reads(codes, reads_at(bam, [(c, s, e)]), k) if len(codes) else np.zeros(0)
        crow.append({"sequence": c, "start": s, "end": e, "kmers_held_once": len(codes), "median_count_in_the_long_reads": float(np.median(n)) if len(n) else ""})
        if len(n) >= MIN_KMERS:
            per_window.append(float(np.median(n)))
    pd.DataFrame(crow).to_csv(out / "controls.tsv", sep="\t", index=False)
    one_copy = float(np.median(per_window)) if per_window else float("nan")
    info.update(control_windows=len(controls), control_windows_with_enough_kmers=len(per_window), long_read_count_of_one_copy=one_copy,
                control_windows_at_no_read=int(sum(1 for v in per_window if v == 0)))

    verdict = {}
    for a in asked:
        if not a["why_not"] and not (one_copy > 0):
            a["why_not"] = "no count of one copy from ordinary sequence"
        if a["why_not"]:
            a["answer"] = CANNOT
        else:
            reads = reads_at(bam, a["_stretches"])
            n = count_in_reads(a["_codes"], reads, k)
            m, call = a["copies_in_the_release"], a["copies_by_the_call"]
            a["median_count_in_the_long_reads"] = float(np.median(n))
            a["copies_in_the_long_reads"] = round(float(np.median(n)) / one_copy, 3)
            # 0: the long reads hold the release's number of copies; 1: they hold the call's
            a["towards_the_call"] = round((a["copies_in_the_long_reads"] - m) / (call - m), 3)
            one = np.unique(np.concatenate(a["_one"])) if a.get("_one") else np.zeros(0, np.uint64)
            a["kmers_held_once_at_the_locus"] = len(one)
            by_the_locus = None
            if len(one):
                n1 = count_in_reads(one, reads, k)
                a["depth_of_the_locus"] = round(float(np.median(n1)) / one_copy, 3)  # 1: the k-mers held once there are read like ordinary sequence
                a["depth_of_the_locus_by_stretch"] = ";".join(
                    f"{np.median(count_in_reads(o, reads, k)) / one_copy:.2f}({len(o)})" if len(o) else "-" for o in a["_one"][:12])
                if len(one) >= MIN_AT_THE_LOCUS and np.median(n1) > 0:
                    at_the_locus = float(np.median(n)) / float(np.median(n1))
                    a["copies_by_the_depth_of_the_locus"] = round(at_the_locus, 3)
                    by_the_locus = (at_the_locus - m) / (call - m)
                    a["towards_the_call_by_the_depth_of_the_locus"] = round(by_the_locus, 3)
                elif len(one) >= MIN_AT_THE_LOCUS:  # no depth to measure by, and no reason to trust the first measure there
                    a["why_not"] = "the k-mers that the release holds once at the locus are in no long read"
            a["answer"] = CANNOT if a["why_not"] else answer_on_copies(a["towards_the_call"], by_the_locus, fewer=call < m, one_copy_class=m == 1)
        note = a["why_not"] or (f"{a['copies_in_the_long_reads']} copies in the long reads"
                                + (f", {a['copies_by_the_depth_of_the_locus']} by the depth of the locus" if "copies_by_the_depth_of_the_locus" in a else "")
                                + f"; the release holds {a['copies_in_the_release']}, the call says {a['copies_by_the_call']}")
        verdict[a["id"]] = (a["answer"], note)
    cols = ["id", "sequence", "start", "end", "class", "role", "confidence", "kind", "copies_in_the_release", "copies_by_the_call", "kmers_of_the_class",
            "kmers_with_every_place_known", "stretches", "stretch_bases", "median_count_in_the_long_reads", "copies_in_the_long_reads",
            "towards_the_call", "kmers_held_once_at_the_locus", "depth_of_the_locus", "copies_by_the_depth_of_the_locus",
            "towards_the_call_by_the_depth_of_the_locus", "depth_of_the_locus_by_stretch", "answer", "why_not"]
    pd.DataFrame([{c: a.get(c, "") for c in cols} for a in asked]).to_csv(out / "copy_number.tsv", sep="\t", index=False)
    return verdict


# ---- points and pieces: what the run with long reads already holds -------------------------------------

def points(long_run: Path, out: Path, issues: pd.DataFrame, k: int) -> dict:
    high = issues[(issues["class"] == "BASE_ERROR") & (issues["confidence"] == "high")]
    path = long_run / "unsupported_points.tsv"
    pts = pd.read_csv(path, sep="\t", dtype={"name": str, "contig": str}) if path.is_file() else pd.DataFrame(columns=["name", "contig", "start"])
    pts = pts[pts["name"].str.startswith("run")].drop_duplicates(["contig", "start"])
    m = high[["id", "contig", "start"]].merge(pts[["contig", "start", "spanning", "clipped", "kmers", "kmers_carried", "long_read_kmers"]],
                                              on=["contig", "start"], how="left")
    m["the_runs_own_audit"] = m["long_read_kmers"].fillna("not asked")
    done = out / "base_errors.tsv"
    if done.is_file() and done.stat().st_size > 1:  # beside the answer that `alleles` gave
        b = pd.read_csv(done, sep="\t").drop(columns=["the_runs_own_audit", "unread_kmers", "of_them_in_the_long_reads"], errors="ignore")
        b = b.merge(m[["id", "the_runs_own_audit", "kmers", "kmers_carried"]].rename(columns={"kmers": "unread_kmers", "kmers_carried": "of_them_in_the_long_reads"}),
                    on="id", how="left")
        b.to_csv(done, sep="\t", index=False)
    return {}


def pieces(long_run: Path, out: Path, issues: pd.DataFrame) -> dict:
    high = issues[(issues["class"] == "MISPLACED_PIECE") & (issues["confidence"] == "high")]
    path = long_run / "joins.tsv"
    joins = pd.read_csv(path, sep="\t", dtype={"contig": str}) if path.is_file() and path.stat().st_size > 1 else pd.DataFrame(
        columns=["contig", "gap_start", "gap_end", "verdict"])
    rows, verdict = [], {}
    for r in high.itertuples(index=False):
        j = joins[(joins["contig"] == r.contig) & ((joins["gap_end"] == r.start) | (joins["gap_start"] == r.end))]
        v = list(j["verdict"])
        if "unsupported" in v and "linked" not in v:
            a = SHOWS
        elif v and all(x == "linked" for x in v if x != "not_assessable") and "linked" in v:
            a = NOT
        else:
            a = CANNOT
        rows.append({"id": r.id, "sequence": r.contig, "start": int(r.start), "end": int(r.end), "joins_at_its_ends": len(j),
                     "no_long_read_links": v.count("unsupported"), "linked": v.count("linked"), "not_assessable": v.count("not_assessable"), "answer": a})
        verdict[r.id] = (a, f"joins at its ends: {', '.join(v) if v else 'none'}")
    pd.DataFrame(rows, columns=["id", "sequence", "start", "end", "joins_at_its_ends", "no_long_read_links", "linked", "not_assessable",
                                "answer"]).to_csv(out / "pieces.tsv", sep="\t", index=False)
    return verdict


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--bam", required=True, help="the release's own long reads aligned to the release (address or path, indexed)")
    ap.add_argument("--data", required=True, help="the data root, under which the run's assemblies lie")
    ap.add_argument("--long-run", help="the same run made with --long-read-bam")
    ap.add_argument("--parts", default="alleles,copies,points,pieces")
    ap.add_argument("--reads-at-placements", help="a local BAM of the long reads at the placements, in place of a fetch")
    ap.add_argument("--reads-at-copies", help="a local BAM of the long reads at the copies, in place of a fetch")
    ap.add_argument("--controls", help="a BED of ordinary sequence to take the count of one copy from, in place of the windows chosen by hash")
    ap.add_argument("--every-confidence", action="store_true",
                    help="a trial on a genome taken as right: ask about the copy-number issues of low confidence as well (copy_number.tsv only)")
    a = ap.parse_args()
    run, out, data = Path(a.run), Path(a.out), Path(a.data)
    out.mkdir(parents=True, exist_ok=True)
    parts = a.parts.split(",")
    issues = pd.read_csv(run / "issues.tsv", sep="\t", dtype={"contig": str})
    if "label" not in issues.columns:
        issues["label"] = ""
    issues["label"] = issues["label"].fillna("")
    issues["cls"] = issues["class"]  # `class` cannot be read from a row by name
    summary = json.loads((run / "summary.json").read_text())
    info = {"run": run.name, "copyproof": summary["copyproof"], "address": a.bam, "parts": parts, "started": time.strftime("%F %T %Z"),
            "samtools": subprocess.run(["samtools", "--version"], capture_output=True, text=True).stdout.splitlines()[0]}
    t0 = time.time()
    verdict: dict = {}
    if "alleles" in parts and (run / "missing_clusters.tsv").is_file():
        verdict.update(alleles(run, out, a.bam, data, Path(a.reads_at_placements) if a.reads_at_placements else None, issues, info))
        log("alleles done")
    if "copies" in parts:
        verdict.update(copies(run, out, a.bam, data, issues, info, Path(a.reads_at_copies) if a.reads_at_copies else None,
                              Path(a.controls) if a.controls else None, a.every_confidence))
        log("copies done")
    if "points" in parts and a.long_run:
        verdict.update(points(Path(a.long_run), out, issues, int(summary["k"])))
    if "pieces" in parts and a.long_run:
        verdict.update(pieces(Path(a.long_run), out, issues))

    high = issues[issues["confidence"] == "high"]
    rows = []
    for r in high.itertuples(index=False):
        cls = r.cls
        ans, note = verdict.get(r.id, (UNCHECKED if cls == "PHASE_SWITCH" else CANNOT, "no rule" if cls == "PHASE_SWITCH" else "not asked"))
        rows.append({"id": r.id, "sequence": r.contig, "start": int(r.start), "end": int(r.end), "class": cls, "role": r.role,
                     "label": r.label, "answer": ans, "what_the_long_reads_hold": note})
    V = pd.DataFrame(rows, columns=["id", "sequence", "start", "end", "class", "role", "label", "answer", "what_the_long_reads_hold"])
    V.to_csv(out / "verdicts.tsv", sep="\t", index=False)
    info["seconds"] = round(time.time() - t0, 1)
    info["high_confidence_issues"] = len(V)
    info["answers"] = {f"{c}: {a_}": int(n) for (c, a_), n in Counter(zip(V["class"], V["answer"])).items()}
    (out / "adjudication.json").write_text(json.dumps(info, indent=1, default=str) + "\n")
    print(V.groupby(["class", "answer"]).size().to_string())


if __name__ == "__main__":
    main()
