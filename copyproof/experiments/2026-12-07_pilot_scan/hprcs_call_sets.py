#!/usr/bin/env python3
"""The listed places of a release beside every run of HPRC's own quality-control calls on it.

  hprcs_call_sets.py fetch DATA SAMPLE [SAMPLE ...] [--work pilot]
  hprcs_call_sets.py count SAMPLE LIST.tsv CORRECTIONS.tsv QC_DIR OTHER_RUNS_DIR OUT_DIR [--support TABLE]

Added on 2026-12-22, after the results of all five samples of part 1 had been seen and after a
review of the method had counted three of them this way (PREREGISTRATION.md, section 7). What it
gives was looked at afterwards: it is no declared number, it makes no call, and it takes no place
on or off the list.

Why. `the_list.py` says of each listed place whether a call of HPRC lies at it, from the two files
that HPRC's index of release 2 names for a sample: the conservative track of Flagger v1.2.0 and
NucFlag v0.3.3, both run on the HiFi reads. HPRC's bucket holds more runs of the two tools on the
same release. "At no call of HPRC", said of two files, is not "at no call of HPRC". This script
sets the listed places beside all of the runs below.

  run (its name in the tables)       tool     version    reads     which calls
  flagger_v1.2.0_hifi_conservative   Flagger  v1.2.0     HiFi      the conservative track; compared by the list
  nucflag_v0.3.3_hifi                NucFlag  v0.3.3     HiFi      compared by the list
  flagger_v1.2.0_hifi                Flagger  v1.2.0     HiFi      every call of the run
  flagger_v1.2.0_nanopore            Flagger  v1.2.0     nanopore  every call of the run
  flagger_v1.2.1_hifi                Flagger  v1.2.1     HiFi      every call of the run
  flagger_v1.2.1_nanopore            Flagger  v1.2.1     nanopore  every call of the run
  nucflag_v1.0.0-a2_hifi             NucFlag  v1.0.0-a2  HiFi
  nucflag_v1.0.0-a2_nanopore         NucFlag  v1.0.0-a2  nanopore

These are seven runs; of Flagger v1.2.0 on the HiFi reads both tracks are read. Runs of Flagger
v1.1.0, an earlier version, are in the bucket for some samples and are not read. The files of
NucFlag v0.3.3 were issued a second time on 2025-11-12, under the name of release v1.0.2: `fetch`
brings those as well, and `count` writes whether the two issues hold the same calls and at how
many listed places the list would hold other labels from the second (they are not a run of their
own).

`fetch` lists the two folders of the bucket that hold a sample's calls, takes the files of the six
tracks that the list did not compare and the re-issued files, and writes each into a folder of its
own: DATA/hprc_r2/SAMPLE/qc_other_runs/RUN/HAPLOTYPE/. A file is accepted when its size is the one
the bucket lists and its md5 is the bucket's ETag; one that is not is moved aside under another
name, not deleted, and the command fails. What was fetched, from where, when and with which
checksum is written to DATA/work/WORK/SAMPLE/logs/other_call_sets.fetch.tsv. It is run only for a
sample whose scored run is done (PREREGISTRATION.md, section 5).

What a call is. In a file of Flagger every row but those labelled NNN, a run of N, as in the list.
In a file of NucFlag v1.0.0-a2 every row but those labelled `correct` or `scaffold`. In a file of
NucFlag v0.3.3 every row, as in the list. Two labels are a tool's word for a site that may be
heterozygous, and the tables keep them apart from the other labels: HET of NucFlag v0.3.3
("Possible heterozygous (het) site" in NucFlag's documentation) and het_mismap of v1.0.0-a2 (the
documentation of v1.0 names it het_or_mismap, "Either a heterozygous site or mismapping", and
leaves it out of the tool's quality value).

Where a call is at a place. By three rules, and every table says which:

  as listed        the call and the row overlap: the list's own rule
  within 1 base    ... or the call ends on the base before the row, or begins on the base after it
  within 30 bases  ... or lies up to 30 bases before or after the row

The row of a wrong base counts k-mers by their first base, so its k-mers cover 30 bases more than
the row, after its end. The row of a missing allele is the gap between the two flanks of
the reads that hold the allele, and it can lie on the base beside the base in question (the table
of corrections has the base). A call of one base, as NucFlag v1.0.0-a2 makes them, is missed by the
first rule there. The widest rule is the hardest on the list: fewer places are left at no call.

A finding once. An allele is listed at up to two places, and a missing haplotype at its locus and
at a twin. The tables count the places and the findings (the list's `event`; a place without one
is a finding of its own); a finding is at a call when one of its listed places is.

The kind of change. From the table of corrections (`evidence_sheet.py`): what the long reads hold
at a wrong base or a missing allele in place of the release's bases. A place is sorted by all the
corrections written for it, whatever share of the reads holds them:

  a length off by one base      every correction adds or takes away one base
  a length off by two or more   no correction exchanges a base, and one at least adds or takes away two bases or more
  an exchanged base             a correction exchanges a base for another, alone or beside a change of length
  no correction written         the sheets wrote none for the place

Chance, and the size of a call. A call can lie at a place by chance, the more so the wider the
rule and the longer the call: Flagger's calls and many of NucFlag v0.3.3 run over thousands of
bases, and such a call says that a region is doubtful, not which base. The table of moved places
counts the same places moved by 1,000 and by 10,000 bases down and up their sequence, where the
moved place still lies on it. Every table also counts the places at a call of 1,000 bases or
fewer of any run, and the table of places gives the bases of the shortest call at each.

With --support, the table of `wrong_bases_by_their_support.py`, the wrong bases that pass every
step of support are counted by themselves as well.

It stops where the labels it reads for the two runs that the list compared are not the ones the
list holds for a place: the two must be read alike.

Writes, into OUT_DIR:
  SAMPLE.listed_places_by_hprcs_calls.tsv                    a row a listed place: its calls by each rule
  SAMPLE.listed_places_by_hprcs_calls.counts.tsv             by class and rule: places and findings at a call of the two
                                                             runs compared, of other runs only, of none
  SAMPLE.listed_places_by_hprcs_calls.runs.tsv               the runs: the calls of each on the release, and their sizes
  SAMPLE.listed_places_by_hprcs_calls.by_run.tsv             by run, label, class and rule
  SAMPLE.listed_places_by_hprcs_calls.by_kind_of_change.tsv  wrong bases and missing alleles by the kind of change
  SAMPLE.listed_places_by_hprcs_calls.moved.tsv              the places as they lie and moved, by run
  SAMPLE.nucflag_v0.3.3_as_reissued.tsv                      the two issues of NucFlag v0.3.3: the calls they share, as they
                                                             are and moved by one base, and the listed places whose labels differ
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import re
import subprocess
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BUCKET = "https://s3-us-west-2.amazonaws.com/human-pangenomics"
FOLDER = {"Flagger": "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC/{s}/hprc_r2/assembly_qc/hmm_flagger/",
          "NucFlag": "submissions/5E9D3123-C9D3-47D4-8BB7-D82FF0DC84EA--HPRC_R2_QC_NUCFLAG/{s}/hprc_r2/assembly_qc/nucflag/"}
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"


# A run: its name in the tables, which is its folder under OTHER_RUNS_DIR; tool, version, reads and track; how many files a
# sample has of it; and its files in the tool's folder of the bucket (none for the two runs that the list compared)
Run = namedtuple("Run", "key tool version reads track files pattern", defaults=("",))


COMPARED = [Run("flagger_v1.2.0_hifi_conservative", "Flagger", "v1.2.0", "HiFi", "the conservative track", 2),
            Run("nucflag_v0.3.3_hifi", "NucFlag", "v0.3.3", "HiFi", "", 2)]
OTHERS = [Run("flagger_v1.2.0_hifi", "Flagger", "v1.2.0", "HiFi", "every call", 1, r"v1\.2\.0_hifi/[^/]+\.hmm_flagger_v1\.2\.0_prediction\.canonical\.no_Hap\.bed"),
          Run("flagger_v1.2.0_nanopore", "Flagger", "v1.2.0", "nanopore", "every call", 1, r"v1\.2\.0_ont/[^/]+\.hmm_flagger_v1\.2\.0_prediction\.canonical\.no_Hap\.bed"),
          Run("flagger_v1.2.1_hifi", "Flagger", "v1.2.1", "HiFi", "every call", 1, r"v1\.2\.1_hifi/[^/]+\.hmm_flagger_v1\.2\.1_prediction\.canonical\.no_Hap\.bed"),
          Run("flagger_v1.2.1_nanopore", "Flagger", "v1.2.1", "nanopore", "every call", 1, r"v1\.2\.1_ont/[^/]+\.hmm_flagger_v1\.2\.1_prediction\.canonical\.no_Hap\.bed"),
          Run("nucflag_v1.0.0-a2_hifi", "NucFlag", "v1.0.0-a2", "HiFi", "", 2, r"v1\.0\.0-a2_hifi/[^/]+_NucFlag_v1\.0\.0-a2_hifi\.bed"),
          Run("nucflag_v1.0.0-a2_nanopore", "NucFlag", "v1.0.0-a2", "nanopore", "", 2, r"v1\.0\.0-a2_ont/[^/]+_NucFlag_v1\.0\.0-a2_ont\.bed")]
REISSUED = Run("nucflag_v0.3.3_hifi_reissued", "NucFlag", "v0.3.3", "HiFi", "the files issued again on 2025-11-12, for release v1.0.2", 2,
               r"v0\.3\.3_hifi/[^/]+_hprc_r2_v1\.0\.2\.nucflag\.bed")
RUNS = COMPARED + OTHERS
NOT_A_CALL = {"NNN", "correct", "scaffold"}  # a run of N in Flagger's files; sequence that NucFlag v1.0.0-a2 finds correct, and its runs of N
POSSIBLY_HET = {"HET", "het_mismap"}  # a tool's label for a site that may be heterozygous: NucFlag v0.3.3 and v1.0.0-a2
RULES = [("as listed", 0), ("within 1 base", 1), ("within 30 bases", 30)]
MOVED_BY = [0, -1_000, 1_000, -10_000, 10_000]
SMALL = 1_000  # a call of this many bases or fewer names a place; a longer one names a region
TWO, ONLY_OTHERS, NONE = "the two runs that the list compared", "other runs only", "no run"
AN_ERROR, HET_ALONE = "a label that its tool counts as an error", "the label of a possibly heterozygous site and no other"
ONE_BASE, MORE_BASES, EXCHANGED, NOT_WRITTEN = "a length off by one base", "a length off by two or more", "an exchanged base", "no correction written"
EVERY_ONE, BEST = "every listed one", "those that pass every step of support"
FETCH_LOG = ["sample", "run", "tool", "version", "reads", "track", "haplotype", "file", "url", "path_under_DATA", "last_modified_on_the_server",
             "fetched", "curl", "bytes", "bytes_listed", "size_ok", "md5", "etag_of_the_server", "md5_is_the_etag"]
Calls = dict  # sequence name -> (starts, ends, labels), three arrays


def sibling(name: str):
    spec = importlib.util.spec_from_file_location(f"pilot_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------------------------- fetch

def objects(prefix: str) -> list[dict]:
    """Every object of HPRC's bucket under a prefix: its key below the prefix, its bytes, when it was last changed, its ETag."""
    out, token = [], None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if token:
            q["continuation-token"] = token
        with urllib.request.urlopen(BUCKET + "?" + urllib.parse.urlencode(q), timeout=120) as r:
            root = ET.fromstring(r.read())
        for c in root.iter(NS + "Contents"):
            out.append({"key": c.findtext(NS + "Key")[len(prefix):], "bytes": int(c.findtext(NS + "Size")),
                        "last_modified": c.findtext(NS + "LastModified"), "etag": c.findtext(NS + "ETag").strip('"')})
        token = root.findtext(NS + "NextContinuationToken")
        if not token:
            return out


def pick(sample: str, there: dict[str, list[dict]]) -> list[dict]:
    """The files to fetch for a sample, a row a file, from the listings of the two tools' folders. It stops where a run
    has not the number of files expected: a name that changed is not guessed at."""
    rows = []
    for run in OTHERS + [REISSUED]:
        found = sorted((o for o in there[run.tool] if re.fullmatch(run.pattern, o["key"])), key=lambda o: o["key"])
        if len(found) != run.files:
            raise SystemExit(f"{sample}: the bucket holds {len(found)} files of {run.key}, and {run.files} are expected")
        for o in found:
            name = o["key"].rsplit("/", 1)[1]
            m = re.match(rf"{re.escape(sample)}_(mat|pat|hap1|hap2)_", name)
            hap = m.group(1) if m else "both"
            rows.append({"sample": sample, "run": run.key, "tool": run.tool, "version": run.version, "reads": run.reads, "track": run.track,
                         "haplotype": hap, "file": name, "url": f"{BUCKET}/{FOLDER[run.tool].format(s=sample)}{o['key']}",
                         "path_under_DATA": f"hprc_r2/{sample}/qc_other_runs/{run.key}/{hap}/{name}",
                         "last_modified_on_the_server": o["last_modified"], "bytes_listed": o["bytes"], "etag_of_the_server": o["etag"]})
    return rows


def md5_of(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def as_listed(path: Path, row: dict) -> tuple[int, str, bool, str]:
    """A file on the drive against the bucket's listing: its bytes, its md5, whether the size is the listed one, and whether
    the md5 is the ETag. A file that was sent to the bucket in parts has no md5 there, and the table says so."""
    size, md5 = path.stat().st_size, md5_of(path)
    etag = row["etag_of_the_server"]
    return size, md5, size == int(row["bytes_listed"]), ("the bucket holds no md5 of it" if "-" in etag else str(md5 == etag))


def aside(path: Path) -> Path:
    """Move a file that is not as the bucket lists it out of the way, under a name that no file has yet: nothing is deleted."""
    stamp = time.strftime("%Y%m%d_%H%M%S")
    for n in range(1000):
        target = path.with_name(f"{path.name}.not_as_listed_{stamp}" + (f"_{n}" if n else ""))
        if not target.exists():
            path.rename(target)
            return target
    raise SystemExit(f"{path}: no free name to move it aside")


def fetch(data: Path, samples: list[str], work: str) -> int:
    failed = 0
    for s in samples:
        rows = pick(s, {tool: objects(prefix.format(s=s)) for tool, prefix in FOLDER.items()})
        log = data / "work" / work / s / "logs" / "other_call_sets.fetch.tsv"
        before = {r["path_under_DATA"]: r for r in csv.DictReader(open(log), delimiter="\t")} if log.is_file() else {}
        for r in rows:
            dest = data / r["path_under_DATA"]
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.is_file() and as_listed(dest, r)[2:] in ((True, "True"), (True, "the bucket holds no md5 of it")):
                was = before.get(r["path_under_DATA"], {})  # fetched by an earlier call: its time stays
                r.update(fetched=was.get("fetched", "already on the drive"), curl=was.get("curl", ""))
            else:
                if dest.exists():
                    aside(dest)
                code = subprocess.run(["curl", "-sS", "--fail", "--retry", "3", "--max-time", "900", "-o", str(dest), r["url"]]).returncode
                r.update(fetched=time.strftime("%Y-%m-%d %H:%M:%S"), curl=code)
            if dest.is_file():
                r["bytes"], r["md5"], r["size_ok"], r["md5_is_the_etag"] = as_listed(dest, r)
            else:
                r.update(bytes=-1, md5="", size_ok=False, md5_is_the_etag="False")
            if not r["size_ok"] or r["md5_is_the_etag"] == "False":
                failed += 1
                if dest.is_file():  # moved aside, not deleted
                    aside(dest)
        log.parent.mkdir(parents=True, exist_ok=True)
        with open(log, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FETCH_LOG, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        ok = sum(1 for r in rows if r["size_ok"] and r["md5_is_the_etag"] != "False")
        print(f"{s}: {ok} of {len(rows)} files as the bucket lists them, {sum(int(r['bytes']) for r in rows if int(r['bytes']) > 0):,} bytes; {log.name}")
    return 1 if failed else 0


# ---------------------------------------------------------------------------------------------- count

def arrays(calls: pd.DataFrame) -> Calls:
    calls = calls[~calls["label"].isin(NOT_A_CALL)]
    return {c: (g["start"].to_numpy(), g["end"].to_numpy(), g["label"].to_numpy(dtype=object)) for c, g in calls.groupby("contig")}


def calls_near(calls: Calls, contig: str, start: int, end: int, within: int = 0) -> tuple[frozenset, int]:
    """The calls at a row, those that overlap it or lie up to `within` bases before or after it: their labels, and the
    bases of the shortest of them (0 where there is none)."""
    c = calls.get(contig)
    if c is None:
        return frozenset(), 0
    s, e, label = c
    hit = (s < end + within) & (e > start - within)
    return frozenset(label[hit]), int((e[hit] - s[hit]).min()) if hit.any() else 0


def labels_near(calls: Calls, contig: str, start: int, end: int, within: int = 0) -> frozenset:
    return calls_near(calls, contig, start, end, within)[0]


def calls_of_every_run(qc: Path, others: Path, read_bed, calls_there) -> tuple[dict[str, Calls], pd.DataFrame]:
    """Every run's calls by sequence, and the calls of the re-issued files of NucFlag v0.3.3 as a table (empty where they
    were not fetched). The two runs that the list compared are read as the list reads them."""
    by_run = {COMPARED[0].key: arrays(pd.concat(calls_there(qc, "flagger").values(), ignore_index=True)),
              COMPARED[1].key: arrays(pd.concat(calls_there(qc, "nucflag").values(), ignore_index=True))}
    for run in OTHERS:
        beds = sorted((others / run.key).rglob("*.bed"))
        if len(beds) != run.files:
            raise SystemExit(f"{others / run.key}: {len(beds)} files, and {run.files} are expected")
        by_run[run.key] = arrays(pd.concat([read_bed(b) for b in beds], ignore_index=True))
    again = sorted((others / REISSUED.key).rglob("*.bed"))
    reissued = pd.concat([read_bed(b) for b in again], ignore_index=True) if again else pd.DataFrame(columns=["contig", "start", "end", "label"])
    return by_run, reissued


def which(m: dict[str, frozenset]) -> str:
    if any(m[r.key] for r in COMPARED):
        return TWO
    return ONLY_OTHERS if any(m[r.key] for r in OTHERS) else NONE


def how(m: dict[str, frozenset]) -> str:
    labels = frozenset().union(*m.values())
    return AN_ERROR if labels - POSSIBLY_HET else HET_ALONE if labels else NONE


def joined(parts: list[dict[str, frozenset]]) -> dict[str, frozenset]:
    """The calls of a finding: those of all its listed places."""
    return {r.key: frozenset().union(*(p[r.key] for p in parts)) for r in RUNS}


def kinds_of_change(listed: pd.DataFrame, corrections: pd.DataFrame) -> tuple[list[str], list[int]]:
    """Per listed place, the kind of change that the long reads hold there and how many corrections were written for it.
    A position that two rows of the list name is written once, under one of them, and names the other."""
    of = defaultdict(list)
    for c in corrections.to_dict("records"):
        one_base = None if c["change"] == "another base" else max(len(c["the_release_has"]), len(c["the_reads_have"])) == 1
        for name in [f"{c['run']}:{c['id']}"] + [x for x in c["also_named_by"].split("; ") if x]:
            of[name].append(one_base)
    kinds, n = [], []
    for run, i in zip(listed["run"], listed["id"]):
        cs = of.get(f"{run}:{i}", [])
        n.append(len(cs))
        kinds.append(NOT_WRITTEN if not cs else EXCHANGED if any(c is None for c in cs) else ONE_BASE if all(cs) else MORE_BASES)
    return kinds, n


def count(sample: str, list_file: Path, corrections_file: Path, qc: Path, others: Path, out: Path, support: Path | None = None) -> None:
    the_list = sibling("the_list")
    t = pd.read_csv(list_file, sep="\t", dtype=str, keep_default_na=False)
    t = t[(t["listed"] == "yes") & (t["a_change_in_part_of_the_cells"] == "no")].reset_index(drop=True)
    for col in ("start", "end", "bases_of_its_sequence"):
        t[col] = t[col].astype(int)
    by_run, reissued = calls_of_every_run(qc, others, the_list.read_bed, the_list.calls_there)
    cor = pd.read_csv(corrections_file, sep="\t", dtype=str, keep_default_na=False)
    t["kind_of_change"], t["corrections"] = kinds_of_change(t, cor)
    t.loc[~t["class"].isin(["BASE_ERROR", "MISSING_ALLELE"]), "kind_of_change"] = ""
    t["finding"] = [e if e else f"{r}:{i}" for e, r, i in zip(t["event"], t["run"], t["id"])]
    t["of_them"] = EVERY_ONE
    if support is not None:
        s = pd.read_csv(support, sep="\t", dtype=str, keep_default_na=False)
        best = set(zip(s.loc[s["passes_every_step_the_sample_has_a_witness_for"] == "yes", "run"], s.loc[s["passes_every_step_the_sample_has_a_witness_for"] == "yes", "id"]))
        t["passes_every_step_of_support"] = [("yes" if (r, i) in best else "no") if c == "BASE_ERROR" else "" for c, r, i in zip(t["class"], t["run"], t["id"])]

    def marks(shift: int, within: int) -> tuple[list[dict[str, frozenset]], list[int]]:
        """Per listed place, moved by `shift` bases: every run's labels there, and the bases of the shortest call of any run."""
        labels, shortest = [], []
        for c, s, e in zip(t["contig"], t["start"], t["end"]):
            near = {r.key: calls_near(by_run[r.key], c, s + shift, e + shift, within) for r in RUNS}
            labels.append({k: v[0] for k, v in near.items()})
            shortest.append(min((v[1] for v in near.values() if v[1]), default=0))
        return labels, shortest

    at, shortest = {}, {}
    for rule, within in RULES:
        at[rule], shortest[rule] = marks(0, within)
    # the two runs that the list compared must be read here as the list read them
    for i, m in enumerate(at["as listed"]):
        mine = tuple(",".join(sorted(m[r.key])) for r in COMPARED)
        if mine != (t.at[i, "hprc_flagger_calls_there"], t.at[i, "hprc_nucflag_calls_there"]):
            raise SystemExit(f"{sample}: at {t.at[i, 'run']}:{t.at[i, 'id']} the list holds other calls of the two runs it compared than are read here")

    # a row a listed place
    rows = t[["sample", "run", "id", "class", "event", "role", "contig", "start", "end", "kind_of_change", "corrections"]
             + (["passes_every_step_of_support"] if support is not None else [])].copy()
    for rule, _ in RULES:
        name = rule.replace(" ", "_")
        rows[f"calls_{name}"] = ["; ".join(f"{r.key}: {','.join(sorted(m[r.key]))}" for r in RUNS if m[r.key]) for m in at[rule]]
        rows[f"whose_calls_{name}"] = [which(m) for m in at[rule]]
        rows[f"their_labels_{name}"] = [how(m) for m in at[rule]]
        rows[f"bases_of_the_shortest_call_{name}"] = [n if n else "" for n in shortest[rule]]
    rows.to_csv(out / f"{sample}.listed_places_by_hprcs_calls.tsv", sep="\t", index=False)

    def groups():  # every class, and the wrong bases that pass every step of support by themselves
        for cls, g in t.groupby("class", sort=True):
            yield cls, EVERY_ONE, g.index
        if support is not None:
            yield "BASE_ERROR", BEST, t.index[t.get("passes_every_step_of_support") == "yes"]
        yield "", EVERY_ONE, t.index

    counts, by_kind = [], []
    for cls, of_them, idx in groups():
        for rule, _ in RULES:
            ms = [at[rule][i] for i in idx]
            places_which, places_how = Counter(which(m) for m in ms), Counter(how(m) for m in ms)
            found, small = defaultdict(list), defaultdict(bool)
            for i, m in zip(idx, ms):
                found[t.at[i, "finding"]].append(m)
                small[t.at[i, "finding"]] |= 0 < shortest[rule][i] <= SMALL
            found = [joined(parts) for parts in found.values()]
            findings_which, findings_how = Counter(which(m) for m in found), Counter(how(m) for m in found)
            counts.append({"sample": sample, "class": cls or "every class", "in_plain_words": the_list.PLAIN.get(cls, "every listed place"), "of_them": of_them, "rule": rule,
                           "places": len(ms), "places_at_a_call_of_the_two_runs_compared": places_which[TWO], "places_at_a_call_of_other_runs_only": places_which[ONLY_OTHERS],
                           "places_at_no_call": places_which[NONE], "places_at_a_label_counted_as_an_error": places_how[AN_ERROR],
                           "places_at_a_possibly_het_label_alone": places_how[HET_ALONE],
                           "places_at_a_call_of_at_most_1_kb": sum(1 for i in idx if 0 < shortest[rule][i] <= SMALL),
                           "findings": len(found), "findings_at_a_call_of_the_two_runs_compared": findings_which[TWO],
                           "findings_at_a_call_of_other_runs_only": findings_which[ONLY_OTHERS], "findings_at_no_call": findings_which[NONE],
                           "findings_at_a_label_counted_as_an_error": findings_how[AN_ERROR], "findings_at_a_possibly_het_label_alone": findings_how[HET_ALONE],
                           "findings_at_a_call_of_at_most_1_kb": sum(small.values())})
            if cls in ("BASE_ERROR", "MISSING_ALLELE"):
                for kind in (ONE_BASE, MORE_BASES, EXCHANGED, NOT_WRITTEN):
                    ki = [i for i in idx if t.at[i, "kind_of_change"] == kind]
                    km = [at[rule][i] for i in ki]
                    kw, kh = Counter(which(m) for m in km), Counter(how(m) for m in km)
                    by_kind.append({"sample": sample, "class": cls, "of_them": of_them, "rule": rule, "kind_of_change": kind, "places": len(km),
                                    "places_at_a_call_of_the_two_runs_compared": kw[TWO], "places_at_a_call_of_other_runs_only": kw[ONLY_OTHERS], "places_at_no_call": kw[NONE],
                                    "places_at_a_label_counted_as_an_error": kh[AN_ERROR], "places_at_a_possibly_het_label_alone": kh[HET_ALONE],
                                    "places_at_a_call_of_at_most_1_kb": sum(1 for i in ki if 0 < shortest[rule][i] <= SMALL)})
    pd.DataFrame(counts).to_csv(out / f"{sample}.listed_places_by_hprcs_calls.counts.tsv", sep="\t", index=False)
    pd.DataFrame(by_kind).to_csv(out / f"{sample}.listed_places_by_hprcs_calls.by_kind_of_change.tsv", sep="\t", index=False)

    # the runs themselves: how many calls each holds on the release, and of what size
    sizes = []
    for run in RUNS:
        n = np.concatenate([e - s for s, e, _ in by_run[run.key].values()]) if by_run[run.key] else np.array([], dtype=int)
        sizes.append({"sample": sample, "run": run.key, "tool": run.tool, "version": run.version, "reads": run.reads, "track": run.track,
                      "compared_by_the_list": "yes" if run in COMPARED else "no", "calls": len(n), "calls_of_at_most_1_kb": int((n <= SMALL).sum()),
                      "bases_of_the_shortest": int(n.min()) if len(n) else "", "median_bases": int(np.median(n)) if len(n) else "",
                      "bases_of_the_longest": int(n.max()) if len(n) else ""})
    pd.DataFrame(sizes).to_csv(out / f"{sample}.listed_places_by_hprcs_calls.runs.tsv", sep="\t", index=False)

    # by run and label
    by = []
    for run in RUNS:
        for rule, _ in RULES:
            n_places, n_findings = Counter(), defaultdict(set)
            for i, m in enumerate(at[rule]):
                for label in (["any label"] if m[run.key] else []) + sorted(m[run.key]):
                    for cls in (t.at[i, "class"], "every class"):
                        n_places[(cls, label)] += 1
                        n_findings[(cls, label)].add(t.at[i, "finding"])
            for (cls, label), n in sorted(n_places.items(), key=lambda kv: (kv[0][0] != "every class", kv[0][0], kv[0][1] != "any label", kv[0][1])):
                by.append({"sample": sample, "run": run.key, "tool": run.tool, "version": run.version, "reads": run.reads, "track": run.track,
                           "compared_by_the_list": "yes" if run in COMPARED else "no", "rule": rule, "class": cls, "label": label, "places": n,
                           "findings": len(n_findings[(cls, label)])})
    pd.DataFrame(by).to_csv(out / f"{sample}.listed_places_by_hprcs_calls.by_run.tsv", sep="\t", index=False)

    # the places as they lie and moved along their sequence
    moved = []
    for by_bases in MOVED_BY:
        on = ((t["start"] + by_bases >= 0) & (t["end"] + by_bases <= t["bases_of_its_sequence"])).to_numpy()
        for rule, within in RULES:
            ms, sh = (at[rule], shortest[rule]) if by_bases == 0 else marks(by_bases, within)
            for cls in sorted(set(t["class"])) + ["every class"]:
                idx = [i for i in t.index if on[i] and (cls == "every class" or t.at[i, "class"] == cls)]
                row = {"sample": sample, "class": cls, "rule": rule, "moved_by_bases": by_bases, "places_on_their_sequence": len(idx),
                       "at_a_call_of_any_run": sum(1 for i in idx if which(ms[i]) != NONE),
                       "at_a_call_of_the_two_runs_compared": sum(1 for i in idx if which(ms[i]) == TWO),
                       "at_a_label_counted_as_an_error": sum(1 for i in idx if how(ms[i]) == AN_ERROR),
                       "at_a_call_of_at_most_1_kb": sum(1 for i in idx if 0 < sh[i] <= SMALL)}
                row.update({f"at_a_call_of_{r.key}": sum(1 for i in idx if ms[i][r.key]) for r in RUNS})
                moved.append(row)
    pd.DataFrame(moved).to_csv(out / f"{sample}.listed_places_by_hprcs_calls.moved.tsv", sep="\t", index=False)

    # the two issues of NucFlag v0.3.3: whether they hold the same calls, and what the list would hold from the second
    first = pd.concat(the_list.calls_there(qc, "nucflag").values(), ignore_index=True)
    a, b = (set(map(tuple, x[["contig", "start", "end", "label"]].itertuples(index=False))) for x in (first, reissued))
    again = arrays(reissued)
    as_first = [",".join(sorted(m[COMPARED[1].key])) for m in at["as listed"]]
    as_again = [",".join(sorted(labels_near(again, c, s, e))) for c, s, e in zip(t["contig"], t["start"], t["end"])]
    issues = {"sample": sample, "calls_in_the_files_that_the_list_compared": len(a), "calls_in_the_files_issued_again": len(b),
              "the_same_as_they_are": len(a & b), "the_same_when_those_compared_are_moved_one_base_down": len({(c, s - 1, e - 1, lab) for c, s, e, lab in a} & b),
              "listed_places": len(t), "listed_places_at_a_call_of_those_compared": sum(1 for x in as_first if x),
              "listed_places_at_a_call_of_those_issued_again": sum(1 for x in as_again if x),
              "listed_places_whose_labels_differ_between_the_two": sum(1 for x, y in zip(as_first, as_again) if x != y)}
    if len(reissued):
        pd.DataFrame([issues]).to_csv(out / f"{sample}.nucflag_v0.3.3_as_reissued.tsv", sep="\t", index=False)

    whole = next(c for c in counts if c["class"] == "every class" and c["rule"] == RULES[-1][0])
    print(f"{sample}: {whole['places']} listed places; within 30 bases of a call of the two runs that the list compared {whole['places_at_a_call_of_the_two_runs_compared']}, "
          f"of other runs only {whole['places_at_a_call_of_other_runs_only']}, of no run {whole['places_at_no_call']}; "
          + (f"of the {len(a)} calls of NucFlag v0.3.3 that the list compared, {issues['the_same_as_they_are']} are in the files issued again as they are and "
             f"{issues['the_same_when_those_compared_are_moved_one_base_down']} when moved one base down; the labels of "
             f"{issues['listed_places_whose_labels_differ_between_the_two']} listed places differ between the two" if len(reissued)
             else "the files of NucFlag v0.3.3 that were issued again were not given"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    f = sub.add_parser("fetch", help="bring the files of the runs that the list did not compare")
    f.add_argument("data", help="the data root")
    f.add_argument("samples", nargs="+")
    f.add_argument("--work", default="pilot", help="folder under DATA/work")
    c = sub.add_parser("count", help="set a sample's listed places beside every run")
    c.add_argument("sample")
    c.add_argument("list", help="SAMPLE.not_supported_by_its_reads.tsv")
    c.add_argument("corrections", help="SAMPLE.corrections.tsv")
    c.add_argument("qc", help="the folder with the two runs that the list compared")
    c.add_argument("others", help="the folder that `fetch` filled: DATA/hprc_r2/SAMPLE/qc_other_runs")
    c.add_argument("out_dir")
    c.add_argument("--support", help="the table of wrong_bases_by_their_support.py")
    a = ap.parse_args()
    if a.command == "fetch":
        return fetch(Path(a.data), a.samples, a.work)
    Path(a.out_dir).mkdir(parents=True, exist_ok=True)
    count(a.sample, Path(a.list), Path(a.corrections), Path(a.qc), Path(a.others), Path(a.out_dir), Path(a.support) if a.support else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
