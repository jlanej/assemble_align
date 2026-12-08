#!/usr/bin/env python3
"""Every file the pilot fetches or reads remotely, with its address and size: downloads.tsv.

  downloads.py INDEX_DIR [OUT_DIR] [SAMPLES.tsv OUT.tsv]

With no list given it reads samples.tsv and writes downloads.tsv; the rehearsal on the two people who
have been run before has a list and a table of its own (rehearsal_samples.tsv, rehearsal_downloads.tsv).

Nothing of a sample is fetched or opened here. The addresses come from public file lists, which
are fetched into INDEX_DIR when they are not there yet (12 tables, 2.9 MB together):

  HPRC release 2     data_tables/ of github.com/human-pangenomics/hprc_intermediate_assembly: the
                     assembly index, and the tables that say where the HiFi-to-assembly alignment,
                     the segmental-duplication and satellite annotation and the Flagger and NucFlag
                     calls of each sample are
  NYGC 30x           the two sequence indexes on the 1000 Genomes server (run, MD5, base count)
  HGSVC3             the manifests of the batches that hold the assemblies (file, size, MD5)

Sizes are those manifests' where they give one, and otherwise the Content-Length of a header-only
request. MD5 sums are given where a table publishes them; the HPRC assemblies carry theirs in a
`.md5` file beside each FASTA, which the driver fetches with it.
The NYGC index also gives the number of reads of each CRAM, which the driver holds a count against.

The column `stage` names the driver stage that fetches a file, `kept_until` what removes it.
"""

from __future__ import annotations

import csv
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GH = "https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables/"
KG = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
H3 = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/"
S3_HPRC = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"
S3_KG = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/"
INDEXES = {
    "assemblies_release2_v1.0.index.csv": GH + "assemblies_release2_v1.0.index.csv",
    "flagger_hifi_processing_metadata_v0.1.csv": GH + "assembly_qc/flagger/flagger_hifi_processing_metadata_v0.1.csv",
    "flagger_hifi_v0.1.csv": GH + "assembly_qc/flagger/flagger_hifi_v0.1.csv",
    "nucflag_pre_release_v0.2.index.csv": GH + "assembly_qc/nucflag/nucflag_pre_release_v0.2.index.csv",
    "segdups_hprc_r2_v1.1.index.csv": GH + "annotation/segdups/segdups_hprc_r2_v1.1.index.csv",
    "censat_hprc_r2_v1.0.index.csv": GH + "annotation/censat/censat_hprc_r2_v1.0.index.csv",
    "1000G_2504_high_coverage.sequence.index": KG + "1000G_2504_high_coverage.sequence.index",
    "1000G_698_related_high_coverage.sequence.index": KG + "1000G_698_related_high_coverage.sequence.index",
    "20230818_verkko_batch1.MANIFEST.txt": H3 + "20230818_verkko_batch1/20230818_verkko_batch1.MANIFEST.txt",
    "20240201_verkko_batch3.manifest.tsv": H3 + "20240201_verkko_batch3/20240201_verkko_batch3.manifest.tsv",
    "20240106_hifiasm_ont_batch1_manifest.txt": H3 + "20240106_hifiasm_ont_batch1/20240106_hifiasm_ont_batch1_manifest.txt",
    "20240318_hifiasm_ont_batch2_manifest.txt": H3 + "20240318_hifiasm_ont_batch2/20240318_hifiasm_ont_batch2_manifest.txt",
}
# The files of an HGSVC3 Verkko assembly that are run and counted: the seven kinds of the held-out
# test on NA19240 (batch 3). Batch 1, which holds the three named samples, also ships every EBV and
# mitochondrial contig (asm-ebv, asm-mito; the exemplar is one of them) and the sequences set aside
# as contaminants; these are not used.
VERKKO = ["vrk-ps-sseq.asm-hap1", "vrk-ps-sseq.asm-hap2", "vrk-ps-sseq.asm-unassigned", "vrk-ps-sseq.asm-disconnected",
          "vrk-ps-sseq.asm-rdna", "ps-sseq.exemplar-ebv", "ps-sseq.exemplar-mito"]
COLUMNS = ["sample", "what", "stage", "kept_until", "url", "path_under_DATA", "bytes", "size_from", "md5_published", "reads_published"]


def fetch_indexes(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    for name, url in INDEXES.items():
        if not (folder / name).is_file():
            with urllib.request.urlopen(url, timeout=180) as r:
                (folder / name).write_bytes(r.read())


def https(location: str) -> str:
    assert location.startswith("s3://human-pangenomics/"), location
    return S3_HPRC + location[len("s3://human-pangenomics/"):]


def head(url: str) -> int:
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
                return int(r.headers["Content-Length"])
        except Exception:  # noqa: BLE001  (a refused or slow request is tried again, then reported)
            if attempt == 3:
                return -1
    return -1


def main() -> None:
    idx = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
    fetch_indexes(idx)
    samples_file = Path(sys.argv[3]) if len(sys.argv) > 4 else out / "samples.tsv"
    out_file = Path(sys.argv[4]) if len(sys.argv) > 4 else out / "downloads.tsv"
    samples = list(csv.DictReader(open(samples_file), delimiter="\t"))

    def table(name: str) -> list[dict]:
        return list(csv.DictReader(open(idx / name)))

    asm = table("assemblies_release2_v1.0.index.csv")
    where = {n: table(n) for n in ("flagger_hifi_v0.1.csv", "nucflag_pre_release_v0.2.index.csv", "segdups_hprc_r2_v1.1.index.csv",
                                   "censat_hprc_r2_v1.0.index.csv")}
    bam = {r["sample_id"]: r for r in table("flagger_hifi_processing_metadata_v0.1.csv")}
    cram = {}
    for name, sub in (("1000G_2504_high_coverage.sequence.index", "data"), ("1000G_698_related_high_coverage.sequence.index", "additional_698_related/data")):
        lines = [ln.rstrip("\n") for ln in open(idx / name) if ln.strip()]
        header = [ln for ln in lines if ln.startswith("#")][-1].lstrip("#").split("\t")
        for ln in lines:
            if ln.startswith("#"):
                continue
            fields = ln.split("\t")
            if len(fields) == len(header) + 1:  # the index of the 698 carries one empty column more than its header
                del fields[11]
            assert len(fields) == len(header), name
            r = dict(zip(header, fields))
            s = r["SAMPLE_NAME"].strip()
            cram[s] = {"url": f"{S3_KG}{sub}/{r['RUN_ID']}/{s}.final.cram", "md5": r["MD5SUM"], "bases": r["BASE_COUNT"], "reads": r["READ_COUNT"]}
    manifest = {}
    for name in [n for n in INDEXES if "verkko" in n or "hifiasm" in n]:
        batch = name.split(".")[0].replace("_manifest", "")
        for ln in open(idx / name):
            t = ln.rstrip("\n").split("\t")
            if len(t) == 3:
                path = t[0] if t[0].startswith(batch) else f"{batch}/{t[0]}"
                manifest[path] = (int(t[1]), t[2])

    rows = []

    def add(sample, what, stage, kept, url, rel, size=None, md5="", reads=""):
        rows.append({"sample": sample, "what": what, "stage": stage, "kept_until": kept, "url": url, "path_under_DATA": rel,
                     "bytes": "" if size is None else size, "size_from": "" if size is None else "manifest", "md5_published": md5,
                     "reads_published": reads})

    def in_a_batch(suffix: str) -> str:
        """The one manifest line that ends with `suffix`: which batch holds a sample's assembly."""
        found = [k for k in manifest if k.endswith(suffix)]
        assert len(found) == 1, (suffix, found)
        return found[0]

    for s in samples:
        name, trio, named = s["sample"], s["both_parents_in_nygc_30x"] == "yes", s["hgsvc3_assemblies"] == "yes"
        haps = sorted((r for r in asm if r["sample_id"] == name), key=lambda r: r["haplotype"])
        assert len(haps) == 2, (name, len(haps))
        for r in haps:
            for col, ext in (("assembly", ""), ("assembly_fai", ".fai"), ("assembly_md5", ".md5")):
                u = https(r[col])
                add(name, f"release, haplotype {r['haplotype']} ({r['assembly_method']} {r['assembly_method_version']}, {r['phasing']}){ext}",
                    "fetch", "the record is accepted", u, f"hprc_r2/{name}/{u.rsplit('/', 1)[1]}")
        people = [("child", name)] + ([("mother", s["mother"]), ("father", s["father"])] if trio else [])
        for role, person in people:
            c = cram[person]
            kept = "the sample's last pass over its reads" if role == "child" else "its reads are counted"
            add(name, f"reads of the {role}, {person} (NYGC 30x CRAM; {int(c['bases']) / 1e9:.1f} Gb)", "fetch", kept, c["url"], f"nygc/{person}.final.cram",
                md5=c["md5"], reads=c["reads"])
            # the CRAM's index is not fetched: no stage reads it (the server lists two of the pilot's with a size of zero)
        b = bam[name]
        add(name, "the release's own long reads: HiFi aligned to the release (read remotely, by region)", "long, adjudicate", "never on the drive",
            https(b["bam"]), "")
        add(name, "the release's own long reads: index of that alignment (cached by samtools)", "long, adjudicate", "the record is accepted",
            https(b["bai"]), f"work/pilot/{name}/long/joins/")
        if named:
            for tab, sub in (("segdups_hprc_r2_v1.1.index.csv", "annot"), ("censat_hprc_r2_v1.0.index.csv", "annot")):
                for r in sorted((r for r in where[tab] if r["sample_id"] == name), key=lambda r: r["haplotype"]):
                    u = https(r["location"])
                    add(name, f"HPRC annotation, haplotype {r['haplotype']}: {'segmental duplications' if 'segdups' in tab else 'satellites'}",
                        "plant", "the record is accepted", u, f"hprc_r2/{name}/{sub}/{u.rsplit('/', 1)[1]}")
            for kind in VERKKO:
                rel = in_a_batch(f"/assemblies/{name}/{name}.{kind}.fasta.gz")
                size, md5 = manifest[rel]
                add(name, f"HGSVC3 Verkko assembly: {kind.split('.')[-1]}", "fetch", "the record is accepted", H3 + rel,
                    f"hgsvc3/{name}/verkko/{rel.rsplit('/', 1)[1]}", size, md5)
            for hap in ("hap1", "hap2"):
                rel = in_a_batch(f"/{name}/{name}-hifiasm-{hap}.fasta.gz")
                size, md5 = manifest[rel]
                add(name, f"HGSVC3 hifiasm assembly: {hap}", "fetch", "the record is accepted", H3 + rel,
                    f"hgsvc3/{name}/hifiasm/{rel.rsplit('/', 1)[1]}", size, md5)
        # HPRC's published calls: fetched only after the sample's scored run (the three named samples, to keep
        # planted errors away from them) or after every scored run (the others, for the tables of stage 3)
        for tab, tool in (("flagger_hifi_v0.1.csv", "Flagger"), ("nucflag_pre_release_v0.2.index.csv", "NucFlag")):
            for r in sorted((r for r in where[tab] if r["sample_id"] == name), key=lambda r: r["haplotype"]):
                u = https(r["location"])
                add(name, f"HPRC's published {tool} calls, haplotype {r['haplotype']}", "plant" if named else "published_calls",
                    "the record is accepted", u, f"hprc_r2/{name}/qc/{u.rsplit('/', 1)[1]}")

    todo = [r for r in rows if r["bytes"] == ""]
    with ThreadPoolExecutor(max_workers=12) as ex:
        for r, size in zip(todo, ex.map(lambda r: head(r["url"]), todo)):
            r["bytes"], r["size_from"] = size, "header-only request"
    missing = [r for r in rows if int(r["bytes"]) < 0]
    with open(out_file, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    total = sum(int(r["bytes"]) for r in rows if r["path_under_DATA"] and not r["path_under_DATA"].endswith("/") and int(r["bytes"]) > 0)
    print(f"{len(rows)} files, {total / 2**30:.1f} GiB to the drive; no size for {len(missing)}")
    for r in missing:
        print("  no size:", r["sample"], r["url"])


if __name__ == "__main__":
    main()
