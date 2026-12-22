#!/usr/bin/env python3
"""The pilot's samples and files as they are run, after the change of 2026-12-21.

  as_run.py INDEX_DIR [OUT_DIR] [--free GIB]

On 2026-12-21, before any pilot sample was run, the maintainer chose HG01258 and HG02615 as the
fourth and fifth samples of part 1, in place of the two drawn samples HG01175 and HG01109, which
open part 2 (PREREGISTRATION.md, section 7). The declared tables stay as they were declared:
`draw.tsv`, `samples.tsv` and `downloads.tsv` are not changed. This script writes, beside them,

  samples_as_run.tsv     the three named samples, the two chosen ones, then the 17 drawn ones in the
                         order of the draw: the list the driver is given (`--samples`)
  downloads_as_run.tsv   every file of that list, made by `downloads.py` from the same public lists,
                         and the files of the other assemblies of the two chosen samples
                         (stage `judges`, fetched by `second_judge.py`, not by the driver)
  judges.tsv             those other assemblies: what each is made of and what it can judge
  disk_budget_as_run.tsv (with --free) the disk, sample by sample, by `budget.py` as declared, given
                         the list as run; the other assemblies and what `second_judge.py` writes are
                         not in it (PLAN.md, "Part 1 as it is run")

The driver tells a sample's stages from two columns, `both_parents_in_nygc_30x` and
`hgsvc3_assemblies`, so the two chosen samples run as a drawn sample does. `tables.py` takes its
estimates from the samples whose `chosen` is `drawn` and its seven comparisons from those whose
`chosen` is `named`; the two are `chosen` and enter neither.

Nothing of a sample is fetched or opened here: the sizes are the Content-Length of header-only
requests, as in `downloads.py`.
"""

from __future__ import annotations

import csv
import importlib.util
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHOSEN = ("HG01258", "HG02615")
ONT = "https://1000g-ont.s3.amazonaws.com/"
SHASTA, R10, PACBIO = "PROCESSED_DATA/ASSEMBLIES/NAPU_PIPELINE_FASTAS/", "PROCESSED_DATA/ASSEMBLIES/R10_HIFIASM/", "1KGP_PacBio_WGS/Assembly/Trio_Assembly/"
R10_NAME = "HG01258.ONT.R10.LSK114.dorado081_sup_5mCG_5hmCG_500.unaligned"
R9_NAME = "HG02615-ONT-hg38-R9-LSK110-guppy-sup-5hmc_5mc_cg"
# sample, judge (the read-set label it is scanned under), what it is made of, the two haplotype files, what it can judge
JUDGES = [
    ("HG01258", "hifi_trio", "PacBio HiFi reads of the 1KGP PacBio collection, other reads than HPRC's; hifiasm with the parents' reads",
     [PACBIO + f"HG01258-W-0/HG01258-W-0.hifiasm.dip.hap{h}.p_ctg.gfa.fasta.gz" for h in (1, 2)],
     "copies and bases: an assembly of HiFi reads, as the release is. It shares the release's assembler and the parents, so an error that both make the same way is not seen"),
    ("HG01258", "ont_hifiasm", "nanopore R10.4.1 reads (LSK114, dorado sup) of the 1kG-ONT collection; hifiasm in its nanopore mode, without the parents",
     [R10 + f"{R10_NAME}/{R10_NAME}_asm_{h}.fa" for h in (1, 2)],
     "copies: another technology and no parents. For bases it is weaker than a HiFi assembly"),
    ("HG01258", "ont_shasta", "nanopore R10.4.1 reads (LSK114) of the 1kG-ONT collection; Shasta and HapDup, the dual assembly",
     [SHASTA + f"HG01258/HG01258_hapdup_dual_{h}.fasta" for h in (1, 2)],
     "copies of larger stretches: a draft from another technology and another assembler. Not bases"),
    ("HG02615", "ont_shasta", "nanopore R9.4.1 reads (LSK110, guppy sup) of the 1kG-ONT collection; Shasta and HapDup, the dual assembly",
     [SHASTA + f"HG02615/{R9_NAME}.hapdup_dual_{h}.fasta" for h in (1, 2)],
     "copies of larger stretches only: a draft from the older nanopore chemistry, and the sample's one assembly of both haplotypes from other reads. Not bases"),
]
# Not judges: HG02615's two Flye assemblies (R9; ultra-long R10) hold each stretch once and not once a haplotype, and
# the frozen scorer labels a k-mer with the number of copies an assembly holds, so it cannot take them.


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def samples_as_run() -> list[dict]:
    rows = list(csv.DictReader(open(HERE / "samples.tsv"), delimiter="\t"))
    draw = {r["sample"]: r for r in csv.DictReader(open(HERE / "draw.tsv"), delimiter="\t")}
    named, drawn = [r for r in rows if r["chosen"] == "named"], [r for r in rows if r["chosen"] == "drawn"]
    assert len(named) == 3 and len(drawn) == 17, (len(named), len(drawn))
    chosen = []
    for s in CHOSEN:
        d = draw[s]
        chosen.append({"sample": s, "chosen": "chosen", "rank_in_the_draw": d["rank"],
                       **{c: d[c] for c in ("population", "superpopulation", "sex", "father", "mother", "both_parents_in_nygc_30x", "nygc_set", "hprc_assembly",
                                            "hgsvc3_assemblies")}})
    out = named + chosen + drawn
    return [{**r, "order": str(i + 1)} for i, r in enumerate(out)]


def main() -> None:
    args = [a for a in sys.argv[1:]]
    free = None
    if "--free" in args:
        free = args[args.index("--free") + 1]
        del args[args.index("--free"):args.index("--free") + 2]
    index_dir = Path(args[0])
    out = Path(args[1]) if len(args) > 1 else HERE
    samples = samples_as_run()
    cols = list(csv.DictReader(open(HERE / "samples.tsv"), delimiter="\t").fieldnames)
    with open(out / "samples_as_run.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(samples)

    # every file of the list, by downloads.py from the public lists; the declared samples' rows must come out as declared
    with tempfile.TemporaryDirectory() as tmp:
        made = Path(tmp) / "downloads.tsv"
        subprocess.run([sys.executable, str(HERE / "downloads.py"), str(index_dir), tmp, str(out / "samples_as_run.tsv"), str(made)], check=True)
        rows = list(csv.DictReader(open(made), delimiter="\t"))
    declared = list(csv.DictReader(open(HERE / "downloads.tsv"), delimiter="\t"))
    order = {r["sample"]: i for i, r in enumerate(samples)}
    again = sorted((r for r in rows if r["sample"] not in CHOSEN), key=lambda r: [x["sample"] for x in declared].index(r["sample"]))
    if again != declared:
        raise SystemExit("the declared samples' files do not come out as downloads.tsv has them: the public lists have changed")

    # the other assemblies of the two chosen samples
    head = load("downloads").head
    judges = []
    for sample, judge, made_of, files, can in JUDGES:
        sizes = [head(ONT + f) for f in files]
        if min(sizes) <= 0:
            raise SystemExit(f"no size for a file of {sample}'s assembly {judge}: the request failed")
        for h, (f, n) in enumerate(zip(files, sizes), start=1):
            rows.append({"sample": sample, "what": f"other assembly `{judge}`, haplotype {h} ({made_of.split(';')[0]})", "stage": "judges",
                         "kept_until": "the record is accepted", "url": ONT + f, "path_under_DATA": f"other_assemblies/{sample}/{judge}/{Path(f).name}",
                         "bytes": str(n), "size_from": "header-only request", "md5_published": "", "reads_published": ""})
        judges.append({"sample": sample, "judge": judge, "made_of": made_of, "files": "; ".join(Path(f).name for f in files),
                       "gib": f"{sum(sizes) / 2**30:.2f}", "what_it_can_judge": can})
    rows.sort(key=lambda r: order[r["sample"]])
    with open(out / "downloads_as_run.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(declared[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(out / "judges.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(judges[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(judges)

    def gib(sel) -> float:
        return sum(int(r["bytes"]) for r in rows if r["path_under_DATA"] and not r["path_under_DATA"].endswith("/") and sel(r)) / 2**30

    if free is not None:  # budget.py reads the two tables beside it: it is given the list as run in a folder of its own
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy2(HERE / "budget.py", tmp)
            shutil.copy2(out / "samples_as_run.tsv", Path(tmp) / "samples.tsv")
            with open(Path(tmp) / "downloads.tsv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(declared[0]), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(r for r in rows if r["stage"] != "judges")
            print(subprocess.run([sys.executable, str(Path(tmp) / "budget.py"), free], capture_output=True, text=True, check=True).stdout, end="")
            # budget.py gives every sample that is not drawn the named samples' note; the two chosen ones run as a drawn one does
            budget = list(csv.DictReader(open(Path(tmp) / "disk_budget.tsv"), delimiter="\t"))
            for r in budget:
                if r["chosen"] == "chosen":
                    r["kept_until"] = "the record is accepted; its other assemblies and their databases, which this table leaves out, stay until then (see PLAN.md)"
            with open(out / "disk_budget_as_run.tsv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(budget[0]), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(budget)

    part1 = {r["sample"] for r in samples[:5]}
    print(f"{len(samples)} samples; to the drive {gib(lambda r: True):.1f} GiB in all: part 1 {gib(lambda r: r['sample'] in part1):.1f} "
          f"(of that the other assemblies {gib(lambda r: r['stage'] == 'judges'):.1f}), part 2 {gib(lambda r: r['sample'] not in part1):.1f}")
    for s in samples[:5]:
        print(f"  {s['sample']}: {gib(lambda r: r['sample'] == s['sample']):.1f} GiB")


if __name__ == "__main__":
    main()
