#!/usr/bin/env python3
"""Match Meltome melting temperatures to crystal structures by sequence.

    python scripts/benchmark/build_stability.py WORKDIR MMSEQS_BINARY CACHE_DIR

WORKDIR holds the wwPDB index files of build_cohort.py and train/val/test_meltome.csv from
Zenodo 24504578 (CC BY 4.0; measurements: Meltome Atlas, Jarzab et al. 2020). One protein per
homology cluster of that dataset is kept: the best-resolved match. Prints counts only.
"""
import csv, gzip, hashlib, json, subprocess, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from fetch import ROOT, extract  # noqa: E402

RULES = {"max_resolution": 2.5, "min_seq_id": 0.95, "coverage_both": 0.8, "min_length": 60, "max_length": 600}


def main(work, mmseqs, cache):
    work = Path(work)
    res = {}
    for line in (work / "entries.idx").read_text(errors="replace").splitlines()[2:]:
        c = line.split("\t")
        if len(c) >= 8 and c[7].strip() == "X-RAY DIFFRACTION":
            try:
                res[c[0].lower()] = float(c[6].split(",")[0])
            except ValueError:
                pass
    with gzip.open(work / "pdb_seqres.txt.gz", "rt") as f, (work / "pdb.fasta").open("w") as g:
        for head in f:
            seq = next(f).strip()
            if "mol:protein" in head and res.get(head[1:5], 9) <= RULES["max_resolution"] \
                    and RULES["min_length"] <= len(seq) <= RULES["max_length"]:
                g.write(f">{head[1:].split()[0]}\n{seq}\n")
    prot = {}
    for part in ("train", "val", "test"):
        for r in csv.DictReader((work / f"{part}_meltome.csv").open()):
            if r["Is_Melter"] == "True" and r["Tm"]:
                prot[r["ID"]] = r
    with (work / "melt.fasta").open("w") as g:
        for k, r in prot.items():
            g.write(f">{k}\n{r['sequence']}\n")
    subprocess.run([mmseqs, "easy-search", work / "melt.fasta", work / "pdb.fasta", work / "hits.tsv", work / "tmp2",
                    "--min-seq-id", str(RULES["min_seq_id"]), "-c", str(RULES["coverage_both"]), "--cov-mode", "0",
                    "-s", "2", "--max-seqs", "50", "-v", "1", "--format-output", "query,target,fident"], check=True)
    best = defaultdict(list)
    for line in (work / "hits.tsv").read_text().splitlines():
        q, t, i = line.split("\t")
        best[prot[q]["cluster#"]].append((res[t[:4]], t, q, float(i)))
    picks = [min(v) for _, v in sorted(best.items())]
    with ThreadPoolExecutor(12) as ex:
        got = list(ex.map(lambda p: extract(p[1][:4], cache, p[1][5:]), picks))
    keep = [(p, d, r) for p, (_, d, r) in zip(picks, got) if d]
    np.savez_compressed(ROOT / "data/benchmark/stability.npz", n=np.array([len(d[1]) for _, d, _ in keep]),
                        xyz=np.concatenate([d[0] for _, d, _ in keep]).astype(np.float32))
    meta = [{"protein": p[2], "structure": p[1], "resolution": p[0], "identity": p[3], "sha256": r["sha256"],
             "tm": float(prot[p[2]]["Tm"]), "organism": prot[p[2]]["Organism"]} for p, d, r in keep]
    src = {f"{s}_meltome.csv": hashlib.sha256((work / f"{s}_meltome.csv").read_bytes()).hexdigest() for s in ("train", "val", "test")}
    (ROOT / "data/benchmark/stability_meta.json").write_text(json.dumps(
        {"source": "doi:10.5281/zenodo.24504578", "source_sha256": src, "rules": RULES, "proteins_with_tm": len(prot),
         "clusters_matched": len(picks), "entries": meta}, indent=1) + "\n")
    print(len(prot), "proteins with Tm;", len(picks), "clusters matched;", len(keep), "kept")


main(*sys.argv[1:])
