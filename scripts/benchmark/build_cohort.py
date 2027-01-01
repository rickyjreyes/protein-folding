#!/usr/bin/env python3
"""Choose the benchmark cohort from sequence metadata alone, before reading coordinates.

    python scripts/benchmark/build_cohort.py WORKDIR MMSEQS_BINARY

WORKDIR must hold entries.idx, pdb_entry_type.txt and pdb_seqres.txt.gz from the wwPDB
snapshot named below. Writes data/benchmark/cohort.json. No B-factor or coordinate is read.
"""
import gzip, hashlib, json, subprocess, sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SNAPSHOT = "20260101"
BASE = f"https://pdbsnapshots.s3.us-west-2.amazonaws.com/{SNAPSHOT}/pub/pdb/derived_data"
RULES = {"method": "X-RAY DIFFRACTION", "max_resolution": 1.8, "min_length": 60,
         "max_length": 350, "protein_chains_in_entry": 1, "min_seq_id": 0.25,
         "coverage": 0.5, "seed": 20261227, "n_development": 200, "n_test": 800}


def main(work, mmseqs):
    work = Path(work)
    kind = {l.split("\t")[0]: l.split("\t")[1:3] for l in (work / "pdb_entry_type.txt").read_text().splitlines()}
    seqs = defaultdict(list)
    with gzip.open(work / "pdb_seqres.txt.gz", "rt") as f:
        for head in f:
            seq = next(f).strip()
            seqs[head[1:5]].append((head.split()[0][6:], "mol:protein" in head, seq))
    info = {}
    for line in (work / "entries.idx").read_text(errors="replace").splitlines()[2:]:
        c = line.split("\t")
        if len(c) >= 8 and c[7].strip() == RULES["method"]:
            try:
                info[c[0].lower()] = (float(c[6].split(",")[0]), c[2])
            except ValueError:
                pass
    repo = {i.lower() for i in json.loads((ROOT / "data/manifest.json").read_text())["structures"]}
    chosen = {}
    for pid, chains in seqs.items():
        prot = [c for c in chains if c[1]]
        if (pid in info and kind.get(pid, [""])[0] == "prot" and len(prot) == 1 == len(chains)
                and info[pid][0] <= RULES["max_resolution"]
                and RULES["min_length"] <= len(prot[0][2]) <= RULES["max_length"]
                and prot[0][2].count("X") <= 0.05 * len(prot[0][2])):
            chosen[pid] = prot[0]
    fasta = work / "candidates.fasta"
    with fasta.open("w") as f:
        for pid in sorted(chosen):
            f.write(f">{pid}\n{chosen[pid][2]}\n")
        for pid in sorted(repo):  # structures already studied here, to exclude their families
            for name, prot, seq in seqs[pid]:
                if prot and len(seq) >= 20:
                    f.write(f">repo_{pid}_{name}\n{seq}\n")
    subprocess.run([mmseqs, "easy-cluster", fasta, work / "clu", work / "tmp", "--min-seq-id",
                    str(RULES["min_seq_id"]), "-c", str(RULES["coverage"]), "--cov-mode", "1",
                    "--cluster-mode", "1", "-s", "7.5", "-v", "1"], check=True)
    clusters = defaultdict(list)
    for line in (work / "clu_cluster.tsv").read_text().splitlines():
        rep, member = line.split("\t")
        clusters[rep].append(member)
    excluded = sum(any(m.startswith("repo_") for m in v) for v in clusters.values())
    families = sorted(sorted(v) for v in clusters.values() if not any(m.startswith("repo_") for m in v))
    order = np.random.default_rng(RULES["seed"]).permutation(len(families))
    rows = []
    for rank, i in enumerate(order[: RULES["n_development"] + RULES["n_test"]]):
        fam = families[i]
        pid = min(fam, key=lambda p: (info[p][0], p))
        same = [p for p in fam if p != pid and chosen[p][2] == chosen[pid][2]]
        rows.append({"id": pid, "chain": chosen[pid][0], "resolution": info[pid][0],
                     "accession": info[pid][1], "length": len(chosen[pid][2]),
                     "split": "development" if rank < RULES["n_development"] else "test",
                     "family_size": len(fam), "replicates": sorted(same, key=lambda p: (info[p][0], p))[:10],
                     "sequence": chosen[pid][2]})
    src = {n: hashlib.sha256((work / n).read_bytes()).hexdigest()
           for n in ("entries.idx", "pdb_entry_type.txt", "pdb_seqres.txt.gz")}
    version = subprocess.run([mmseqs, "version"], capture_output=True, text=True).stdout.strip()
    out = {"snapshot": SNAPSHOT, "source": BASE, "source_sha256": src, "mmseqs2": version, "rules": RULES,
           "candidate_chains": len(chosen), "families": len(families),
           "families_excluded_as_already_studied": excluded, "entries": rows}
    (ROOT / "data/benchmark/cohort.json").write_text(json.dumps(out, indent=1) + "\n")
    print({k: v for k, v in out.items() if k != "entries"})
    print("test entries with >=4 replicates:", sum(len(r["replicates"]) >= 4 and r["split"] == "test" for r in rows))


main(*sys.argv[1:])
