#!/usr/bin/env python3
"""Download cohort structures and extract one C-alpha record per entry.

    python scripts/benchmark/fetch.py development CACHE_DIR
    python scripts/benchmark/fetch.py test CACHE_DIR
    python scripts/benchmark/fetch.py test_replicates CACHE_DIR

Writes data/benchmark/<split>.npz and <split>_receipt.json (SHA-256 of every source file,
and the reason for every rejected entry). Selenomethionine (MSE) is read as methionine.
"""
import gzip, hashlib, json, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split(),
              "ARNDCQEGHILKMFPSTWYVM"))


def download(pid, cache):
    path = Path(cache) / f"pdb{pid}.ent.gz"
    if not path.exists():
        url = (f"https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/data/structures/"
               f"divided/pdb/{pid[1:3]}/pdb{pid}.ent.gz")
        for attempt in range(3):
            try:
                path.write_bytes(urllib.request.urlopen(url, timeout=30).read())
                break
            except Exception as e:  # noqa: BLE001
                err = str(e)
        else:
            return None, err
    return path.read_bytes(), None


def parse(blob, chain=None):
    xyz, b, seq, seen = [], [], [], set()
    for l in gzip.decompress(blob).decode("ascii", "replace").splitlines():
        if l.startswith("ENDMDL"):
            break
        if (l.startswith("ATOM  ") or l[:6] == "HETATM" and l[17:20] == "MSE") and l[12:16] == " CA " \
                and l[17:20] in AA:
            chain = chain or l[21]
            if l[21] != chain or l[22:27] in seen:  # first alternate location only
                continue
            seen.add(l[22:27])
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            b.append(float(l[60:66]))
            seq.append(AA[l[17:20]])
    return np.array(xyz), np.array(b), "".join(seq)


def extract(pid, cache, chain=None):
    blob, err = download(pid, cache)
    if blob is None:
        return pid, None, {"rejected": f"download: {err}"}
    x, b, s = parse(blob, chain)
    rec = {"sha256": hashlib.sha256(blob).hexdigest()}
    if len(x) < 60:
        return pid, None, rec | {"rejected": "fewer than 60 C-alpha atoms"}
    d = np.linalg.norm(np.diff(x, axis=0), axis=1)
    cuts = np.flatnonzero((d > 5) | (d < 1)) + 1
    i = max(np.split(np.arange(len(x)), cuts), key=len)
    if len(i) < 60 or len(i) < 0.9 * len(x):
        return pid, None, rec | {"rejected": "longest unbroken segment below 60 residues or 90%"}
    x, b, s = x[i], b[i], s[i[0]: i[-1] + 1]
    if len(np.unique(b)) < 0.5 * len(b):
        return pid, None, rec | {"rejected": "B-factors not refined per residue"}
    return pid, (x, b, s), rec | {"n": len(x)}


def main(split, cache):
    Path(cache).mkdir(parents=True, exist_ok=True)
    rows = json.loads((ROOT / "data/benchmark/cohort.json").read_text())["entries"]
    if split.endswith("_replicates"):
        ids = [p for r in rows if r["split"] == split.split("_")[0] for p in r["replicates"]]
    else:
        ids = [r["id"] for r in rows if r["split"] == split]
    with ThreadPoolExecutor(12) as ex:
        got = list(ex.map(lambda p: extract(p, cache), ids))
    ok = [(p, d) for p, d, _ in got if d]
    np.savez_compressed(ROOT / f"data/benchmark/{split}.npz",
                        ids=np.array([p for p, _ in ok]), n=np.array([len(d[1]) for _, d in ok]),
                        xyz=np.concatenate([d[0] for _, d in ok]).astype(np.float32),
                        b=np.concatenate([d[1] for _, d in ok]).astype(np.float32),
                        seq=np.array([d[2] for _, d in ok]))
    receipt = {"requested": len(ids), "accepted": len(ok), "files": {p: r for p, _, r in got}}
    (ROOT / f"data/benchmark/{split}_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    why = [r["rejected"].split(":")[0] for _, _, r in got if "rejected" in r]
    print(split, len(ids), "requested,", len(ok), "accepted;", {w: why.count(w) for w in set(why)})


if __name__ == "__main__":
    main(*sys.argv[1:])
