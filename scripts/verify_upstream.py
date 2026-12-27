#!/usr/bin/env python3
"""Compare committed PDB files with an official wwPDB snapshot (needs network).

    python scripts/verify_upstream.py [YYYYMMDD]     default 20260101

Nothing is written to the repository.
"""
import gzip
import hashlib
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from wct_protein import pdb  # noqa: E402


def main():
    date = sys.argv[1] if len(sys.argv) > 1 else "20260101"
    manifest = pdb.load_manifest()
    bad = 0
    for pid, e in manifest["structures"].items():
        low = pid.lower()
        url = manifest["official_snapshot_template"].format(date=date, mid=low[1:3], id=low)
        with urllib.request.urlopen(url, timeout=60) as r:
            upstream = hashlib.sha256(gzip.decompress(r.read())).hexdigest()
        same = upstream == e["sha256"]
        bad += not same
        print(f"{pid}  {'identical' if same else 'DIFFERS'}  {upstream}")
    sys.exit(f"{bad} file(s) differ from snapshot {date}" if bad else 0)


if __name__ == "__main__":
    main()
