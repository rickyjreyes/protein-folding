#!/usr/bin/env python3
"""Regenerate data/manifest.json from the committed PDB files (offline)."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wct_protein import pdb  # noqa: E402

MANUSCRIPT = {"1CRN", "1UBQ", "1J85", "1Z3H", "1XD3"}
SNAPSHOT = "https://pdbsnapshots.s3.us-west-2.amazonaws.com/{date}/pub/pdb/data/structures/divided/pdb/{mid}/pdb{id}.ent.gz"


def record(lines, tag, start=10):
    return re.sub(r"\s+", " ", " ".join(l[start:].strip() for l in lines if l.startswith(tag))).strip()


def entry(path):
    pid = path.stem.upper()
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    res = next((l for l in lines if l.startswith("REMARK   2 RESOLUTION.")), "")
    number = re.search(r"(\d+\.\d+) ANGSTROMS", res)
    a = pdb.read_ca(path, "A")
    return {
        "file": path.name,
        **pdb.digests(path),
        "header_title": record(lines, "TITLE "),
        "molecules": re.findall(r"MOLECULE: ([^;]+);", record(lines, "COMPND")),
        "organism": sorted(set(re.findall(r"ORGANISM_SCIENTIFIC: ([^;]+);", record(lines, "SOURCE")))),
        "method": record(lines, "EXPDTA"),
        "resolution_angstrom": float(number.group(1)) if number else None,
        "deposited": lines[0][50:59],
        "latest_revision": next(l for l in lines if l.startswith("REVDAT"))[13:22],
        "primary_citation_doi": record(lines, "JRNL        DOI", 19).lower(),
        "chains": pdb.chains(path),
        "models": pdb.n_models(path),
        "chain_a_ca_sites": len(a),
        "chain_a_contiguous_segments": [len(s) for s in pdb.split_contiguous(a)],
        "used_in_manuscript": pid in MANUSCRIPT,
    }


def main():
    out = {
        "description": "Committed wwPDB coordinate files. Bytes are frozen by SHA-256.",
        "source": "Worldwide Protein Data Bank (wwPDB), legacy PDB format",
        "source_url_template": "https://files.rcsb.org/download/{ID}.pdb",
        "official_snapshot_template": SNAPSHOT,
        "upstream_verification": {
            "checked": "2026-12-27",
            "snapshots": ["20250101", "20260101"],
            "result": "all 12 files byte-identical to both official annual snapshots",
            "command": "python scripts/verify_upstream.py",
        },
        "first_committed": "2026-02-02 (commit 5987113); original retrieval date not recorded",
        "licence": "CC0 1.0 Universal (wwPDB archive policy); cite the primary publications",
        "structures": {p.stem.upper(): entry(p) for p in sorted(ROOT.glob("*.pdb"))},
    }
    pdb.MANIFEST.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {pdb.MANIFEST.relative_to(ROOT)}: {len(out['structures'])} structures")


if __name__ == "__main__":
    main()
