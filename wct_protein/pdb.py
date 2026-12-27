"""Offline PDB C-alpha reading, chain splitting and checksum verification."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "manifest.json"


def load_manifest() -> dict:
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def digests(path) -> dict:
    """SHA-256 and Git blob SHA-1 of a file's exact bytes."""
    data = Path(path).read_bytes()
    blob = b"blob %d\0" % len(data) + data
    return {
        "sha256": hashlib.sha256(data).hexdigest(),
        "git_blob_sha1": hashlib.sha1(blob).hexdigest(),
        "bytes": len(data),
    }


def structure_path(pdb_id: str, verify: bool = True) -> Path:
    """Path of a committed structure; raises if its bytes differ from the manifest."""
    entry = load_manifest()["structures"][pdb_id.upper()]
    path = ROOT / entry["file"]
    if verify:
        got = digests(path)["sha256"]
        if got != entry["sha256"]:
            raise ValueError(f"{path.name}: SHA-256 {got} does not match data/manifest.json")
    return path


def read_ca(path, chain: str = "A", model: int | None = None) -> np.ndarray:
    """C-alpha coordinates of one chain, in file order.

    Selection rule of the manuscript (Appendix C): ``ATOM`` records only, alternate
    location blank or ``A``. For files with MODEL records the first model is read
    unless ``model`` is given. HETATM residues (for example selenomethionine) are not
    read, so they appear as chain breaks.
    """
    want = 1 if model is None else model
    current, xyz = 1, []
    for line in Path(path).read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("MODEL "):
            current = int(line.split()[1])
        elif (
            current == want
            and line.startswith("ATOM  ")
            and line[12:16].strip() == "CA"
            and line[16] in " A"
            and line[21] == chain
        ):
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if not xyz:
        raise ValueError(f"{path}: no C-alpha atoms for chain {chain!r}, model {want}")
    return np.asarray(xyz)


def chains(path) -> list[str]:
    """Chain identifiers that carry C-alpha ATOM records, in file order."""
    seen: list[str] = []
    for line in Path(path).read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[21] not in seen:
            seen.append(line[21])
    return seen


def n_models(path) -> int:
    text = Path(path).read_text(encoding="ascii", errors="replace")
    return max(1, sum(l.startswith("MODEL ") for l in text.splitlines()))


def split_contiguous(x: np.ndarray, lo: float = 1.0, hi: float = 5.0) -> list[np.ndarray]:
    """Split where a consecutive C-alpha distance lies outside [lo, hi] angstrom."""
    d = np.linalg.norm(np.diff(x, axis=0), axis=1)
    return np.split(x, np.flatnonzero((d > hi) | (d < lo)) + 1)


def longest_segment(x: np.ndarray) -> np.ndarray:
    """Longest contiguous segment; the first one wins a tie."""
    return max(split_contiguous(np.asarray(x, dtype=float)), key=len)
