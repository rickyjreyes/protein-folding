"""Discrete curvature-torsion operator on an open C-alpha chain.

Discretisation of manuscript Section 10.2 and Appendix C. Sites are the interior
C-alpha atoms (n - 2 of them for n atoms); see docs/MATHEMATICS.md.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh_tridiagonal

from . import EQUAL_FRAME_WEIGHTS


def curvature_torsion(x: np.ndarray):
    """Return (kappa, tau, h): site curvature, torsion magnitude, mean edge length."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or len(x) < 4:
        raise ValueError("need an (n, 3) array with n >= 4")
    e = np.diff(x, axis=0)
    w = np.linalg.norm(e, axis=1)
    if np.any(w == 0):
        raise ValueError("coincident consecutive points")
    t = e / w[:, None]
    c = np.cross(t[:-1], t[1:])
    cn = np.linalg.norm(c, axis=1)
    b = c / np.maximum(cn, 1e-12)[:, None]
    kappa = np.arctan2(cn, np.sum(t[:-1] * t[1:], axis=1)) / ((w[1:] + w[:-1]) / 2)
    v = (
        np.arctan2(
            np.linalg.norm(np.cross(b[:-1], b[1:]), axis=1),
            np.sum(b[:-1] * b[1:], axis=1),
        )
        / w[1:-1]
    )
    tau = np.r_[v[0], (v[:-1] + v[1:]) / 2, v[-1]]
    return kappa, tau, float(w.mean())


def tridiagonal(potential: np.ndarray, h: float):
    """Diagonal and off-diagonal of -d2/ds2 + V with Neumann ends, uniform spacing h."""
    d = np.asarray(potential, dtype=float) + 2 / h**2
    d[[0, -1]] -= 1 / h**2
    return d, np.full(len(d) - 1, -1 / h**2)


def eigen(potential, h, k: int = 2, vectors: bool = False):
    d, o = tridiagonal(potential, h)
    out = eigh_tridiagonal(
        d, o, select="i", select_range=(0, k - 1), eigvals_only=not vectors
    )
    return out


def winding_frequency(gap1: float, gap2: float, n: int = 1) -> float:
    """k_n = 2 pi n / |ln(gap2 / gap1)| for two positive mode gaps sqrt(lambda)."""
    return float(2 * np.pi * n / abs(np.log(gap2 / gap1)))


@dataclass(frozen=True)
class Spectrum:
    n_sites: int
    gaps: np.ndarray  # sqrt(lambda_j), inverse length units of the input
    tau_rms: float
    k1: float


def spectrum(x, weights=EQUAL_FRAME_WEIGHTS, k: int = 2) -> Spectrum:
    """Lowest mode gaps of an already selected contiguous C-alpha segment."""
    kappa, tau, h = curvature_torsion(x)
    gaps = np.sqrt(eigen(weights[0] * kappa**2 + weights[1] * tau**2, h, k))
    return Spectrum(len(x), gaps, float(np.sqrt(np.mean(tau**2))), winding_frequency(*gaps[:2]))


def spectrum_dense(x, weights=EQUAL_FRAME_WEIGHTS, k: int = 2) -> np.ndarray:
    """Independent route to the same gaps, for cross-validation.

    Curvature from the law of cosines on site triangles, torsion from the signed
    four-point dihedral, and a dense eigensolve of G^T G + diag(V), where G is the
    edge-difference matrix. Shares no numerical step with :func:`spectrum`.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    dist = lambda i, j: float(np.sqrt(((x[i] - x[j]) ** 2).sum()))
    w = [dist(i, i + 1) for i in range(n - 1)]
    kappa = []
    for i in range(1, n - 1):
        a, b, c = w[i - 1], w[i], dist(i - 1, i + 1)
        interior = np.arccos(np.clip((a * a + b * b - c * c) / (2 * a * b), -1, 1))
        kappa.append((np.pi - interior) / (0.5 * (a + b)))
    v = []
    for i in range(n - 3):
        b1, b2, b3 = x[i + 1] - x[i], x[i + 2] - x[i + 1], x[i + 3] - x[i + 2]
        n2 = np.cross(b2, b3)
        y = np.sqrt(b2 @ b2) * (b1 @ n2)
        v.append(abs(np.arctan2(y, np.cross(b1, b2) @ n2)) / w[i + 1])
    tau = [v[0]] + [0.5 * (p + q) for p, q in zip(v, v[1:])] + [v[-1]]
    m, h = n - 2, sum(w) / len(w)
    g = (np.eye(m - 1, m, 1) - np.eye(m - 1, m)) / h
    pot = weights[0] * np.square(kappa) + weights[1] * np.square(tau)
    return np.sqrt(np.linalg.eigvalsh(g.T @ g + np.diag(pot))[:k])
