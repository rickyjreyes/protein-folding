"""Periodic smooth-curve operator (manuscript Section 10.1, Appendix C)."""
from __future__ import annotations

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from . import EQUAL_FRAME_WEIGHTS


def _nodes(n):
    return 2 * np.pi * np.arange(n) / n


def ellipse(b, n):
    t = _nodes(n)
    return np.c_[np.cos(t), b * np.sin(t), 0 * t]


def torus_knot(p, q, n):
    t = _nodes(n)
    r = 2 + 0.5 * np.cos(q * t)
    return np.c_[r * np.cos(p * t), r * np.sin(p * t), 0.5 * np.sin(q * t)]


def solve_closed_curve(x, size=1.0, cutoff=7, weights=EQUAL_FRAME_WEIGHTS, k=3):
    """Lowest k gaps of a trigonometric closed curve rescaled to perimeter 2*pi*size.

    ``cutoff`` is the exact Fourier bandwidth of the coordinates; modes above it are
    round-off and are zeroed. Returns (gaps, ground-state residual norm).
    """
    n = len(x)
    f = np.fft.fft(x, axis=0)
    m = np.fft.fftfreq(n, 1 / n)[:, None]
    f[np.abs(m[:, 0]) > cutoff] = 0
    v, b, c = (np.fft.ifft(f * (1j * m) ** j, axis=0).real for j in (1, 2, 3))
    speed = np.linalg.norm(v, axis=1)
    w = np.cross(v, b)
    cross = np.linalg.norm(w, axis=1)
    h = speed * 2 * np.pi / n
    scale = 2 * np.pi * size / h.sum()
    h *= scale
    kappa = cross / speed**3 / scale
    tau = (w * c).sum(axis=1) / cross**2 / scale
    pot = weights[0] * kappa**2 + weights[1] * tau**2
    g = 2 / (h + np.roll(h, -1))
    a = diags([g + np.roll(g, 1) + pot * h, -g[:-1], -g[:-1]], [0, 1, -1], format="lil")
    a[0, -1] = a[-1, 0] = -g[-1]
    d = diags(h**-0.5)
    op = d @ a.tocsr() @ d
    vals, u = eigsh(
        op, k=k, sigma=0, tol=1e-12, v0=np.random.default_rng(42).normal(size=n)
    )
    order = vals.argsort()
    vals, u = vals[order], u[:, order]
    return np.sqrt(vals), float(np.linalg.norm(op @ u[:, 0] - vals[0] * u[:, 0]))
