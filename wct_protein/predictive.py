"""Per-residue mobility predictors for the B-factor benchmark.

Every function takes C-alpha coordinates (n, 3) and returns a profile on the n - 2
interior sites. Larger means more mobile. No function reads a B-factor.
Derivations: PROTEIN_PHYSICAL_OBSERVABLE_REPORT.md.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.spatial.distance import cdist

from . import EQUAL_FRAME_WEIGHTS, backbone


def green_diagonal(potential, h, boundary="neumann"):
    """Diagonal of (-d2/ds2 + V)^-1, the equal-site thermal variance of the field."""
    d, o = backbone.tridiagonal(potential, h)
    if boundary == "dirichlet":
        d = d.copy()
        d[[0, -1]] += 1 / h**2
    lam, u = eigh_tridiagonal(d, o)
    if lam[0] <= 0:
        raise ValueError("operator is not positive")
    return (u**2 / lam).sum(axis=1)


def wct(x, weights=EQUAL_FRAME_WEIGHTS, boundary="neumann"):
    """Thermal variance under H = -d2/ds2 + w_k kappa^2 + w_t tau^2. No fitted parameter."""
    k, t, h = backbone.curvature_torsion(x)
    return green_diagonal(weights[0] * k**2 + weights[1] * t**2, h, boundary)


def wct_from_potential(v, h):
    return green_diagonal(v, h)


def attractive(x):
    """Conventional -kappa^2/4 guide potential, shifted to the lambda_0 of the WCT operator."""
    k, t, h = backbone.curvature_torsion(x)
    w = -(k**2) / 4
    target = backbone.eigen(2 / 3 * (k**2 + t**2), h, 1)[0]
    return green_diagonal(w - backbone.eigen(w, h, 1)[0] + target, h)


def free_chain(x):
    """Unconstrained displacement field (Rouse chain): the full-frame limit. Shape-blind."""
    n = len(x)
    lap = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    lap[0, 0] = lap[-1, -1] = 1
    return np.diag(np.linalg.pinv(lap))[1:-1]


def local_straightness(x):
    """Distance between C-alpha i-1 and i+1: chain extension, with no operator at all."""
    return np.linalg.norm(x[2:] - x[:-2], axis=1)


def kirchhoff(x, cutoff=7.3):
    a = (cdist(x, x) <= cutoff).astype(float)
    np.fill_diagonal(a, 0)
    return np.diag(a.sum(1)) - a


def gnm(x, cutoff=7.3):
    """Gaussian network model (Bahar, Atilgan and Erman 1997)."""
    return np.diag(np.linalg.pinv(kirchhoff(x, cutoff), hermitian=True))[1:-1]


def anm(x, cutoff=15.0):
    """Anisotropic network model: trace of each 3 x 3 block of the pseudo-inverse Hessian."""
    n = len(x)
    d = x[:, None] - x[None]
    r2 = (d**2).sum(-1)
    np.fill_diagonal(r2, np.inf)
    g = np.where(r2 <= cutoff**2, 1 / r2, 0.0)
    b = -g[..., None, None] * d[..., :, None] * d[..., None, :]
    b[np.arange(n), np.arange(n)] = -b.sum(axis=1)
    hess = b.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    return np.diag(np.linalg.pinv(hess, rcond=1e-8, hermitian=True)).reshape(n, 3).sum(1)[1:-1]


def contact_number(x, cutoff=10.0):
    return -((cdist(x, x) <= cutoff).sum(1) - 1.0)[1:-1]


def centroid_distance(x):
    return ((x - x.mean(0)) ** 2).sum(1)[1:-1]


def wct_plus_contacts(x, c, cutoff=7.3):
    """Contact network with an added on-site WCT stiffness c h^2 V (nonlocal extension)."""
    k, t, h = backbone.curvature_torsion(x)
    v = 2 / 3 * (k**2 + t**2) * h**2
    m = kirchhoff(x, cutoff)
    m[np.arange(1, len(x) - 1), np.arange(1, len(x) - 1)] += c * v
    return np.diag(np.linalg.pinv(m, hermitian=True))[1:-1]


PREDICTORS = {
    "wct": wct,
    "kappa_only": lambda x: wct(x, (1.0, 0.0)),
    "tau_only": lambda x: wct(x, (0.0, 1.0)),
    "normal_frame": lambda x: wct(x, (1.0, 1.0)),
    "attractive_shifted": attractive,
    "free_chain": free_chain,
    "local_straightness": local_straightness,
    "contact_number": contact_number,
    "centroid_distance": centroid_distance,
    "gnm": gnm,
    "anm": anm,
}
