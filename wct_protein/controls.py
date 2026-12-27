"""Control analyses: how much of a reported spectral number is specific to a protein?

``gap0`` is sqrt(lambda_0) and ``k1`` is 2 pi / ln(gap1 / gap0).
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

from . import EQUAL_FRAME_WEIGHTS, backbone, knots


def stat(x, weights=EQUAL_FRAME_WEIGHTS):
    s = backbone.spectrum(x, weights)
    return float(s.gaps[0]), s.k1


def describe(pairs):
    a = np.asarray(pairs, dtype=float)
    out = {"n": len(a)}
    for name, col in zip(("gap0", "k1"), a.T):
        lo, med, hi = np.percentile(col, [2.5, 50, 97.5])
        out[name] = {
            "median": med, "p2.5": lo, "p97.5": hi, "min": col.min(), "max": col.max(),
            "coefficient_of_variation": col.std(ddof=1) / col.mean(),
        }
    return out


def _potential(x, weights=EQUAL_FRAME_WEIGHTS):
    kappa, tau, h = backbone.curvature_torsion(x)
    return weights[0] * kappa**2 + weights[1] * tau**2, h


def invariance(x, seed=0):
    """Largest relative change of the two gaps under exact symmetries of the operator."""
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    ref = backbone.spectrum(x).gaps
    d = lambda y, f=1.0: float(np.max(np.abs(f * backbone.spectrum(y).gaps / ref - 1)))
    return {
        "translation_roundoff": d(x + rng.normal(size=3) * 100),
        "rotation_roundoff": d(x @ q.T),
        "mirror_image_roundoff": d(x * [1, 1, -1]),
        "chain_reversal_roundoff": d(x[::-1]),
        "dilation_0.1x_roundoff": d(0.1 * x, 0.1),
        "dilation_10x_roundoff": d(10 * x, 10.0),
    }


def potential_bounds(x):
    """min V <= lambda_0 <= mean V, quoted as square roots."""
    v, h = _potential(x)
    return {
        "sqrt_min_potential": np.sqrt(v.min()),
        "gap0": np.sqrt(backbone.eigen(v, h)[0]),
        "sqrt_mean_potential": np.sqrt(v.mean()),
    }


def noise(x, sigma, trials, seed):
    """Independent Gaussian displacement of every coordinate, sigma in angstrom."""
    rng = np.random.default_rng(seed)
    return describe([stat(x + rng.normal(0, sigma, x.shape)) for _ in range(trials)])


def permutation_null(x, trials, seed):
    """Site potentials shuffled along the chain: same values, sequence order destroyed.

    Two-sided p-values use the (1 + count) / (1 + trials) convention. Exploratory:
    two statistics on five structures were examined, without prior registration.
    """
    v, h = _potential(x)
    observed = stat(x)
    rng = np.random.default_rng(seed)
    null = []
    for _ in range(trials):
        g = np.sqrt(backbone.eigen(rng.permutation(v), h))
        null.append((g[0], backbone.winding_frequency(*g)))
    null = np.array(null)
    out = {"trials": trials}
    for j, name in enumerate(("gap0", "k1")):
        low = (1 + np.sum(null[:, j] <= observed[j])) / (1 + trials)
        high = (1 + np.sum(null[:, j] >= observed[j])) / (1 + trials)
        out[name] = {
            "observed": observed[j],
            "null_median": np.median(null[:, j]),
            "null_p2.5": np.percentile(null[:, j], 2.5),
            "null_p97.5": np.percentile(null[:, j], 97.5),
            "p_two_sided": min(1.0, 2 * min(low, high)),
        }
    return out


def trim(x, counts):
    """Remove the same number of residues from both termini."""
    return {str(c): dict(zip(("gap0", "k1"), stat(x[c : len(x) - c]))) for c in counts}


def spline_refinement(x, levels=(4, 8, 16, 32)):
    """Same continuous operator on a cubic spline through the C-alpha atoms.

    Curvature and torsion are analytic derivatives of the chord-length spline. The
    sequence shows whether the coarse one-site-per-residue value approximates a
    continuum value of this interpolant.
    """
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
    sp = CubicSpline(s, x)
    out = {}
    for m in levels:
        n = m * (len(x) - 1)
        edges = np.linspace(0, s[-1], n + 1)
        u = 0.5 * (edges[1:] + edges[:-1])
        d1, d2, d3 = (sp(u, k) for k in (1, 2, 3))
        c = np.cross(d1, d2)
        speed, cn = np.linalg.norm(d1, axis=1), np.linalg.norm(c, axis=1)
        v = 2 / 3 * ((cn / speed**3) ** 2 + ((c * d3).sum(axis=1) / cn**2) ** 2)
        h = speed * (edges[1] - edges[0])  # finite volumes in arclength
        g = 2 / (h[1:] + h[:-1])
        diag = (np.r_[0, g] + np.r_[g, 0]) / h + v
        off = -g / np.sqrt(h[1:] * h[:-1])
        gaps = np.sqrt(eigh_tridiagonal(diag, off, select="i", select_range=(0, 1), eigvals_only=True))
        out[str(m)] = {"gap0": gaps[0], "k1": backbone.winding_frequency(*gaps)}
    return out


def localisation(x):
    """Where the two lowest modes live. Participation is 1/sum(R^4) in residues."""
    v, h = _potential(x)
    _, u = backbone.eigen(v, h, 2, vectors=True)
    return {
        "n_ca": len(x),
        "participation_residues": 1 / (u**4).sum(axis=0),
        "peak_ca_index_1based": np.abs(u).argmax(axis=0) + 2,
    }


def attractive_ground(x):
    """lambda_0 for the conventional thin-guide geometric potential -kappa^2/4."""
    kappa, _, h = backbone.curvature_torsion(x)
    return float(backbone.eigen(-(kappa**2) / 4, h, 1)[0])


def flip_torsion_signs(x, flips):
    """Rebuild the chain with the dihedral on edge i+1 negated wherever flips[i] is true.

    Edge lengths, bond angles and dihedral magnitudes are kept, so kappa, tau, h and
    hence the whole operator are unchanged, while the fold is not.
    """
    x = np.asarray(x, dtype=float)
    e = np.diff(x, axis=0)
    w = np.linalg.norm(e, axis=1)
    out = [x[0], x[1], x[2]]
    unit = lambda v: v / np.linalg.norm(v)
    for i in range(len(x) - 3):
        axis = unit(e[i + 1])
        n1, n2 = np.cross(e[i], e[i + 1]), np.cross(e[i + 1], e[i + 2])
        phi = np.arctan2(np.cross(n1, n2) @ axis, n1 @ n2) * (-1 if flips[i] else 1)
        bend = np.arctan2(np.linalg.norm(n2), e[i + 1] @ e[i + 2])
        a, b, c = out[-3:]
        t = unit(c - b)
        binormal = unit(np.cross(b - a, c - b))
        normal = np.cross(binormal, t)
        side = np.cos(phi) * normal + np.sin(phi) * np.cross(t, normal)
        out.append(c + w[i + 2] * (np.cos(bend) * t + np.sin(bend) * side))
    return np.array(out)


def isospectral_folds(x, clash=3.5):
    """Same spectrum, different fold: negate one dihedral at a time.

    Keeps only folds whose closest C-alpha pair (three or more residues apart) stays
    beyond ``clash`` angstrom. Differences between folds are RMS differences of the
    distance matrices, which need no superposition.
    """
    ref = backbone.spectrum(x).gaps
    off = np.triu_indices(len(x), 3)
    dm = lambda y: np.linalg.norm(y[:, None] - y[None], axis=2)[off]
    d0, err, kept, types = dm(x), [], [], {}
    for i in range(len(x) - 3):
        y = flip_torsion_signs(x, np.arange(len(x) - 3) == i)
        err.append(np.max(np.abs(backbone.spectrum(y).gaps / ref - 1)))
        d = dm(y)
        if d.min() > clash:
            kept.append(float(np.sqrt(np.mean((d - d0) ** 2))))
            k = next(iter(knots.closure_distribution(y, 8, seed=0)))
            types[k] = types.get(k, 0) + 1
    return {
        "single_flips": len(err),
        "max_relative_gap_change_roundoff": max(err),
        "clash_free_folds": len(kept),
        "distance_rmsd_median_angstrom": float(np.median(kept)),
        "distance_rmsd_max_angstrom": max(kept),
        "original_modal_type": next(iter(knots.closure_distribution(x, 8, seed=0))),
        "clash_free_modal_types": dict(sorted(types.items(), key=lambda kv: (-kv[1], kv[0]))),
    }


def exact_rank_test(a, b):
    """Exact two-sided permutation test on the difference of mean ranks."""
    pooled = np.r_[a, b]
    ranks = pooled.argsort().argsort() + 1.0
    centre = ranks.mean()
    obs = abs(ranks[: len(a)].mean() - centre)
    all_ = [abs(ranks[list(c)].mean() - centre) for c in combinations(range(len(pooled)), len(a))]
    return {
        "n_knotted": len(a), "n_unknotted": len(b),
        "median_knotted": np.median(a), "median_unknotted": np.median(b),
        "p_two_sided_exact": float(np.mean(np.array(all_) >= obs - 1e-12)),
        "status": "retrospective, exploratory",
    }
