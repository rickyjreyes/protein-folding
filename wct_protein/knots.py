"""Knot identification for closed polygons by exact Alexander-polynomial values.

The Alexander polynomial is a genuine isotopy invariant (writhe is not). It is
evaluated in exact integer arithmetic at t = -1 and t = 2. The polynomial is defined
only up to units +-t^k, so the odd part of |A(2)| is used. The pair separates every
prime knot with at most six crossings listed in ``TABLE``; it is not a complete
invariant, so a match means "consistent with", and unknown pairs are returned raw.
"""
from __future__ import annotations

from collections import Counter

import numpy as np

TABLE = {
    (1, 1): "0_1",
    (3, 3): "3_1",
    (5, 1): "4_1",
    (5, 11): "5_1",
    (7, 1): "5_2",
    (9, 0): "6_1",
    (11, 5): "6_2",
    (13, 7): "6_3",
}


def _pierces(tri, p, q):
    """Whether any segment p[i]q[i] meets the closed triangle ``tri``."""
    a, e1, e2 = tri[0], tri[1] - tri[0], tri[2] - tri[0]
    d = q - p
    h = np.cross(d, e2)
    det = h @ e1
    scale = np.linalg.norm(e1) * np.linalg.norm(e2) * np.linalg.norm(d, axis=1) + 1e-300
    flat = np.abs(det) < 1e-12 * scale
    det = np.where(flat, 1.0, det)
    s = p - a
    u = np.einsum("ij,ij->i", s, h) / det
    r = np.cross(s, e1)
    v = np.einsum("ij,ij->i", d, r) / det
    t = (r @ e2) / det
    e = 1e-9
    return bool(np.any(~flat & (u >= -e) & (v >= -e) & (u + v <= 1 + e) & (t >= -e) & (t <= 1 + e)))


def simplify(x) -> np.ndarray:
    """KMT reduction: delete vertices whose triangle no other edge pierces (isotopy)."""
    pts = [np.asarray(p, dtype=float) for p in x]
    changed = True
    while changed and len(pts) > 3:
        changed, i = False, 0
        while i < len(pts) and len(pts) > 3:
            n = len(pts)
            arr = np.array(pts)
            others = [(j % n) for j in range(i + 2, i + n - 2)]
            p, q = arr[others], arr[[(j + 1) % n for j in others]]
            tri = arr[[(i - 1) % n, i, (i + 1) % n]]
            if len(p) == 0 or not _pierces(tri, p, q):
                del pts[i]
                changed = True
            else:
                i += 1
    return np.array(pts)


def _det(m):
    """Exact integer determinant (Bareiss)."""
    m = [row[:] for row in m]
    n, sign, prev = len(m), 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            s = next((i for i in range(k + 1, n) if m[i][k]), None)
            if s is None:
                return 0
            m[k], m[s], sign = m[s], m[k], -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[-1][-1] if n else 1


def alexander_pair(x, seed: int = 0) -> tuple[int, int]:
    """(|A(-1)|, odd part of |A(2)|) of the closed polygon with vertices x."""
    x = simplify(x)
    n = len(x)
    if n < 6:  # fewer than six edges cannot be knotted
        return (1, 1)
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    x = x @ q  # generic projection direction
    nxt = np.roll(x, -1, axis=0)
    crossings = []
    for i in range(n):
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            r, s, d = nxt[i] - x[i], nxt[j] - x[j], x[j] - x[i]
            den = r[0] * s[1] - r[1] * s[0]
            if den == 0:
                continue
            a = (d[0] * s[1] - d[1] * s[0]) / den
            b = (d[0] * r[1] - d[1] * r[0]) / den
            if 0 < a < 1 and 0 < b < 1:
                over_i = x[i, 2] + a * r[2] > x[j, 2] + b * s[2]
                under, over = ((j, b), (i, a)) if over_i else ((i, a), (j, b))
                sign = np.sign(den) if over_i else -np.sign(den)
                crossings.append((under, over, int(sign)))
    m = len(crossings)
    if m < 3:
        return (1, 1)
    crossings.sort(key=lambda c: c[0])
    unders = [c[0] for c in crossings]
    arc = lambda pos: sum(u < pos for u in unders) % m
    values = []
    for t in (-1, 2):
        mat = [[0] * m for _ in range(m)]
        for row, (_, over, sign) in enumerate(crossings):
            into, out = row, (row + 1) % m
            if sign < 0:
                into, out = out, into
            mat[row][arc(over)] += 1 - t
            mat[row][into] += t
            mat[row][out] -= 1
        values.append(abs(_det([r[:-1] for r in mat[:-1]])))
    odd = values[1]
    while odd and odd % 2 == 0:
        odd //= 2
    return (values[0], odd)


def identify(x, seed: int = 0) -> str:
    pair = alexander_pair(x, seed)
    return TABLE.get(pair, f"unknown{pair}")


def closure_distribution(x, trials: int = 50, seed: int = 0) -> dict[str, float]:
    """Knot-type frequencies of an open chain under random closure at infinity.

    Both termini are extended to random points on a sphere of 50 radii and joined
    there. Open chains have no intrinsic knot type; the distribution shows how far
    the label depends on closure.
    """
    x = np.asarray(x, dtype=float)
    x = x - x.mean(axis=0)
    radius = 50 * np.linalg.norm(x, axis=1).max()
    rng = np.random.default_rng(seed)
    out = Counter()
    for i in range(trials):
        d = rng.normal(size=(2, 3))
        d *= radius / np.linalg.norm(d, axis=1)[:, None]
        mid = d.sum(axis=0)
        mid *= radius / np.linalg.norm(mid)  # keeps the closing arc away from the chain
        out[identify(np.vstack([x, d[1], mid, d[0]]), seed=i)] += 1
    return {k: v / trials for k, v in sorted(out.items(), key=lambda kv: (-kv[1], kv[0]))}
