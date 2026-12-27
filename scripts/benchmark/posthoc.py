#!/usr/bin/env python3
"""Checks chosen AFTER the test split was opened. None can count as confirmation.

    python scripts/benchmark/posthoc.py

Writes results/benchmark/test_posthoc.json.
"""
import json

import numpy as np
from scipy import stats

import analyse as A
from wct_protein import backbone, predictive as P

ANGLES = np.arange(0, 91, 7.5)  # weight direction: 0 = curvature only, 45 = equal, 90 = torsion only


def coarse_ss(x):
    """Helix and strand indicators from C-alpha i to i+2 and i+3 distances, smoothed over 3 sites."""
    n = len(x)
    d3 = np.r_[np.linalg.norm(x[3:] - x[:-3], axis=1), np.nan]  # window starting at site-1
    hel = np.nan_to_num((d3 > 4.5) & (d3 < 6.0)).astype(float)
    ext = np.nan_to_num(d3 > 8.5).astype(float)
    sm = lambda v: np.convolve(v, np.ones(3) / 3, "same")
    return np.column_stack([sm(hel), sm(ext)])[: n - 2]


def one(a):
    i, (pid, x, b, s) = a
    y, w = b[1:-1], P.wct(x)
    k, t, h = backbone.curvature_torsion(x)
    v = 2 / 3 * (k**2 + t**2)
    rng = np.random.default_rng([99, i])
    out = {"operator_minus_potential": A.rho(w, y) - A.rho(-v, y)}
    out["wct_given_secondary_structure"] = A.partial(A.z(y), A.z(w), coarse_ss(x))
    for m in (4, 8):
        q = A.spline_wct(x, m)
        out[f"wct_c_alpha_minus_spline_{m}"] = A.rho(w, y) - A.rho(q, y)
        out[f"spline_{m}_minus_free_chain"] = A.rho(q, y) - A.rho(P.free_chain(x), y)
    out["_sweep"] = [A.rho(P.wct(x, (4 / 3 * np.cos(np.radians(g)) ** 2, 4 / 3 * np.sin(np.radians(g)) ** 2)), y)
                     for g in ANGLES]
    out["_shift"] = [A.rho(w, np.roll(y, rng.integers(5, len(y) - 5))) for _ in range(400)]
    return out


def local_window(x, r=5):
    """Everything H can see within r residues: kappa, |tau| and the distances to the two ends."""
    k, t, h = backbone.curvature_torsion(x)
    pad = lambda v: np.pad(v, r, mode="edge")
    n = len(k)
    cols = [pad(v)[r + j: r + j + n] for v in (k, np.abs(t)) for j in range(-r, r + 1)]
    return np.column_stack(cols + [np.arange(n), np.arange(n)[::-1]])


def learned_ceiling(test):
    """Boosted trees trained on the development split, given only the inputs of H."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    dev = A.load("development")
    out = {}
    for name, f in (("inputs_of_h", local_window),
                    ("inputs_of_h_and_contact_number", lambda x: np.column_stack([local_window(x), P.contact_number(x)])),
                    ("contact_number_and_ends", lambda x: np.column_stack([P.contact_number(x), local_window(x)[:, -2:]]))):
        m = HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, min_samples_leaf=50, random_state=0)
        m.fit(np.vstack([f(r[1]) for r in dev]), np.concatenate([A.z(r[2][1:-1]) for r in dev]))
        out[name] = np.array([A.rho(m.predict(f(r[1])), r[2][1:-1]) for r in test])
    gnm = np.array([A.rho(P.gnm(r[1]), r[2][1:-1]) for r in test])
    res = {k: A.one_sample(v, "two-sided") for k, v in out.items()}
    res["gnm_minus_inputs_of_h"] = A.one_sample(gnm - out["inputs_of_h"], "two-sided")
    return res


if __name__ == "__main__":
    recs = A.load("test")
    rows = A.pmap(one, list(enumerate(recs)))
    res = {"status": "exploratory, chosen after the test split was opened"}
    res |= {k: A.one_sample([r[k] for r in rows], "two-sided") for k in rows[0] if k[0] != "_"}
    res["learned_from_development"] = learned_ceiling(recs)
    sw = np.array([r["_sweep"] for r in rows])
    rng = np.random.default_rng(A.SEED)
    best = [ANGLES[sw[rng.integers(0, len(sw), len(sw))].mean(0).argmax()] for _ in range(2000)]
    res["weight_direction_sweep"] = {"angle_degrees": ANGLES, "mean_spearman": sw.mean(0),
                                     "best_angle": ANGLES[sw.mean(0).argmax()], "best_angle_ci95": np.percentile(best, [2.5, 97.5]),
                                     "best_minus_equal": sw.mean(0).max() - sw.mean(0)[list(ANGLES).index(45)]}
    m = np.array([r["_shift"] for r in rows]).mean(0)
    res["shift_null_second_seed"] = {"draws": len(m), "mean": m.mean(), "sd": m.std(ddof=1), "most_negative": m.min(), "largest": m.max()}
    # Test entries whose files had been fetched earlier through the melting-temperature matching.
    early = set(json.loads((A.DATA / "early_downloads.json").read_text())["test_entries"])
    pr = json.loads((A.OUT / "test_primary.json").read_text())["per_protein"]
    keep = [v for i, v in pr.items() if i not in early]
    res["excluding_early_downloads"] = {"removed": len(pr) - len(keep), "H1": A.one_sample([v["wct"] for v in keep])}
    for c in A.GENERIC + A.CONVENTIONAL:
        res["excluding_early_downloads"][f"wct_minus_{c}"] = A.one_sample([v["wct"] - v[c] for v in keep])
    za = stats.norm.isf(0.05) + stats.norm.isf(0.2)
    prim = json.loads((A.OUT / "test_primary.json").read_text())
    sd = {"H1": prim["H1_signal"]} | {f"wct_minus_{c}": prim[h]["against"][c] for h, g in (("H2_specific_to_wct", A.GENERIC), ("H3_beats_conventional", A.CONVENTIONAL)) for c in g}
    res["detectable_difference_80_percent_power"] = {k: za * v["sd"] / v["n"] ** 0.5 for k, v in sd.items()}
    (A.OUT / "test_posthoc.json").write_text(json.dumps(A.clean(res), indent=1) + "\n")
