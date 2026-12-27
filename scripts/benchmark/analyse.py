#!/usr/bin/env python3
"""Registered analysis of the protein benchmark (offline, reads data/benchmark/).

    python scripts/benchmark/analyse.py development|test [stage ...]

Stages: primary secondary robustness folds fold_groups replicates stability summary.
Each writes results/benchmark/<split>_<stage>.json. Endpoints, order and thresholds are fixed
in PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md. Do not edit after the test split is opened.
"""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from wct_protein import backbone, controls, predictive as P  # noqa: E402

DATA, OUT = ROOT / "data/benchmark", ROOT / "results/benchmark"
SEED, WORKERS = 20261227, 4
GENERIC = ("free_chain", "attractive_shifted", "tau_only")       # H2 comparators
CONVENTIONAL = ("gnm", "anm", "contact_number")                  # H3 comparators
HYBRID_C = 0.003


def rho(a, b):
    return float(stats.spearmanr(a, b)[0])


def load(split):
    d = np.load(DATA / f"{split}.npz")
    o = np.r_[0, np.cumsum(d["n"])]
    return [(str(i), d["xyz"][a:b].astype(float), d["b"][a:b].astype(float), str(s))
            for i, a, b, s in zip(d["ids"], o, o[1:], d["seq"])]


def pmap(f, items):
    with ProcessPoolExecutor(WORKERS) as ex:
        return list(ex.map(f, items, chunksize=4))


def one_sample(v, sided="greater", boot=10000):
    """Mean, bootstrap interval, t-test p, sign-flip p and Gaussian-equivalent sigma."""
    v = np.asarray(v, float)
    rng = np.random.default_rng(SEED)
    n, m, sd = len(v), v.mean(), v.std(ddof=1)
    p = float(stats.ttest_1samp(v, 0, alternative=sided).pvalue)
    means = np.array([v[rng.integers(0, n, n)].mean() for _ in range(boot)])
    flips = np.array([(v * rng.choice([-1, 1], n)).mean() for _ in range(boot)])
    ref, got = (flips, m) if sided == "greater" else (np.abs(flips), abs(m))
    sigma = float(stats.norm.isf(p if sided == "greater" else p / 2))
    return {"n": n, "mean": m, "sd": sd, "cohens_d": m / sd, "ci95": np.percentile(means, [2.5, 97.5]).tolist(),
            "p_local": p, "sigma_local": sigma, "p_sign_flip": (1 + int((ref >= got).sum())) / (1 + boot),
            "sided": sided, "fraction_positive": float((v > 0).mean())}


def profiles(rec):
    pid, x, b, s = rec
    return {k: f(x) for k, f in P.PREDICTORS.items()} | {"hybrid": P.wct_plus_contacts(x, HYBRID_C)}


def scores(rec):
    b = rec[2][1:-1]
    return {k: rho(v, b) for k, v in profiles(rec).items()}


def primary(split):
    recs = load(split)
    rows = pmap(scores, recs)
    s = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    w = s["wct"]
    h2 = {c: one_sample(w - s[c]) for c in GENERIC}
    h3 = {c: one_sample(w - s[c]) for c in CONVENTIONAL}
    worst = lambda h: max(h, key=lambda c: h[c]["p_local"])
    return {"n_families": len(recs),
            "mean_spearman": {k: one_sample(v, "two-sided") for k, v in s.items()},
            "H1_signal": one_sample(w),
            "H2_specific_to_wct": {"deciding_comparator": worst(h2), "p_local": h2[worst(h2)]["p_local"], "against": h2},
            "H3_beats_conventional": {"deciding_comparator": worst(h3), "p_local": h3[worst(h3)]["p_local"], "against": h3},
            "per_protein": {r[0]: {k: round(v, 5) for k, v in q.items()} for r, q in zip(recs, rows)}}


# ---------------------------------------------------------------- secondary
def z(v):
    r = stats.rankdata(v)
    return (r - r.mean()) / r.std()


def features(rec):
    pid, x, b, s = rec
    p = profiles(rec)
    k, t, h = backbone.curvature_torsion(x)
    n = len(x)
    base = [p[c] for c in ("gnm", "anm", "contact_number", "centroid_distance", "free_chain", "local_straightness")]
    base += [k**2, t**2]
    aa = np.array([[c == a for a in "ACDEFGHIKLMNPQRSTVWY"] for c in s[1:-1]], float)
    f = np.column_stack([z(v) for v in base] + [aa - aa.mean(0)])
    return f, z(p["wct"]), z(p["attractive_shifted"]), z(b[1:-1])


def partial(y, x, c):
    c = np.column_stack([np.ones(len(y)), c])
    r = lambda v: v - c @ np.linalg.lstsq(c, v, rcond=None)[0]
    return float(np.corrcoef(r(y), r(x))[0, 1])


def secondary(split):
    dev, ev = pmap(features, load("development")), pmap(features, load(split))
    cons = lambda f: f[:, :6]  # conventional and generic non-spectral predictors
    s1 = np.array([partial(y, w, cons(f)) for f, w, a, y in ev])
    s1b = np.array([partial(y, a, cons(f)) for f, w, a, y in ev])

    def ridge(extra):
        X = np.vstack([np.column_stack([f] + ([w] if extra else [])) for f, w, a, y in dev])
        Y = np.concatenate([y for *_, y in dev])
        wt = np.concatenate([np.full(len(y), 1 / len(y)) for *_, y in dev])  # equal weight per protein
        A = (X * wt[:, None]).T @ X + 1e-3 * np.eye(X.shape[1])
        return np.linalg.solve(A, (X * wt[:, None]).T @ Y)

    b0, b1 = ridge(False), ridge(True)
    r0 = np.array([rho(f @ b0, y) for f, w, a, y in ev])
    r1 = np.array([rho(np.column_stack([f, w]) @ b1, y) for f, w, a, y in ev])
    pr = json.loads((OUT / f"{split}_primary.json").read_text())["per_protein"]
    hyb = np.array([v["hybrid"] - v["gnm"] for v in pr.values()])
    return {"S1_partial_correlation_given_conventional": one_sample(s1, "two-sided"),
            "S1_same_test_for_attractive_potential": one_sample(s1b, "two-sided"),
            "S1_wct_minus_attractive": one_sample(s1 - s1b, "two-sided"),
            "S2_contact_network_plus_wct_minus_gnm": one_sample(hyb, "two-sided") | {"c": HYBRID_C},
            "S3_learned_model": {"without_wct": one_sample(r0, "two-sided"), "with_wct": one_sample(r1, "two-sided"),
                                 "gain": one_sample(r1 - r0), "wct_coefficient": float(b1[-1])}}


# ---------------------------------------------------------------- robustness
def spline_wct(x, m):
    """Same continuous operator on a cubic spline; value read back at the C-alpha atoms."""
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
    sp = CubicSpline(s, x)
    edges = np.concatenate([np.linspace(a, b, m + 1)[:-1] for a, b in zip(s, s[1:])] + [[s[-1]]])
    u, du = 0.5 * (edges[1:] + edges[:-1]), np.diff(edges)
    d1, d2, d3 = (sp(u, k) for k in (1, 2, 3))
    c = np.cross(d1, d2)
    speed, cn = np.linalg.norm(d1, axis=1), np.linalg.norm(c, axis=1)
    v = 2 / 3 * ((cn / speed**3) ** 2 + ((c * d3).sum(1) / np.maximum(cn, 1e-9) ** 2) ** 2)
    h = speed * du
    g = 2 / (h[1:] + h[:-1])
    lam, q = eigh_tridiagonal((np.r_[0, g] + np.r_[g, 0]) / h + v, -g / np.sqrt(h[1:] * h[:-1]))
    G = (q**2 / lam).sum(1) / h
    return 0.5 * (G[m - 1:-1:m] + G[m::m])[: len(x) - 2]


def robust_one(a):
    i, (pid, x, b, s) = a
    rng = np.random.default_rng([SEED, i])
    y, w = b[1:-1], P.wct(x)
    k, t, h = backbone.curvature_torsion(x)
    v = 2 / 3 * (k**2 + t**2)
    out = {"baseline": rho(w, y),
           "dirichlet_ends": rho(P.wct(x, boundary="dirichlet"), y),
           "spline_4_per_residue": rho(spline_wct(x, 4), y),
           "spline_8_per_residue": rho(spline_wct(x, 8), y),
           "without_5_residues_at_each_end": rho(w[4:-4], y[4:-4]),
           "potential_only_no_operator": rho(-v, y),
           "null_shuffled_potential": rho(P.wct_from_potential(rng.permutation(v), h), y),
           "null_circular_shift_of_b": rho(w, np.roll(y, rng.integers(5, len(y) - 5)))}
    for sig in (0.1, 0.3):
        q = [P.wct(x + rng.normal(0, sig, x.shape)) for _ in range(5)]
        out[f"noise_{sig}A"] = float(np.mean([rho(p, y) for p in q]))
        out[f"profile_agreement_noise_{sig}A"] = float(np.mean([rho(p, w) for p in q]))
    flips = rng.random(len(x) - 3) < 0.5
    xf = controls.flip_torsion_signs(x, flips)
    out["roundoff_wct_after_random_dihedral_sign_flips"] = float(np.max(np.abs(P.wct(xf) / w - 1)))
    out["gnm_profile_agreement_after_flips"] = rho(P.gnm(xf), P.gnm(x))
    win = np.column_stack([np.roll(np.log(v), j)[2:-2] for j in range(-2, 3)] + [np.ones(len(v) - 4)])
    lg = np.log(w)[2:-2]
    out["variance_of_log_profile_explained_by_five_sites"] = float(
        1 - np.var(lg - win @ np.linalg.lstsq(win, lg, rcond=None)[0]) / np.var(lg))
    out["screening_length_residues"] = float(1 / np.arccosh(1 + h**2 * np.median(v) / 2))
    g0 = np.sqrt(backbone.eigen(v, h, 1)[0])
    kir = np.linalg.eigvalsh(P.kirchhoff(x))
    out["_n"], out["_gap0"], out["_gnm_low"] = len(x), float(g0), float(np.sqrt(kir[1]))
    out["_res_shift"] = [rho(w, np.roll(y, rng.integers(5, len(y) - 5))) for _ in range(200)]
    return out


def robustness(split):
    recs = load(split)
    rows = pmap(robust_one, list(enumerate(recs)))
    out = {k: one_sample([r[k] for r in rows], "two-sided", 2000) if "roundoff" not in k
           else float(max(r[k] for r in rows)) for k in rows[0] if k[0] != "_"}
    n = np.log([r["_n"] for r in rows])
    out["size_scaling_exponent"] = {}
    for name in ("_gap0", "_gnm_low"):
        f = stats.linregress(n, np.log([r[name] for r in rows]))
        out["size_scaling_exponent"][{"_gap0": "wct_lowest_gap", "_gnm_low": "gnm_lowest_nonzero_mode"}[name]] = {
            "slope": f.slope, "standard_error": f.stderr}
    null = np.array([r["_res_shift"] for r in rows])  # families x draws
    m = null.mean(0)
    obs = np.mean([r["baseline"] for r in rows])
    out["circular_shift_null_of_the_mean"] = {"null_mean": m.mean(), "null_sd": m.std(ddof=1), "observed": obs,
                                              "sigma": (obs - m.mean()) / m.std(ddof=1), "draws": len(m)}
    tt = stats.ttest_1samp(null, 0, axis=0, alternative="greater").pvalue
    out["false_positive_rate_of_H1_at_0.05"] = float((tt < 0.05).mean())
    return out


# ---------------------------------------------------------------- conformational variability
def superpose(a, b):
    ca, cb = a.mean(0), b.mean(0)
    u, _, vt = np.linalg.svd((b - cb).T @ (a - ca))
    d = np.sign(np.linalg.det(u @ vt))
    return (b - cb) @ (u @ np.diag([1, 1, d]) @ vt) + ca


def replicates(split):
    reps = {r[0]: r for r in load(f"{split}_replicates")}
    cohort = {r["id"]: r for r in json.loads((DATA / "cohort.json").read_text())["entries"]}
    fam, repeat, bb = [], [], []
    for pid, x, b, s in load(split):
        full = cohort[pid]["sequence"]
        parts = []
        for q in [(pid, x, b, s)] + [reps[p] for p in cohort[pid]["replicates"] if p in reps]:
            if full.find(q[3]) >= 0 and full.count(q[3]) == 1:
                parts.append((full.find(q[3]), q))
        if len(parts) < 3 or parts[0][1][0] != pid:
            continue
        lo, hi = max(o for o, _ in parts), min(o + len(q[3]) for o, q in parts)
        if hi - lo < 50:
            continue
        cut = lambda v, o: v[lo - o: hi - o]
        X = [cut(q[1], o) for o, q in parts]
        ref = X[0]
        for _ in range(5):
            Y = np.array([superpose(ref, c) for c in X])
            ref = Y.mean(0)
        rmsf = np.sqrt(((Y - ref) ** 2).sum(2).mean(0))[1:-1]
        x0 = X[0]
        fam.append({k: rho(P.PREDICTORS[k](x0), rmsf) for k in ("wct", "free_chain", "attractive_shifted", "gnm", "anm")})
        prof = [P.wct(c) for c in X]
        repeat.append(np.mean([rho(p, q) for p, q in combinations(prof, 2)]))
        gaps = [backbone.spectrum(c).gaps[0] for c in X]
        bb.append((np.mean([rho(cut(p[1][2], p[0]), cut(q[1][2], q[0])) for p, q in combinations(parts, 2)]),
                   np.std(gaps, ddof=1) / np.mean(gaps), len(X)))
    a = {k: np.array([f[k] for f in fam]) for k in fam[0]}
    return {"n_families": len(fam), "structures_per_family_median": float(np.median([q[2] for q in bb])),
            "S4_rmsf_across_crystal_structures": one_sample(a["wct"]),
            "against": {k: one_sample(a["wct"] - a[k], "two-sided") for k in a if k != "wct"},
            "mean_spearman": {k: one_sample(v, "two-sided") for k, v in a.items()},
            "wct_profile_repeatability": float(np.mean(repeat)),
            "b_factor_repeatability": float(np.mean([q[0] for q in bb])),
            "lowest_gap_coefficient_of_variation_median": float(np.median([q[1] for q in bb]))}


# ---------------------------------------------------------------- matched pairs
def helix_fraction(x):
    d = np.linalg.norm(x[3:] - x[:-3], axis=1)
    return float(((d > 4.5) & (d < 6.0)).mean())


def tm(pair):
    from tmtools import tm_align
    (x, s), (y, t) = pair
    r = tm_align(x, y, s, t)
    return max(r.tm_norm_chain1, r.tm_norm_chain2)


def folds(split):
    recs = load(split)
    pairs = [(i, j) for i, j in combinations(range(len(recs)), 2)
             if abs(np.log(len(recs[i][1]) / len(recs[j][1]))) < 0.05]
    rng = np.random.default_rng(SEED)
    if len(pairs) > 12000:
        pairs = [pairs[k] for k in np.sort(rng.choice(len(pairs), 12000, replace=False))]
    score = np.array(pmap(tm, [((recs[i][1], recs[i][3]), (recs[j][1], recs[j][3])) for i, j in pairs]))
    spec, triv = [], []
    for pid, x, b, s in recs:
        k, t, h = backbone.curvature_torsion(x)
        v = 2 / 3 * (k**2 + t**2)
        spec.append(np.log(backbone.eigen(v, h, 10)) / 2)
        triv.append([helix_fraction(x), np.log(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))])
    spec, triv = np.array(spec), np.array(triv)
    triv = triv / triv.std(0)
    I, J = np.array(pairs).T
    same, other = score >= 0.5, score < 0.4
    D = {"wct_lowest_gap": np.abs(spec[I, 0] - spec[J, 0]), "wct_ten_gaps": np.linalg.norm(spec[I] - spec[J], axis=1),
         "helix_fraction": np.abs(triv[I, 0] - triv[J, 0]), "helix_and_radius": np.linalg.norm(triv[I] - triv[J], axis=1)}

    def auc(d, a=same, o=other):
        r = stats.rankdata(np.r_[d[a], d[o]])
        na, no = a.sum(), o.sum()
        return 1 - (r[:na].sum() - na * (na + 1) / 2) / (na * no)

    obs = {k: float(auc(d)) for k, d in D.items()}
    boot = {k: [] for k in D}  # resample proteins, not pairs
    for _ in range(1000):
        w = np.bincount(rng.integers(0, len(recs), len(recs)), minlength=len(recs))
        rep = np.repeat(np.arange(len(pairs)), w[I] * w[J])
        if same[rep].sum() < 5:
            continue
        for k, d in D.items():
            boot[k].append(auc(d[rep], same[rep], other[rep]))
    diff = np.array(boot["wct_ten_gaps"]) - np.array(boot["helix_and_radius"])
    se = lambda v: float(np.std(v, ddof=1))
    zz = (obs["wct_ten_gaps"] - obs["helix_and_radius"]) / se(diff)
    return {"pairs": len(pairs), "same_fold_pairs": int(same.sum()), "different_fold_pairs": int(other.sum()),
            "auc_same_fold_closer": {k: {"auc": v, "ci95": np.percentile(boot[k], [2.5, 97.5]).tolist()} for k, v in obs.items()},
            "S5_wct_minus_helix_and_radius": {"difference": obs["wct_ten_gaps"] - obs["helix_and_radius"],
                                              "ci95": np.percentile(diff, [2.5, 97.5]).tolist(), "sigma_local": float(zz),
                                              "p_local": float(stats.norm.sf(zz)), "sided": "greater"},
            "matches": [[recs[i][0], recs[j][0], round(float(q), 3)] for (i, j), q in zip(pairs, score) if q >= 0.5]}


def fold_groups(split):
    """Primary contrasts with families that share a fold resampled together."""
    pr = json.loads((OUT / f"{split}_primary.json").read_text())["per_protein"]
    ids = list(pr)
    parent = {i: i for i in ids}

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for a, b, _ in json.loads((OUT / f"{split}_folds.json").read_text())["matches"]:
        parent[find(a)] = find(b)
    groups = {}
    for i in ids:
        groups.setdefault(find(i), []).append(i)
    groups = list(groups.values())
    out = {"groups": len(groups), "largest_group": max(map(len, groups))}
    for c in (None,) + GENERIC + CONVENTIONAL:
        v = [np.mean([pr[i]["wct"] - (pr[i][c] if c else 0) for i in g]) for g in groups]
        out["wct" if c is None else f"wct_minus_{c}"] = one_sample(v)
    return out


# ---------------------------------------------------------------- melting temperature
def stability(split):
    """Independent of the split: one structure per Meltome homology cluster."""
    d = np.load(DATA / "stability.npz")
    meta = json.loads((DATA / "stability_meta.json").read_text())["entries"]
    o = np.r_[0, np.cumsum(d["n"])]
    X = [d["xyz"][a:b].astype(float) for a, b in zip(o, o[1:])]
    tm_, org = np.array([m["tm"] for m in meta]), np.array([m["organism"] for m in meta])
    keep = np.isin(org, [g for g in set(org) if (org == g).sum() >= 10])
    X, tm_, org = [x for x, k in zip(X, keep) if k], tm_[keep], org[keep]
    gap, mv, hel, ln = [], [], [], []
    for x in X:
        k, t, h = backbone.curvature_torsion(x)
        v = 2 / 3 * (k**2 + t**2)
        gap.append(np.sqrt(backbone.eigen(v, h, 1)[0])); mv.append(np.sqrt(v.mean()))
        hel.append(helix_fraction(x)); ln.append(np.log(len(x)))
    D = np.array([[a == g for g in sorted(set(org))] for a in org], float)
    r = stats.rankdata
    y = r(tm_)

    def test(p, cov=()):
        c = np.column_stack([D] + [r(q) for q in cov])
        q = lambda v: v - c @ np.linalg.lstsq(c, v, rcond=None)[0]
        rr = float(np.corrcoef(q(r(p)), q(y))[0, 1])
        dof = len(y) - c.shape[1] - 1
        t = rr * np.sqrt(dof / (1 - rr**2))
        e = 1.96 / np.sqrt(dof - 1)
        return {"n": len(y), "partial_spearman": rr, "ci95": np.tanh([np.arctanh(rr) - e, np.arctanh(rr) + e]).tolist(),
                "p_local": float(2 * stats.t.sf(abs(t), dof)), "sided": "two-sided",
                "sigma_local": float(np.sign(t) * stats.norm.isf(stats.t.sf(abs(t), dof)))}

    return {"organisms": {g: int((org == g).sum()) for g in sorted(set(org))},
            "S6_lowest_gap_given_organism_length_helix_mean_potential": test(gap, (ln, hel, mv)),
            "lowest_gap_given_organism": test(gap), "length_given_organism": test(ln),
            "helix_fraction_given_organism": test(hel), "mean_potential_given_organism": test(mv)}


STAGES = {"primary": primary, "secondary": secondary, "robustness": robustness, "folds": folds,
          "fold_groups": fold_groups, "replicates": replicates, "stability": stability}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [clean(v) for v in o]
    return float(o) if isinstance(o, np.floating) else int(o) if isinstance(o, np.integer) else o


def summary(split):
    """Registered tests with Holm correction over the whole family of nine."""
    g = lambda s: json.loads((OUT / f"{split}_{s}.json").read_text())
    a, b, c, d, e = map(g, ("primary", "secondary", "replicates", "folds", "stability"))
    T = {"H1 signal": a["H1_signal"]["p_local"], "H2 specific to WCT": a["H2_specific_to_wct"]["p_local"],
         "H3 beats conventional": a["H3_beats_conventional"]["p_local"],
         "S1 partial correlation": b["S1_partial_correlation_given_conventional"]["p_local"],
         "S2 contacts plus WCT": b["S2_contact_network_plus_wct_minus_gnm"]["p_local"],
         "S3 learned model gain": b["S3_learned_model"]["gain"]["p_local"],
         "S4 RMSF across structures": c["S4_rmsf_across_crystal_structures"]["p_local"],
         "S5 fold recognition": d["S5_wct_minus_helix_and_radius"]["p_local"],
         "S6 melting temperature": e["S6_lowest_gap_given_organism_length_helix_mean_potential"]["p_local"]}
    out, run = {}, 0.0
    for i, k in enumerate(sorted(T, key=T.get)):
        run = max(run, min(1.0, (len(T) - i) * T[k]))
        out[k] = {"p_local": T[k], "p_global_holm": run, "sigma_global": float(stats.norm.isf(run)) if run < 1 else 0.0}
    seq = all(T[k] < 0.05 for k in ("H1 signal", "H2 specific to WCT", "H3 beats conventional"))
    return {"tests": {k: out[k] for k in T}, "acceptance_criterion_met": seq}


if __name__ == "__main__":
    split, stages = sys.argv[1], sys.argv[2:]
    OUT.mkdir(parents=True, exist_ok=True)
    for st in stages or [*STAGES, "summary"]:
        res = clean((STAGES | {"summary": summary})[st](split))
        (OUT / f"{split}_{st}.json").write_text(json.dumps(res, indent=1) + "\n")
        print("done", split, st, flush=True)
