#!/usr/bin/env python3
"""Post hoc: repeat the primary contrasts with exact ties ranked as ties.

The free chain is mirror-symmetric and the contact networks give equal values to residues with
equal contacts. In floating point such ties are split by roundoff, which differs between machines.
Rounding to 9 significant digits restores them. The frozen free_chain also relies on a
pseudo-inverse cut-off that some newer NumPy versions miss, so its exact form is used here:
the variance of a free chain is a parabola about its centre, plus a constant. Writes results/benchmark/test_ties.json.
"""
import json

import numpy as np

import analyse as A


def tied(v):
    return np.round(v / np.abs(v).max(), 9)


def exact_free_chain(n):
    return (np.arange(n) - (n - 1) / 2)[1:-1] ** 2 / n


def one(rec):
    b = rec[2][1:-1]
    p = A.profiles(rec) | {"free_chain": exact_free_chain(len(rec[1]))}
    return {k: A.rho(tied(v), b) for k, v in p.items()}


if __name__ == "__main__":
    rows = A.pmap(one, A.load("test"))
    s = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    old = json.loads((A.OUT / "test_primary.json").read_text())["per_protein"].values()
    out = {"status": "exploratory, chosen after the test split was opened", "H1": A.one_sample(s["wct"])}
    out |= {f"wct_minus_{c}": A.one_sample(s["wct"] - s[c]) for c in A.GENERIC + A.CONVENTIONAL}
    out["change_from_registered_scores"] = {
        k: {"mean": float(np.mean(v - [o[k] for o in old])), "largest": float(np.max(np.abs(v - [o[k] for o in old])))}
        for k, v in s.items()}
    out["per_protein"] = {r[0]: {k: round(v, 5) for k, v in q.items()} for r, q in zip(A.load("test"), rows)}
    (A.OUT / "test_ties.json").write_text(json.dumps(A.clean(out), indent=1) + "\n")
    print({k: (round(v["mean"], 4), v["p_local"]) for k, v in out.items() if "p_local" in v})
