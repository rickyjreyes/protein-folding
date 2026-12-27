"""Checks on the B-factor benchmark: derivation, frozen files, split hygiene, recorded output."""
import hashlib
import json
import re
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts/benchmark")]
import analyse as A  # noqa: E402
import tie_check  # noqa: E402
from wct_protein import backbone, controls, predictive as P  # noqa: E402

result = lambda n: json.loads((ROOT / f"results/benchmark/test_{n}.json").read_text())


def rotations(n, seed=0):
    q = np.linalg.qr(np.random.default_rng(seed).normal(size=(n, 3, 3)))[0]
    return q * np.sign(np.linalg.det(q))[:, None, None]


class Derivation(unittest.TestCase):
    def test_green_diagonal_matches_direct_inverse(self):
        v = np.random.default_rng(0).uniform(0.05, 0.3, 40)
        d, o = backbone.tridiagonal(v, 3.8)
        direct = np.diag(np.linalg.inv(np.diag(d) + np.diag(o, 1) + np.diag(o, -1)))
        np.testing.assert_allclose(P.green_diagonal(v, 3.8), direct, rtol=1e-10)

    def test_frame_average_of_dropped_coupling_is_two_thirds(self):
        k, t = 0.7, 1.3  # |T'|^2, |N'|^2, |B'|^2 from the Frenet-Serret equations
        f = np.array([[0, k, 0], [-k, 0, t], [0, -t, 0]])
        np.testing.assert_allclose((f**2).sum(1), [k**2, k**2 + t**2, t**2])
        self.assertAlmostEqual((f**2).sum() / 3, 2 / 3 * (k**2 + t**2))

    def test_keeping_all_frame_coupling_removes_the_shape(self):
        n, r = 12, rotations(12)
        m = np.zeros((3 * n, 3 * n))
        for i in range(n - 1):  # |R_i q_i - R_{i+1} q_{i+1}|^2 in local components
            g = np.zeros((3, 3 * n))
            g[:, 3 * i:3 * i + 3], g[:, 3 * i + 3:3 * i + 6] = r[i], -r[i + 1]
            m += g.T @ g
        path = 2 - 2 * np.cos(np.pi * np.arange(n) / n)
        np.testing.assert_allclose(np.linalg.eigvalsh(m), np.sort(np.repeat(path, 3)), atol=1e-12)

    def test_signed_twist_is_a_gauge_on_an_open_chain(self):
        rng = np.random.default_rng(1)
        v, tau = rng.uniform(0.05, 0.3, 30), rng.normal(size=29)
        d, o = backbone.tridiagonal(v, 3.8)
        h = np.diag(d).astype(complex) + np.diag(o * np.exp(1j * tau), 1) + np.diag(o * np.exp(-1j * tau), -1)
        lam, u = np.linalg.eigh(h)
        np.testing.assert_allclose((abs(u) ** 2 / lam).sum(1), P.green_diagonal(v, 3.8), rtol=1e-10)

    def test_dihedral_signs_change_the_network_but_not_wct(self):
        x = A.load("test")[0][1]
        y = controls.flip_torsion_signs(x, np.random.default_rng(2).random(len(x) - 3) < 0.5)
        np.testing.assert_allclose(P.wct(y), P.wct(x), rtol=1e-9)
        self.assertLess(A.rho(P.gnm(y), P.gnm(x)), 0.9)

    def test_spline_operator_on_a_smooth_helix(self):
        s = np.arange(60) * 0.5
        a, b = 2.3, 0.86
        w = 1 / np.hypot(a, b)
        x = np.column_stack([a * np.cos(w * s), a * np.sin(w * s), b * w * s])
        v = 2 / 3 * ((a * w**2) ** 2 + (b * w**2) ** 2)
        mid = A.spline_wct(x, 8)[28]
        self.assertAlmostEqual(mid * 2 * np.sqrt(v), 1.0, delta=0.02)


    def test_exact_free_chain_matches_the_eigenvector_sum(self):
        n = 50
        j, i = np.meshgrid(np.arange(1, n), np.arange(n))
        g = (2 / n * np.cos(np.pi * j * (i + 0.5) / n) ** 2 / (2 - 2 * np.cos(np.pi * j / n))).sum(1)[1:-1]
        d = g - tie_check.exact_free_chain(n)
        np.testing.assert_allclose(d, d[0], atol=1e-9)


class Registration(unittest.TestCase):
    def test_frozen_files_are_unchanged(self):
        text = (ROOT / "PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md").read_text()
        rows = re.findall(r"\| `([^`]+)` \| `([0-9a-f]{64})` \|", text)
        self.assertEqual(len(rows), 7)
        for name, digest in rows:
            self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), digest, name)

    def test_splits_are_disjoint_and_complete(self):
        c = json.loads((ROOT / "data/benchmark/cohort.json").read_text())
        split = {s: {r["id"] for r in c["entries"] if r["split"] == s} for s in ("development", "test")}
        self.assertEqual((len(split["development"]), len(split["test"])), (200, 800))
        self.assertFalse(split["development"] & split["test"])
        seqs = [r["sequence"] for r in c["entries"]]
        self.assertEqual(len(seqs), len(set(seqs)))
        for s, ids in split.items():
            got = {str(i) for i in np.load(ROOT / f"data/benchmark/{s}.npz")["ids"]}
            self.assertLessEqual(got, ids)
            receipt = json.loads((ROOT / f"data/benchmark/{s}_receipt.json").read_text())
            self.assertEqual(set(receipt["files"]), ids)
            self.assertEqual({k for k, v in receipt["files"].items() if "rejected" not in v}, got)


class Recorded(unittest.TestCase):
    def test_recorded_scores_recompute(self):
        # The free chain (mirror symmetry) and contact networks (equal contacts) give exact ties.
        # Roundoff splits them differently on each machine, so every model is checked with ties
        # restored, and the registered raw scores are checked for the models without ties.
        raw, tied = result("primary")["per_protein"], result("ties")["per_protein"]
        for rec in A.load("test")[::60]:
            for name, value in tie_check.one(rec).items():
                self.assertAlmostEqual(value, tied[rec[0]][name], delta=2e-5, msg=f"{rec[0]} {name}")
            for name, value in A.scores(rec).items():
                if name not in ("free_chain", "gnm", "hybrid"):
                    self.assertAlmostEqual(value, raw[rec[0]][name], delta=2e-5, msg=f"{rec[0]} {name}")

    def test_registered_decisions_follow_from_the_scores(self):
        p, s = result("primary"), result("summary")
        w = np.array([v["wct"] for v in p["per_protein"].values()])
        g = np.array([v["gnm"] for v in p["per_protein"].values()])
        self.assertAlmostEqual(w.mean(), p["H1_signal"]["mean"], places=5)
        self.assertAlmostEqual((w - g).mean(), p["H3_beats_conventional"]["against"]["gnm"]["mean"], places=5)
        self.assertGreater(p["H3_beats_conventional"]["p_local"], 0.05)
        self.assertFalse(s["acceptance_criterion_met"])


if __name__ == "__main__":
    unittest.main()
