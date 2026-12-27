"""Analytic, invariance and provenance checks for the wct_protein package."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from wct_protein import backbone, controls, curves, knots, pdb  # noqa: E402

FIVE = ("1CRN", "1UBQ", "1J85", "1Z3H", "1XD3")
REFERENCE = json.loads((ROOT / "data" / "manuscript_reference.json").read_text(encoding="utf-8"))


def helix(n, radius=2.0, pitch=0.7, turns=3.0):
    t = np.linspace(0, 2 * np.pi * turns, n)
    return np.c_[radius * np.cos(t), radius * np.sin(t), pitch * t]


def segment(pid):
    return pdb.longest_segment(pdb.read_ca(pdb.structure_path(pid)))


class AnalyticLimits(unittest.TestCase):
    def test_helix_curvature_and_torsion_converge_at_second_order(self):
        r, p = 2.0, 0.7
        exact = np.array([r, p]) / (r * r + p * p)
        errors = []
        for n in (200, 400, 800):
            kappa, tau, _ = backbone.curvature_torsion(helix(n, r, p))
            errors.append(np.abs([kappa.mean(), tau.mean()] - exact))
        for coarse, fine in zip(errors, errors[1:]):
            np.testing.assert_allclose(coarse / fine, 4, rtol=0.05)

    def test_helix_spectrum_is_neumann_spectrum_plus_constant(self):
        x = helix(1200)
        s = backbone.spectrum(x)
        length = np.linalg.norm(np.diff(x, axis=0), axis=1).sum()
        v = 2 / 3 * (2.0**2 + 0.7**2) / (2.0**2 + 0.7**2) ** 2
        np.testing.assert_allclose(s.gaps**2, [v, v + (np.pi / length) ** 2], rtol=2e-3)

    def test_circle_gaps(self):
        g, _ = curves.solve_closed_curve(curves.ellipse(1.0, 1024), cutoff=1)
        np.testing.assert_allclose(g[:3], np.sqrt([2 / 3, 5 / 3, 5 / 3]), rtol=1e-5)

    def test_constant_potential_eigenvalues(self):
        n, h, v = 50, 0.3, 1.7
        lam = backbone.eigen(np.full(n, v), h, 5)
        np.testing.assert_allclose(lam, v + (2 - 2 * np.cos(np.pi * np.arange(5) / n)) / h**2)

    def test_two_independent_solvers_agree(self):
        for pid in FIVE:
            x = segment(pid)
            np.testing.assert_allclose(backbone.spectrum_dense(x), backbone.spectrum(x).gaps, rtol=1e-12)

    def test_ground_state_lies_between_minimum_and_mean_potential(self):
        for pid in FIVE:
            b = controls.potential_bounds(segment(pid))
            self.assertLessEqual(b["sqrt_min_potential"], b["gap0"])
            self.assertLessEqual(b["gap0"], b["sqrt_mean_potential"])

    def test_degenerate_input_is_rejected(self):
        with self.assertRaises(ValueError):
            backbone.curvature_torsion(np.zeros((3, 3)))
        with self.assertRaises(ValueError):
            backbone.curvature_torsion(np.zeros((6, 3)))


class Covariance(unittest.TestCase):
    def test_symmetries_of_the_operator(self):
        for i, pid in enumerate(FIVE):
            for name, err in controls.invariance(segment(pid), seed=i).items():
                self.assertLess(err, 1e-12, (pid, name))

    def test_torsion_signs_do_not_enter_the_spectrum(self):
        """Different folds share one spectrum, so it cannot determine a structure."""
        x = segment("1CRN")
        same = controls.flip_torsion_signs(x, np.zeros(len(x) - 3, bool))
        np.testing.assert_allclose(same, x, atol=1e-9)
        y = controls.flip_torsion_signs(x, np.arange(len(x) - 3) % 2 == 0)
        np.testing.assert_allclose(backbone.spectrum(y).gaps, backbone.spectrum(x).gaps, rtol=1e-12)
        self.assertGreater(abs(np.linalg.norm(y[-1] - y[0]) - np.linalg.norm(x[-1] - x[0])), 1.0)

    def test_scale_covariance_holds_for_a_random_walk_too(self):
        """The property is generic: it does not single out proteins."""
        x = np.cumsum(np.random.default_rng(0).normal(size=(60, 3)), axis=0)
        a, b = backbone.spectrum(x), backbone.spectrum(7.0 * x)
        np.testing.assert_allclose(7.0 * b.gaps, a.gaps, rtol=1e-12)
        self.assertAlmostEqual(a.k1, b.k1, places=8)


class ManuscriptTable5(unittest.TestCase):
    def test_printed_digits(self):
        for pid, printed in REFERENCE["table5_backbones"].items():
            s = backbone.spectrum(segment(pid))
            self.assertEqual(s.n_sites, int(printed[0]))
            for value, text in zip((s.gaps[0], s.tau_rms, s.k1), printed[1:]):
                digits = len(text.partition(".")[2])
                self.assertEqual(f"{value:.{digits}f}", text, pid)


class KnotTypes(unittest.TestCase):
    def test_reference_curves(self):
        t = np.linspace(0, 2 * np.pi, 300, endpoint=False)
        fig8 = np.c_[(2 + np.cos(2 * t)) * np.cos(3 * t), (2 + np.cos(2 * t)) * np.sin(3 * t), np.sin(4 * t)]
        cases = {"0_1": curves.ellipse(0.6, 200), "3_1": curves.torus_knot(2, 3, 300), "4_1": fig8}
        for name, x in cases.items():
            x = np.c_[x, np.zeros(len(x))] if x.shape[1] == 2 else x
            self.assertEqual(knots.identify(x), name)
            self.assertEqual(knots.identify(x * [1, 1, -1]), name, "mirror image")

    def test_known_deep_knot_and_unknot(self):
        for pid, name in (("1J85", "3_1"), ("1UBQ", "0_1")):
            dist = knots.closure_distribution(pdb.read_ca(pdb.structure_path(pid)), 12, seed=1)
            self.assertEqual(next(iter(dist)), name)
            self.assertGreater(dist[name], 0.5)


class Provenance(unittest.TestCase):
    def test_structure_bytes_match_manifest(self):
        for pid, entry in pdb.load_manifest()["structures"].items():
            got = pdb.digests(ROOT / entry["file"])
            self.assertEqual({k: entry[k] for k in got}, got, pid)

    def test_modified_file_is_refused(self):
        original = pdb.load_manifest
        bad = original()
        bad["structures"]["1CRN"]["sha256"] = "0" * 64
        pdb.load_manifest = lambda: bad
        try:
            with self.assertRaises(ValueError):
                pdb.structure_path("1CRN")
        finally:
            pdb.load_manifest = original


if __name__ == "__main__":
    unittest.main()
