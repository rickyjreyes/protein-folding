"""Differential fixtures for the Lean modules TopologyFlowStationarity, TurningClosureFixtures
and DihedralSymmetry (#14, #17, #20).

The real source modules are imported with NumPy standing in for CuPy (no GPU needed). Every
test names the Lean declaration whose exact-real statement it exercises in float64.
"""
from __future__ import annotations

import importlib.util
import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(name: str):
    sys.modules["cupy"] = np
    spec = importlib.util.spec_from_file_location(f"{name}_under_test", ROOT / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def rotation(seed: int) -> np.ndarray:
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    q = q @ np.diag(np.sign(np.diag(r)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1.0
    return q


class TopologyFlowStationarity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = load("wct_topology_flow")

    def test_gradient_rows_identical_and_roundoff_sized(self):
        """energyGradient_eq_zero: every row equal; magnitude is round-off, not a gradient."""
        pts = np.random.default_rng(1).normal(size=(12, 3))
        grad = self.src.energy_gradient(pts.copy())
        self.assertTrue(np.all(grad == grad[0]))
        energy = float(self.src.total_energy(pts))
        h = 1e-3
        roundoff = 4.0 * np.finfo(float).eps * max(1.0, abs(energy)) / (2 * h)
        self.assertLessEqual(float(np.max(np.abs(grad))), 100 * roundoff)

    def test_evolve_is_identity_up_to_roundoff(self):
        """evolveN_eq_self: the configuration barely moves."""
        pts = np.random.default_rng(7).normal(size=(10, 3))
        moved = pts.copy()
        for _ in range(5):
            moved -= 1e-4 * self.src.energy_gradient(moved)
        self.assertLess(float(np.max(np.abs(moved - pts))), 1e-9)

    def test_one_vertex_difference_is_nonzero(self):
        """vertexDifference_pos versus bulkDifference_witness_zero on triMid."""
        mid = np.array([[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]])
        plus, minus = mid.copy(), mid.copy()
        plus[1, 1] += 0.5
        minus[1, 1] -= 0.5
        diff = (self.src.total_energy(plus) - self.src.total_energy(minus)) / (2 * 0.5)
        self.assertGreater(diff, 0.1)
        self.assertEqual(float(self.src.curvature_energy(minus)), 0.0)
        self.assertEqual(float(self.src.self_avoidance_energy(plus)), 0.0)
        # The bulk difference is zero in exact arithmetic; in float64 it is round-off only.
        bulk = self.src.energy_gradient(mid.copy())
        self.assertTrue(np.all(bulk == bulk[0]))
        self.assertLess(float(np.max(np.abs(bulk))), 1e-9 * diff)


class TurningClosure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = load("wct_dimensional_locking")

    def test_square_is_exactly_two_pi_in_3d_and_4d(self):
        """transportAngle3_square, transportAngle4_square, square_closes_in_dim_three_and_four."""
        sq3 = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
        sq4 = np.hstack([sq3, np.zeros((4, 1))])
        self.assertEqual(float(self.src.transport_angle(sq3)), 2 * math.pi)
        self.assertEqual(float(self.src.transport_angle(sq4)), 2 * math.pi)
        self.assertTrue(bool(self.src.transport_closes(sq3)))
        self.assertTrue(bool(self.src.transport_closes(sq4)))

    def test_embedding_preserves_score(self):
        """turningScore_embedding / closure_score_embeds on random closed polygons."""
        rng = np.random.default_rng(3)
        for _ in range(20):
            x3 = rng.normal(size=(9, 3))
            x4 = np.hstack([x3, np.zeros((9, 1))])
            self.assertAlmostEqual(float(self.src.transport_angle(x3)),
                                   float(self.src.transport_angle(x4)), places=12)

    def test_one_sided_mod_asymmetry(self):
        """source_tolerance_asymmetry_dimensional with TOL = 0.25."""
        original = self.src.transport_angle
        try:
            self.src.transport_angle = lambda _x: 2 * math.pi - 0.1
            self.assertFalse(bool(self.src.transport_closes(None)))
            self.src.transport_angle = lambda _x: 2 * math.pi + 0.1
            self.assertTrue(bool(self.src.transport_closes(None)))
        finally:
            self.src.transport_angle = original

    def test_symmetric_distance_treats_both_sides_equally(self):
        """circDist_two_pi_sub / circDist_two_pi_add."""
        def circ(phi):
            r = np.mod(phi, 2 * math.pi)
            return min(r, 2 * math.pi - r)
        self.assertAlmostEqual(circ(2 * math.pi - 0.1), 0.1, places=12)
        self.assertAlmostEqual(circ(2 * math.pi + 0.1), 0.1, places=12)


class DihedralSymmetry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = load("wct_pdb_transport")

    def chain(self, seed=0, n=12):
        return np.cumsum(np.random.default_rng(seed).normal(size=(n, 3)), axis=0)

    def test_proper_rotation_invariance(self):
        """dihedralAngle_rotation (and translation invariance)."""
        x = self.chain(0)
        q = rotation(5)
        a = self.src.dihedral_angles(x.copy())
        b = self.src.dihedral_angles(x @ q.T + np.array([3.0, -2.0, 1.0]))
        np.testing.assert_allclose(a, b, atol=1e-9)

    def test_reflection_negates(self):
        """dihedralAngle_reflection with reflZ."""
        x = self.chain(2)
        a = self.src.dihedral_angles(x.copy())
        b = self.src.dihedral_angles(x * np.array([1.0, 1.0, -1.0]))
        np.testing.assert_allclose(b, -a, atol=1e-9)

    def test_degenerate_bond_convention_and_discontinuity(self):
        """degenerate_bond_convention, approach_plus, approach_minus."""
        def chain(s):
            return np.array([[0, -1, 0], [0, 0, 0], [s, 0, 0], [0, 0, 1]], dtype=float)
        self.assertEqual(float(self.src.dihedral_angles(chain(0.0))[0]), 0.0)
        for s in (1e-1, 1e-3, 1e-5):
            self.assertAlmostEqual(float(self.src.dihedral_angles(chain(s))[0]), math.pi / 2, places=6)
            self.assertAlmostEqual(float(self.src.dihedral_angles(chain(-s))[0]), -math.pi / 2, places=6)

    def test_open_window_passes_closure(self):
        """uChain_window_passes_but_open."""
        u = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
        self.assertEqual(float(self.src.dihedral_angles(u.copy())[0]), 0.0)
        self.assertTrue(bool(self.src.dihedral_transport_closes(u.copy())))
        self.assertFalse(np.allclose(u[0], u[-1]))


if __name__ == "__main__":
    unittest.main()
