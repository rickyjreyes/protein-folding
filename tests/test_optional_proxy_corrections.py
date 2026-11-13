"""Source-level tests for opt-in fixes to audited topology proxies.

The original gradient/closure functions are intentionally unchanged to keep
their existing Lean theorem/source correspondence and historical results.
"""
import importlib
import sys
import unittest
from unittest.mock import patch

import numpy as np


class ReferenceCorrections(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Small CPU fixtures can use NumPy in place of CuPy.
        sys.modules["cupy"] = np
        cls.flow = importlib.import_module("wct_topology_flow")
        cls.reference = importlib.import_module("wct_topology_gradient_reference")
        cls.dim = importlib.import_module("wct_dimensional_locking")
        cls.pdb = importlib.import_module("wct_pdb_transport")

    def test_vertexwise_reference_detects_shape_gradient(self):
        x = np.array([[0.,0.,0.],[1.,.5,0.],[2.,0.,0.]])
        old = self.flow.energy_gradient(x.copy())
        h = 1e-4
        corrected = self.reference.vertexwise_fd_gradient(x.copy(), h=h)
        self.assertLess(np.linalg.norm(old), 1e-7)
        self.assertGreater(np.linalg.norm(corrected), 0.1)
        self.assertEqual(corrected.shape, x.shape)
        # Summed per-vertex *central differences* are not identically zero
        # at a finite step, even though the exact translation derivative is.
        self.assertLess(np.linalg.norm(corrected.sum(axis=0)), 1e-6)

    def test_vertexwise_translation_residual_converges_quadratically(self):
        x = np.array([[0., 0., 0.], [1., .5, 0.], [2., 0., 0.]])
        coarse = self.reference.vertexwise_fd_gradient(x.copy(), h=1e-2)
        fine = self.reference.vertexwise_fd_gradient(x.copy(), h=1e-3)
        coarse_residual = np.linalg.norm(coarse.sum(axis=0))
        fine_residual = np.linalg.norm(fine.sum(axis=0))
        self.assertGreater(coarse_residual, 1e-5)
        self.assertLess(fine_residual, coarse_residual / 40)

    def test_reference_step_domain(self):
        with self.assertRaises(ValueError):
            self.reference.vertexwise_fd_gradient(np.zeros((3,3)), h=0.0)
        with self.assertRaises(ValueError):
            self.reference.vertexwise_fd_gradient(np.zeros((3,4)))

    def test_signed_both_sides_of_2pi_are_symmetric_dimensional(self):
        for phi in (2*np.pi-0.1, 2*np.pi+0.1):
            with patch.object(self.dim, "transport_angle", return_value=phi):
                self.assertTrue(bool(self.dim.transport_closes_symmetric(None)))
        with patch.object(self.dim, "transport_angle", return_value=2*np.pi-0.1):
            self.assertFalse(bool(self.dim.transport_closes(None)))

    def test_signed_both_sides_of_2pi_are_symmetric_dihedral(self):
        for phi in (2*np.pi-0.1, 2*np.pi+0.1):
            with patch.object(self.pdb, "dihedral_angles",
                              return_value=np.array([phi])):
                self.assertTrue(bool(self.pdb.dihedral_transport_closes_symmetric(None)))
        with patch.object(self.pdb, "dihedral_angles",
                          return_value=np.array([2*np.pi-0.1])):
            self.assertFalse(bool(self.pdb.dihedral_transport_closes(None)))


if __name__ == "__main__":
    unittest.main()
