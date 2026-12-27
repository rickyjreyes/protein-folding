"""Negative and corrected findings must stay visible and true.

These tests read the committed results and rerun the cheap ones, so documentation
cannot drift back to the superseded claims.
"""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]
import legacy_cpu  # noqa: E402
from wct_protein import knots  # noqa: E402


def results(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text(encoding="utf-8"))


class LegacyFindings(unittest.TestCase):
    def test_three_twist_curve_is_an_unknot_with_the_largest_energy(self):
        ks = legacy_cpu.load("wct_knot_spectrum.py", "legacy_knots_test")
        x = ks.three_twist_knot(400)
        self.assertEqual(knots.identify(x), "0_1")
        others = (ks.unknot, ks.trefoil_knot, ks.figure_eight_knot, ks.cinquefoil_knot)
        self.assertGreater(ks.wct_mass_proxy(x), 5 * max(ks.wct_mass_proxy(f(400)) for f in others))

    def test_curvature_energy_scales_as_inverse_size(self):
        ks = legacy_cpu.load("wct_knot_spectrum.py", "legacy_knots_test")
        x = ks.trefoil_knot(400)
        self.assertAlmostEqual(float(ks.wct_mass_proxy(3 * x) / ks.wct_mass_proxy(x)), 1 / 3, places=8)

    def test_74_curve_dataset_is_synthetic(self):
        data = json.loads((ROOT / "wct_protein_analysis_v2" / "metrics_data_v2.json").read_text())
        self.assertEqual(len(data), 74)
        kinds = {d["pdb_id"].split("_")[0] for d in data}
        self.assertEqual(kinds, {"ALPHA", "BETA", "COILED", "TREFOIL", "FIG8", "RANDOM"})


class CommittedResults(unittest.TestCase):
    def test_manuscript_tables_agree(self):
        self.assertTrue(results("manuscript_tables")["all_printed_values_agree"])

    def test_k1_is_not_a_stable_protein_property(self):
        c = results("controls")
        k = c["copies_4LRV_72_residue_summary"]["k1"]
        self.assertGreater(k["max"] / k["min"], 10)
        self.assertGreater(c["nmr_models_2PTL"]["k1"]["coefficient_of_variation"], 0.5)

    def test_permutation_null_mostly_not_rejected(self):
        p = [b["permutation_null"][s]["p_two_sided"]
             for b in results("controls")["backbones"].values() for s in ("gap0", "k1")]
        self.assertGreater(np.min(p) * len(p), 0.05)  # nothing survives Bonferroni

    def test_wrong_topology_labels_are_recorded(self):
        t = results("topology")["structures"]
        self.assertEqual(t["1Z3H"]["modal_type"], "0_1")  # labelled trefoil in wct_results.csv
        self.assertEqual(t["1XD3"]["modal_type"], "5_2")  # labelled figure8 in wct_results.csv


if __name__ == "__main__":
    unittest.main()
