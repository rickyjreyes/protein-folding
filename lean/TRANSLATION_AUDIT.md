# Lean audit: rigid translation null derivative (#14)

## Source mapping

* Python implementation: [\`wct_topology_flow.py\`](../wct_topology_flow.py)
  (\`curvature\`, \`curvature_energy\`, \`self_avoidance_energy\`,
  \`total_energy\`, \`energy_gradient\`).
* Lean: \`lean/ProteinProofs/RigidTranslationNullDerivative.lean\`.
* Regression: \`tests/test_rigid_translation_gradient.py\`.

The implementation's \`shift[:, axis] = h\` moves every vertex by the same
vector. Every pairwise difference is unchanged under that translation, as are
the cross-product curvature proxy and ordered-pair self-avoidance term.
Consequently, the exact centered finite difference returned in each column
of \`energy_gradient\` is zero. This **is not** a per-vertex shape gradient.

The Lean formalization preserves the exact per-edge 3D cross product,
nonlinear norm, \`1e-12\` curvature denominator regularizer, all ordered
pairs and \`1e-6\` self-avoidance cut-off. Arbitrary fixed \`prev\`/\`next\`
index maps cover the cyclic NumPy roll maps. The exact-reals model deliberately
does not assert that CuPy complex/floating arithmetic is exact.

Core claims:
* \`difference_translate\`
* \`curvature_translate\`
* \`selfAvoidEnergy_translate\`
* \`totalEnergy_translate\`
* \`centeredBulkDifference_zero\`

Run \`cd lean && lake update && lake exe cache get && lake build\`,
then \`python -m unittest discover -s tests -p 'test_rigid_translation_gradient.py' -v\`.

## Scientific boundary

This establishes a defect in the calculation of a gradient in the current
source. It does **not** establish failure of every energy-based folding model,
nor prove knot conservation, topology change, or particle mass.
