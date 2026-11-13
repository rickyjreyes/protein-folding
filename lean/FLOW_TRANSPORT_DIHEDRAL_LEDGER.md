# Proof ledger: protein-folding #14, #17, #20

Lean `v4.23.0`, Mathlib `v4.23.0` (`37df177aaa770670452312393d4e84aaad56e7b6`, now pinned by the
committed `lean/lake-manifest.json`). Build: `cd lean && lake exe cache get && lake build`.
All listed declarations are kernel-checked and depend only on `propext`, `Classical.choice`,
`Quot.sound` (CI axiom audit). Python fixtures: `tests/test_flow_transport_dihedral_contracts.py`
(11 tests), alongside the earlier source regressions (21 tests total, all passing).

Status: **PROVED**, **REFUTED** (kernel-checked counterexample), **CONDITIONAL**, **OPEN**,
**EMPIRICAL** (float conformance only).

## #14 — rigid-translation null derivative (`wct_topology_flow.py`)

| Item | Lean declaration(s) | Status |
|---|---|---|
| Translation invariance of curvature and self-avoidance energies | `RigidTranslationNullDerivative.totalEnergy_translate` (pre-existing) | PROVED |
| Whole-configuration centred difference is zero | `centeredBulkDifference_zero` (pre-existing) | PROVED |
| The returned gradient array is identically zero | `TopologyFlowStationarity.energyGradient_eq_zero` | PROVED |
| `evolve` is the identity map for all steps, `dt`, `h`, weights | `evolveStep_eq_self`, `evolveN_eq_self` | PROVED (exact arithmetic) |
| The source quantity is not a per-vertex shape gradient | `vertexDifference_pos`, `vertexDifference_ne_zero`, `bulkDifference_witness_zero` (explicit 3-vertex chain; any `eps ≤ 1`, any weight) | PROVED |
| Floating-point behaviour | `test_gradient_rows_identical_and_roundoff_sized`, `test_evolve_is_identity_up_to_roundoff` | EMPIRICAL: observed motion is round-off |
| Topology conservation / true gradient flow | none | Not claimed |

## #17 — unsigned tangent-angle "closure" (`wct_dimensional_locking.py`)

| Item | Lean declaration(s) | Status |
|---|---|---|
| Regularised tangent-dot observable, clip, arccos | `DimensionalTransportCounterexample.turn3/turn4/turningScore3/4` (pre-existing) | definitions |
| Invariance under ℝ³ → ℝ⁴ embedding | `turningScore_embedding` (pre-existing), `closure_score_embeds` | PROVED |
| Explicit closed regular polygon with total turning `2π` in both dimensions | `transportAngle3_square`, `transportAngle4_square`, `square_edges_sum_zero_4d`, `square_closes_in_dim_three_and_four` | PROVED (regulariser included); float value is exactly `2π` (test) |
| Unsigned sum is not an ordered rotation product | `unsigned_sum_does_not_determine_rotation` | REFUTED (sum determines holonomy) |
| One-sided `mod` test vs symmetric distance | `pyMod_*`, `one_sided_rejects_just_below`, `one_sided_accepts_just_above`, `source_tolerance_asymmetry_dimensional` (TOL 0.25), `circDist_two_pi_sub/add`, `symmetric_test_symmetric`, `oneSidedCloses_add_two_pi_mul` | PROVED / REFUTED symmetry of the source test |
| "Dimension 4 prohibits closure" | `square_closes_in_dim_three_and_four` | REFUTED for this statistic; survival-rate differences are sampling statements only |
| Genuine holonomy | — | Needs oriented frames and a connection (parallel transport) along the curve, composed in order; not computed by the source |

## #20 — PDB Cα pseudo-dihedral transport (`wct_pdb_transport.py`)

| Item | Lean declaration(s) | Status |
|---|---|---|
| Open chain, edges, regularised normals, `(x, y)` passed to `arctan2` | `PDBDihedralTransport.dihedralXY` (pre-existing), `DihedralSymmetry.atan2`, `dihedralAngle` | definitions; `atan2 = Complex.arg` matches NumPy except signed zeros |
| Nondegeneracy requirement | `validNormals`, `constant_chain_invalid` (pre-existing), `approach_limit_invalid` | PROVED |
| Degenerate bonds: convention, not geometry | `degenerate_bond_convention` (`(x,y) = (0,0)` ↦ `0`), `approach_plus` (`+π/2`), `approach_minus` (`−π/2`) | PROVED: no value at the degeneracy is continuous |
| Translations | `dihedralXY_translate` (pre-existing) | PROVED |
| Proper rotations | `dihedralXY_orth`, `dihedralAngle_rotation` | PROVED (exact, regularisers included) |
| Reflections / orientation reversal | `dihedralAngle_reflection`, `atan2_neg`, `reflZ_orthogonal`, `reflZ_det` | PROVED: angle negates except branch-cut `π ↦ π` |
| Principal-branch sums vs circle-valued phase | `TurningClosureFixtures.pyMod_add_int_mul`, `oneSidedCloses_add_two_pi_mul` | PROVED: the test depends only on the phase mod `2π` |
| Open-segment sum ≠ closed-loop holonomy | `uChain_window_passes_but_open` | REFUTED: an open planar window passes the "closure" test |
| One-sided test asymmetry at TOL 0.35, circular distance | `source_tolerance_asymmetry_pdb`, `circDist` | PROVED / REFUTED symmetry |
| Synthetic fixtures (planar, collinear, chiral, rotated, reflected) | `tests/test_flow_transport_dihedral_contracts.py` | EMPIRICAL conformance |

## Remaining obligations and scope

* The `1e-8` regulariser makes `|b2| < 1`, so for nondegenerate chains `y` is scaled by
  `|b2|/(|b2| + 1e-8)` relative to the unit-vector formula. The proxy therefore differs from the
  textbook dihedral by an `O(1e-8)` bias. This is documented and not formalized as a bound.
* No statement here is a physical selection law for proteins.


## Scientific-output correction (after PR #22 initial verification)

The source-level implementation remains unchanged in its computations,
so the existing exact Lean proofs retain the same target functions.
However, the explanatory docstrings and printed conclusions in
`wct_dimensional_locking.py` and `wct_pdb_transport.py` now explicitly
state that their statistics are **unsigned turning-angle and open-chain
pseudo-dihedral proxies**, not true frame holonomy, a dimensional
selection theorem or a demonstrated protein selection mechanism.

**The initial reported Lean build/tests predate these documentation-output
changes.** The issue's mathematical counterexamples remain unchanged;
run source regressions on the final PR head before acceptance.


## Opt-in source implementations, without changing audited legacy functions

- `wct_topology_gradient_reference.py:vertexwise_fd_gradient` computes
  one-sided-coordinate-at-a-time **centred finite differences** of the
  *same* `total_energy`. It is a CPU/GPU-compatible O(N) diagnostic
  reference, not a proven-convergent derivative/integrator. The legacy
  `energy_gradient` and `evolve` remain unchanged, so the original
  stationarity counterexample is reproducible. Lean's existing
  `vertexDifference_pos` matches a concrete single-vertex witness,
  but no Lean theorem has yet certified every line of this new loop.
- `transport_closes_symmetric` and
  `dihedral_transport_closes_symmetric` compute
  `min(mod(phi,2*pi), 2*pi-mod(phi,2*pi)) < TOL` as explicit
  *alternative proxy criteria*. The historical one-sided criteria
  remain available and retain their formally documented asymmetry.
- `tests/test_optional_proxy_corrections.py` adds synthetic CPU
  differential checks for these opt-in alternatives and negative
  controls for the legacy source behaviour.

**These added source/test changes are NOT included in the earlier
reported 7,222-job build or 21-test record. Run the full source
regressions and pinned Lean build on the final PR head before accepting
#14/#17/#20.** Neither opt-in routine proves genuine holonomy,
topology-preserving flow, or a physical dimensional selection law.
