# Scientific results inventory

One row per claim made in this repository or in the protein sections of the manuscript
([doi:10.5281/zenodo.25682647](https://doi.org/10.5281/zenodo.25682647)).

**Classes**

| Class | Meaning |
|---|---|
| Proved | A mathematical proof is given or cited |
| Numerically verified | Computed and reproduced here to a stated tolerance |
| Empirically supported | Passed a fair test against data that could have failed |
| Conditional | Holds only if a stated, untested premise holds |
| Exploratory | Observed after the fact; not a test |
| Falsified | Contradicted by a proof or a computation |
| Unresolved | Not decided by the evidence here |

One protein claim (F1 below) is in the class "empirically supported". It is a weak effect, and
conventional models do far better.

*Reproducible* means the same inputs and method give the same numbers. *Independently validated*
means someone else, or different data, confirmed the claim. Everything marked numerically verified
is reproducible. Nothing here has been independently validated.

## A. The backbone operator

| # | Claim | Class | Evidence | In the manuscript? |
|---|---|---|---|---|
| A1 | λⱼ scales as 1/a² and kₙ is unchanged under enlargement by a | Proved | [MATHEMATICS §3](MATHEMATICS.md#3-scale-covariance) | Yes. Say that it holds for every chain |
| A2 | The five backbones obey A1 to below 10⁻¹⁴ | Numerically verified | `manuscript_tables.json` | Yes, as an implementation check |
| A3 | Table 5 values | Numerically verified, two solvers | `manuscript_tables.json` | Yes, with the discrete recipe |
| A4 | Tables 2–4 (ellipses, torus knots, frame weights) | Numerically verified | `manuscript_tables.json` | Yes |
| A5 | min V ≤ λ₀ ≤ mean V | Proved | MATHEMATICS §4 | Useful addition |
| A6 | "The gap ratios vary with protein shape" (§11.4) | Numerically verified, but variation within one protein is as large | `controls.json` | Needs a caveat: see A7 |
| A7 | k₁ is a stable property of a protein | Falsified | 4LRV copies 159–5,899; 2PTL models 30–394; 0.1 Å noise | Add as a limitation |
| A8 | √λ₀ is stable across copies and models | Exploratory: 1.0% (4LRV), 7.5% (2PTL) | `controls.json` | Needs more proteins |
| A9 | The one-site-per-residue k₁ approximates a continuum value | Falsified for the cubic-spline interpolant | `controls.json`, `spline_refinement` | Add as a limitation |
| A10 | The spectrum depends on the order of residues, beyond their local bending | Unresolved: smallest p = 0.016 (1UBQ √λ₀) in ten tests, not significant after correction | `permutation_null` | Not yet |
| A11 | The spectrum determines the fold, handedness or knot type | Falsified | MATHEMATICS §4, `isospectral_folds` | Add as a limitation |
| A12 | The equal-frame weight 2/3 is the physically correct coupling | Conditional on the WCT postulate; weights change k₁ by up to 470× (1UBQ) | `frame_weights` | State as an assumption |
| A13 | √λ₀ corresponds to an energy or excitation of a protein | Unresolved: the theory gives no constant to convert it. No significant link to melting temperature after controls (r = 0.056, p = 0.055) | `benchmark/test_stability.json` | The manuscript already disclaims this |

## B. Topology

| # | Claim | Class | Evidence |
|---|---|---|---|
| B1 | 1J85, 2EFV and 3MLG are knotted (3₁) | Numerically verified; their PDB records also mention a knot | `topology.json` |
| B2 | 1XD3 is 5₂; 3KZK and 4LRV are 3₁; the other six structures are unknotted | Numerically verified; no external database checked | `topology.json` |
| B3 | 1Z3H is a trefoil and 1XD3 a figure-eight (`wct_results.csv`) | Falsified: computed 0₁ and 5₂ | `topology.json` |
| B4 | Knotted proteins have higher curvature energy per length | Exploratory: medians 0.0250 and 0.0151, exact p = 0.093, 6 against 6 | `topology.json` |
| B5 | "Unknotted proteins relax to lowest bands; knotted proteins remain trapped in higher bands" (WCT equation list) | Falsified as stated: energy rises in all five runs, and the "relaxation" is a smoothing filter | `legacy_audit.json` |

## C. Synthetic knots and particle analogies

| # | Claim | Class | Evidence |
|---|---|---|---|
| C1 | "Mass hierarchy confirmed": more complex knots have more curvature energy | Falsified: the curve labelled 5₂ is an unknot with the highest energy, 38.93, and was left out of the summary table | `legacy_audit.json` |
| C2 | The energies form a discrete mass spectrum | Falsified: ∫κ² ds scales as 1/size, so any ratio is available by resizing | `legacy_audit.json`; issue [#19](https://github.com/rickyjreyes/protein-folding/issues/19) |
| C3 | Knots are stable under the curvature flow | Unresolved: the flows hardly move the curve, or not at all | `legacy_audit.json`; Lean proof for `wct_topology_flow.py` |
| C4 | Three dimensions are singled out by closure | Falsified for the statistic used | Lean: `square_closes_in_dim_three_and_four` |
| C5 | Hopf-link tests show linking | Mixed: `hopf_link` gives −1.000; `hopf_link_torus` curves intersect; the link in `knot_invariants.py` is unlinked | `legacy_audit.json` |
| C6 | Confinement forces chirality | Not supported: mean 5.5 × 10⁻⁶ ± 4.9 × 10⁻⁴ | [LEGACY_SCRIPTS](LEGACY_SCRIPTS.md) |
| C7 | Trefoil, figure-eight and links correspond to electron, muon and hadrons | Unresolved analogy; the corrected WCT equation list also marks it open | none |
| C8 | The derivation chain in `proof/` is "proved" or "closed" | Falsified by its own output: muon 0.00 MeV, tau 0.03 MeV | [LEGACY_SCRIPTS](LEGACY_SCRIPTS.md) |

## D. The 74-curve study

| # | Claim | Class | Evidence |
|---|---|---|---|
| D1 | The 74 entries are proteins | Falsified: all are generated curves (ALPHA_, BETA_, RANDOM_ …) | `legacy_audit.json` |
| D2 | Their mass proxy has discrete levels | Not supported: a single-peaked distribution yields two or more fitted components in 40 of 40 trials | `legacy_audit.json` |
| D3 | A Koide relation (Q = 2/3) appears | Falsified for this data: Q = 0.36, and version 2 of the study rejects it | `wct_protein_analysis_v2/` |

## E. Formal results

| # | Claim | Class |
|---|---|---|
| E1 | `wct_topology_flow.py` returns a zero gradient and does not evolve | Proved (Lean) |
| E2 | The turning-angle score is unchanged by embedding 3D in 4D | Proved (Lean) |
| E3 | Cα dihedrals: rotation invariance, sign change under reflection | Proved (Lean) |
| E4 | Knot invariants, energy minimisers, self-avoidance limits, contact-map nonuniqueness, spectral-loop descent, absence of a scale-free gap (issues #12, #13, #15, #16, #18, #19) | Unresolved: not formalised |

## F. Prediction of measured protein properties

Registered test on 593 held-out families. Full account:
[PROTEIN_STATISTICAL_SIGNIFICANCE.md](../PROTEIN_STATISTICAL_SIGNIFICANCE.md).

| # | Claim | Class | Evidence |
|---|---|---|---|
| F1 | (H⁻¹)ᵢᵢ correlates with Cα B-factors within a protein | Empirically supported, weak: ρ = 0.119 (0.101 to 0.137), only at one site per residue | `benchmark/test_primary.json` |
| F2 | It does so better than generic geometry | Unresolved: p = 0.0018 as registered, 0.07 with shared folds grouped | `test_primary.json`, `test_fold_groups.json` |
| F3 | It does so better than elastic networks or contact number | Falsified: lower by 0.43 to 0.47 | `test_primary.json` |
| F4 | It adds information to those models | Not supported: −0.005, p = 0.41 | `test_secondary.json` |
| F5 | The spectrum recognises folds better than helix content and size | Falsified: AUC 0.60 against 0.88 | `test_folds.json` |
| F6 | The WCT potential follows from an elastic chain | Conditional on motion along one frame direction; without that premise it cancels | [Derivation](../PROTEIN_PHYSICAL_OBSERVABLE_REPORT.md) |

## Suggested manuscript changes

These are suggestions for the author. The published preprint has not been altered.

1. In §11.4, say that k₁ in Table 5 is defined by the discrete recipe and is not reproducible
   between copies or models of one protein. Report k₁ with fewer digits or a range.
2. In §10.2, note that the scaling of an open Neumann chain follows from the algebra of the matrix
   (Proposition 1), since Theorem 2 covers closed curves.
3. Note that the spectrum is blind to dihedral signs, which strengthens the caution in §13.4.
4. Appendix C: the final `print` line loses its indentation at a page break. Point readers to
   `python scripts/reproduce.py manuscript --check`.
5. Consider adding the held-out B-factor result. Draft text:
   [PROTEIN_MANUSCRIPT_DISCUSSION.md](PROTEIN_MANUSCRIPT_DISCUSSION.md).
