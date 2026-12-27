# Empirical validation audit

Every result that touches data, with what it can and cannot support. Numbers are in `results/`
and are recomputed by `python scripts/reproduce.py --check`.

**Test types.** *Exploratory*: looked at freely. *Retrospective*: analysed after the outcome was
known. *Holdout*: tested on data set aside in advance. *Prospective*: predicted before the data
existed. **There are no holdout or prospective tests in this repository.**

## V1. Scale covariance of five backbones

| | |
|---|---|
| Data | 1CRN, 1UBQ, 1J85, 1Z3H, 1XD3, chain A |
| Prediction | Gaps scale as 1/a; k₁ unchanged |
| Parameters | Weights 2/3 fixed by the WCT assumption; factor 10 chosen by the author; chain-break rule 1–5 Å |
| Baseline | A random walk obeys the same rule |
| Accuracy | Relative error < 10⁻¹⁴ |
| Significance | Not applicable: the result is an algebraic identity |
| Type | Consistency check |
| Limitation | Cannot distinguish WCT from any other model with inverse-square terms |

## V2. Stability of k₁ and √λ₀

| | |
|---|---|
| Data | Nine 72-residue copies in 4LRV; copies in 1Z3H, 1XD3, 3MLG; 21 models of 2PTL; Gaussian noise of 0.05, 0.1 and 0.3 Å (400 draws each) |
| Prediction | A property of the protein should agree between its copies |
| Baseline | Range across different proteins: k₁ from 25 to 140 in Table 5 |
| Result | k₁: 159–5,899 (4LRV), 30–394 (2PTL). √λ₀: spread 1.0% and 7.5% |
| Type | Retrospective, exploratory |
| Limitation | NMR models are not independent samples. The 1Z3H copies have different segment lengths (528 and 366), so their difference is not only noise. Noise is independent per atom, which overstates local distortion |

## V3. Sequence-order permutation test

| | |
|---|---|
| Data | The five backbones |
| Prediction | If the order of local bending matters, observed values differ from shuffled ones |
| Baseline | 2,000 shuffles of the site potential per structure |
| Result | Two-sided p for √λ₀: 0.898, 0.016, 0.182, 0.342, 0.903. For k₁: 0.583, 0.064, 0.150, 0.845, 0.807 |
| Significance | Smallest p 0.016; × 10 tests = 0.16. Not significant |
| Type | Retrospective, exploratory |
| Limitation | Five structures give little power. The 1UBQ signal comes from its flexible C-terminal tail: the lowest mode peaks at residue 75, and trimming two residues per end moves √λ₀ from 0.287 to 0.370. Shuffling also destroys ordinary secondary-structure correlation, so a low p would not by itself favour WCT |

![Observed lowest gaps against shuffled chains](../figures/permutation_null.png)

## V4. Knot types

| | |
|---|---|
| Data | Chain A of all twelve structures |
| Prediction | Labels given in the historical scripts |
| Result | 1Z3H (trefoil) and 1XD3 (figure-eight) are mislabelled; 1J85, 1CRN and 1UBQ are correct. In `wct_knotted_proteins.py`, 3KZK (6₁) is also mislabelled: computed 3₁ |
| Accuracy | Modal share 68–100% over 50 closures |
| External check | PDB records of 1J85, 2EFV and 3MLG mention a knot. KnotProt could not be reached when this was run |
| Limitation | Five structures have chain breaks bridged by straight lines (1Z3H, 2GUF, 3KZK, 3MLG, 4LRV), which can change the type |

## V5. Curvature energy per length, knotted against unknotted

| | |
|---|---|
| Data | Twelve structures, chain A, longest segment, 6 knotted and 6 not (computed types) |
| Prediction | Knotted chains stay at higher energy |
| Result | Medians 0.0250 and 0.0151; exact rank test p = 0.093 |
| Type | Retrospective, exploratory |
| Limitation | Structures were not matched for length, fold or resolution. The "evolved" energy depends on a hand-chosen step count and time step. The original `wct_results.csv` also merged all chains of a file and used wrong labels |

## V6. Historical protein energies (`wct_results.csv`)

| | |
|---|---|
| Data | Five structures, all chains concatenated |
| Result | Reproduced to 3 × 10⁻¹¹. Energy rises during "relaxation" in all five |
| Type | Exploratory |
| Status | Superseded. Do not cite for a knotted–unknotted difference |

## V7. Synthetic knot energies

| | |
|---|---|
| Data | Five generated curves of unequal size |
| Prediction | Energy increases with knot complexity |
| Result | 1.26, 2.86, 4.99, 7.37 for 0₁, 3₁, 4₁, 5₁; 38.93 for the curve labelled 5₂, which is an unknot |
| Limitation | ∫κ² ds depends on the chosen size and shape of each curve, not only on its knot type |

![Historical energies with computed knot types](../figures/legacy_knot_energies.png)

## V8. The 74 synthetic curves

| | |
|---|---|
| Data | 74 generated curves, unseeded; 68 pass the study's own filter |
| Prediction | Discrete levels; Koide Q = 2/3 |
| Baseline | 40 samples from one lognormal distribution of the same size, mean and spread |
| Result | The fit finds five components in the data, and between two and eight in every baseline sample |
| Status | Not evidence of discreteness, and not about proteins |
| Limitation | The generator has no seed, so the curves cannot be regenerated. Component counts vary with the scikit-learn version and are not compared in CI |

## V9. Dihedral transport (`wct_pdb_transport.py`)

| | |
|---|---|
| Data | 1UBQ |
| Result | 2 "closed" segments, against a random mean of 3.96; random chains pass in 91.6% of trials |
| Status | No sign of protein specificity |
| Limitation | Random chains here are unseeded; numbers come from one CPU run |

## V10. Held-out B-factor test

| | |
|---|---|
| Data | 593 protein families, chosen by rule, separate from 149 development families |
| Registered first | Yes, with one correction: [protocol](../PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md) |
| Result | WCT ρ = 0.119; Gaussian network 0.576. Acceptance criterion not met |
| Verdict | A weak real signal, no use beyond conventional models |

Details: [PROTEIN_STATISTICAL_SIGNIFICANCE.md](../PROTEIN_STATISTICAL_SIGNIFICANCE.md).

## What a real test would need

V10 is the first test built to this list.

1. A measured target, for example crystallographic B-factors, NMR order parameters or normal-mode
   frequencies, chosen before any calculation.
2. A set of proteins picked by rule and filtered for sequence similarity, with matched pairs for
   any knotted–unknotted comparison.
3. Baselines: mean curvature, chain length, secondary-structure content, and an elastic network
   model.
4. One pre-registered statistic with an error bar, and a holdout set opened once.

Issue [#2](https://github.com/rickyjreyes/protein-folding/issues/2) tracks this.
