# Statistical significance of the protein predictions

**Outcome: the registered acceptance criterion was not met.** On 593 held-out protein families the
WCT operator predicts B-factors better than chance and slightly better than generic geometry. It is
far worse than conventional models and adds nothing detectable once they are known.

Plan: [PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md](PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md).
Numbers: `results/benchmark/test_*.json`.

![Mean correlation with B-factors for each model](figures/benchmark_predictors.png)

## Primary hypotheses

ρ is the Spearman correlation within a protein, averaged over families. Global p is Holm-corrected
over all nine registered tests.

| | Effect (95% interval) | Cohen's d | Local p | Local σ | Global p | Global σ | Decision |
|---|---|---:|---:|---:|---:|---:|---|
| **H1** WCT above zero | ρ = 0.119 (0.101 to 0.137) | 0.52 | 4 × 10⁻³³ | 11.9 | 4 × 10⁻³² | 11.7 | Pass |
| **H2** WCT above generic geometry | +0.039 (0.013 to 0.065) | 0.12 | 0.0018 | 2.9 | 0.011 | 2.3 | Pass, but fragile |
| **H3** WCT above conventional models | −0.457 (−0.477 to −0.437) | −1.8 | 1.0 | none | 1.0 | none | **Fail** |

The large σ for H1 reflects 593 families, not a strong effect: ρ = 0.12 corresponds to about 1.4%
of the rank variance.

H2 is decided by its hardest comparator, the free chain. The others: attractive potential +0.019
(p = 8 × 10⁻⁵), torsion only +0.016 (p = 5 × 10⁻¹³).
H3 is decided by the Gaussian network. Against the anisotropic network the difference is −0.473, and
against contact number −0.430.

### Why H2 is fragile

- **Shared folds.** When families with a common fold are resampled together (491 groups), the margin
  over the free chain falls to +0.021 (−0.006 to 0.049), p = 0.07. Only pairs within 5% in length were
  compared, so some shared folds are missed.
- **Development data.** The same contrast was −0.005 there.
- **Mesh.** With 8 mesh points per residue, WCT is 0.066 *below* the free chain (post hoc).

## Secondary tests

| | Test | Effect (95% interval) | Local p | Local σ | Global p | Reading |
|---|---|---|---:|---:|---:|---|
| S1 | Information beyond conventional predictors | −0.005 (−0.017 to 0.007) | 0.41 | 0.8 | 1.0 | None detected |
| S2 | WCT term added to a contact network | −0.004 (−0.006 to −0.002) | 3 × 10⁻⁵ | 4.2 | 2 × 10⁻⁴ | Significantly **worse** |
| S3 | WCT added to a learned model | +0.0003 (0.0000 to 0.0005) | 0.014 | 2.2 | 0.07 | Not significant, negligible |
| S4 | Variation between crystal structures, 54 families | ρ = 0.087 (0.041 to 0.130) | 2 × 10⁻⁴ | 3.6 | 0.001 | Above chance; Gaussian network 0.54 |
| S5 | Fold recognition: difference in AUC | −0.27 (−0.38 to −0.16) | 1.0 | none | 1.0 | **Fail**: 0.60 against 0.88 for helix content and size |
| S6 | Melting temperature, 1,206 proteins | r = 0.056 (−0.001 to 0.112) | 0.055 | 1.9 | 0.22 | Inconclusive |

- In S1 the conventional **attractive** potential −κ²/4 did keep a small signal: +0.035
  (0.026 to 0.044). The WCT sign and form did not.
- In S6, √λ₀ alone correlates with melting temperature at 0.11 (p = 10⁻⁴), but chain length alone
  does better in size (−0.16), and little is left after the registered controls.

## Robustness

![WCT signal under changes of method](figures/benchmark_robustness.png)

| Change | ρ |
|---|---:|
| As registered | 0.119 |
| Coordinate noise 0.1 Å / 0.3 Å | 0.118 / 0.113 |
| Fixed instead of free ends | 0.107 |
| Five residues removed at each end | 0.114 |
| Potential alone, no operator | 0.113 |
| Potential shuffled along the chain | 0.006 |
| **Spline, 4 points per residue** | **−0.017** |
| **Spline, 8 points per residue** | **0.015** |

The signal depends on taking one site per residue. It is a property of the Cα recipe, not of the
continuous equation applied to a smooth curve through the atoms.

Between crystal structures of the same protein, the WCT profile repeats at 0.98 and the B-factors
at 0.83. Neither instability explains the low score.

## Calibration

- H1 applied to 200 circularly shifted data sets gives a false-positive rate of 3% at the 5% level.
- The shifted mean is 0.000 with a standard deviation of 0.005. The observed 0.119 is 22 of these
  standard deviations away.
- The single shifted draw listed in the robustness file came out at −0.020 (p = 8 × 10⁻⁴). A second set
  of 400 draws centred on zero, with extremes of ±0.018. This looks like an unlikely draw.

## Power

Smallest difference in ρ detectable with 80% power at 0.05, from the test-set scatter: H1 0.023;
free chain 0.033; attractive 0.012; torsion only 0.006; Gaussian network 0.026. H3 did not fail for
lack of data. Power is limited for S4 (54 families, about 0.06) and S6 (a correlation of about 0.08).

## Post hoc checks

Chosen after the test data were opened, so these suggest and do not confirm.

- **The inputs hold more than the formula uses.** A model trained on the development set, given only
  κ, |τ| and distance from the ends, reaches ρ = 0.45 (0.43 to 0.46). WCT reaches 0.12 from the same
  geometry. The learned model still falls 0.13 short of the Gaussian network.
- **The weights are not singled out.** (⅔, ⅔) gives 0.119 and (1, 1) gives 0.118. Among
  curvature-to-torsion mixtures the best is within 0.001 of equal weights, on a broad plateau.
- **Not only secondary structure.** With helix and strand indicators held fixed, 0.088 remains.

## No p-value given

Scale covariance, the 20 reproduced table values and the dihedral-sign invariance are identities or
recomputations. There is no random hypothesis to test, so they get no p-value.
