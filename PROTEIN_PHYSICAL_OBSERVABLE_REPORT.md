# Which measurable quantity can the WCT backbone operator predict?

**Answer.** The manuscript supplies no frequency or energy for a protein, so √λ cannot be compared
with one. With one added premise, the operator does predict a *pattern*: which residues of a chain
move most. That pattern can be tested against crystallographic B-factors without any fitted number.

The test is in [PROTEIN_STATISTICAL_SIGNIFICANCE.md](PROTEIN_STATISTICAL_SIGNIFICANCE.md). The
prediction is real but weak (ρ = 0.12), and conventional models are far better (ρ ≈ 0.58).

## 1. What is missing for an energy or a frequency

H = −d²/ds² + ⅔(κ² + τ²) has units of Å⁻². Turning λ into something measurable needs a constant:

| Target | Relation | Constant needed | Given by the manuscript? |
|---|---|---|---|
| Vibration frequency | ω² = (K/μ) λ | tension K (N), mass per length μ | No |
| Relaxation rate | Γ = (K/ζ) λ | K, friction per length ζ | No |
| Energy level | E = (ħ²/2m) λ | an effective mass m | No |

The manuscript says the same: the operator is "a specified coarse structural proxy, not a molecular
force field" (§10.2). k₁ is a ratio of logarithms of gaps. It has no unit, but no derivation links it
to a measurement, and it changes strongly between copies of one protein
([V2](docs/VALIDATION.md)).

## 2. A derivation that gives a testable pattern

Let the chain carry a displacement **u**(s) with the simplest elastic energy

  E = (K/2) ∫ |∂ₛ**u**|² ds.

**Premise (added here, not in the manuscript):** the displacement points along one direction of the
moving Frenet frame, **u** = q(s) **e**(s). Because **e** has unit length, **e**·**e**′ = 0 and

  E = (K/2) ∫ (q′² + |**e**′|² q²) ds.

The Frenet–Serret equations give the extra term for each direction:

| Direction | \|**e**′\|² |
|---|---|
| Tangent | κ² |
| Normal | κ² + τ² |
| Binormal | τ² |
| **Average of the three** | **⅔(κ² + τ²)** |

The average is exactly the WCT potential. At thermal equilibrium the energy E gives

  ⟨q(s)²⟩ = (k_BT/K) (H⁻¹)(s, s).

A B-factor is 8π²⟨u²⟩/3, so within one chain the B-factor should rise with (H⁻¹)ᵢᵢ. K and T multiply
every residue equally and drop out of a rank correlation.

## 3. Three obstructions

**The potential comes from dropped terms.** If all three frame components are kept with their
coupling, the frame is only a change of coordinates. The energy is then that of a free chain and does
not depend on shape at all. So the shape dependence of H comes entirely from forbidding motion to
turn from one frame direction into another. That restriction is an assumption, and nothing measured
supports it. The free chain is used as a comparator for this reason.

**It cannot see handedness or contacts.** H depends on κ, |τ| and the spacing only. Reversing any set
of dihedral signs leaves it unchanged (2ⁿ⁻³ chains per protein). On the test proteins, random
reversals changed the WCT prediction by less than 10⁻¹⁴, while the Gaussian-network prediction kept a
correlation of only 0.11 with its original. Proteins with very different contacts must therefore get
the same WCT prediction.

**It is almost local.** (H⁻¹)ᵢⱼ falls off within 0.65 residues on average, because ⅔(κ² + τ²) is large
compared with 1/h². Five neighbouring values of the potential reproduce 99.3% of the variance of the
logarithm of the profile. The operator adds almost nothing to the potential itself: 0.119 against
0.113 for −V alone.

The same locality fixes the size dependence. The lowest gap scales as N^(−0.069 ± 0.007), nearly
constant, while the lowest Gaussian-network mode scales as N^(−0.35 ± 0.03). Measured collective
modes of proteins of different size could tell these apart.

## 4. Would more fields help?

| Extension | Needed? | Result |
|---|---|---|
| Signed twist, ∂ₛ → ∂ₛ − iτ | No use on an open chain | A phase change removes it exactly. It could matter only for a closed ring |
| All three frame components | Principled | Becomes the shape-blind free chain |
| Contacts between distant residues | **Yes** | Required to tell apart chains with the same κ and \|τ\| |
| Contacts plus a WCT on-site term | Tested (S2) | Slightly **worse** than contacts alone: −0.004, p = 3 × 10⁻⁵ |

Contacts are mathematically necessary for telling folds apart. In the one extension tested here, the
WCT term did not improve on them.

## 5. Which endpoints can be tested

| Endpoint | Status |
|---|---|
| B-factor profile | Tested, primary |
| Variation between crystal structures of one protein | Tested (S4) |
| Fold similarity | Tested (S5) |
| Melting temperature | Tested (S6), with no derived link: exploratory in meaning |
| Vibration frequencies | Not testable: no constant K, and no per-protein data set found |
| Folding and unfolding rates | Not tested: no curated table could be reached |

## Checks

Sections 2 to 4 are checked numerically in `tests/test_benchmark.py`. The predictors are in
`wct_protein/predictive.py`.
