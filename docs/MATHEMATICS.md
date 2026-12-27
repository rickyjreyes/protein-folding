# Mathematics and numerics

Statements are marked **general** (true for any curve or matrix) or **WCT** (an assumption of
the theory). Equation and table numbers refer to the manuscript,
[doi:10.5281/zenodo.25682647](https://doi.org/10.5281/zenodo.25682647).

## 1. Continuous operator

For a curve γ(s) with curvature κ > 0 and torsion τ,

$$H_\gamma = -\frac{d^2}{ds^2} + V, \qquad V = w_\kappa \kappa^2 + w_\tau \tau^2 .$$

The choice $w_\kappa = w_\tau = 2/3$ is the **WCT** equal-frame average: it is the mean of
|T′|² = κ², |N′|² = κ² + τ² and |B′|² = τ² over the Frenet frame, by the Frenet–Serret
equations. Alternatives (Table 4) are tangent only (1, 0), normal only (1, 1) and binormal only
(0, 1).

The geometric potential normally derived for a particle squeezed onto a curve is −κ²/4
(Jensen–Koppe, da Costa). It is attractive. The WCT term is repulsive, and is an additional
postulate, not a consequence of that derivation. For the five backbones the attractive operator
has a negative lowest eigenvalue (about −0.04 Å⁻²), so no real gap √λ₀ exists there.

## 2. Discretisation on a Cα chain

Input: atoms x₁ … xₙ of one contiguous segment (n ≥ 4).

| Quantity | Definition |
|---|---|
| Edges | eᵢ = xᵢ₊₁ − xᵢ, wᵢ = \|eᵢ\|, tᵢ = eᵢ/wᵢ, h = mean of wᵢ |
| Curvature at interior atom | angle(tᵢ, tᵢ₊₁) / mean(wᵢ, wᵢ₊₁) |
| Binormal | bᵢ = tᵢ × tᵢ₊₁, normalised |
| Torsion on interior edge | angle(bᵢ, bᵢ₊₁) / wᵢ₊₁, unsigned |
| Torsion at a site | mean of the two adjacent edges; end sites copy their only neighbour |
| Matrix | (Hu)ᵢ = (2uᵢ − uᵢ₋₁ − uᵢ₊₁)/h² + Vᵢuᵢ, with the missing neighbour's term dropped at each end (Neumann) |

There are n − 2 sites. Angles use `atan2(|a × b|, a·b)`, which is accurate at all angles.
A gap outside [1, 5] Å splits the chain and the longest piece is used.

Closed synthetic curves (Tables 2–4) use a Fourier representation with periodic boundary
conditions; see `wct_protein/curves.py`.

## 3. Scale covariance

**Proposition 1 (general, exact).** Replace every xᵢ by a·xᵢ with a > 0. Then H becomes H/a².

*Proof.* Directions tᵢ and bᵢ do not change, so neither do the angles. All lengths are
multiplied by a, so κᵢ, τᵢ and 1/h are multiplied by 1/a. V and 1/h² are therefore both
multiplied by 1/a². ∎

Hence λⱼ → λⱼ/a², √λⱼ → √λⱼ/a, and all gap ratios and kₙ are unchanged.

The manuscript's Theorem 2 proves the continuous statement for closed curves. The backbone is an
open, discrete chain, and Proposition 1 is the version that applies to it. It holds for random
walks as well as for proteins (`test_scale_covariance_holds_for_a_random_walk_too`), so observing
it on proteins tests the code and not the theory.

## 4. Other exact properties

**Proposition 2 (general).** H is unchanged by translation, rotation, reflection and reversal of
the chain (reversal reorders the sites). *Proof.* Lengths and unsigned angles are unchanged. ∎

**Proposition 3 (general).** min V ≤ λ₀ ≤ mean V. *Proof.* The kinetic part is positive
semidefinite, which gives the lower bound; the constant trial vector has zero kinetic energy,
which gives the upper one. ∎

So √λ₀ lies between the smallest and the root-mean-square local bending of the chain.

**Proposition 4 (general, no reconstruction).** A chain of n atoms with no dihedral equal to 0 or
π has the same H as the 2ⁿ⁻³ chains obtained by independently reversing the signs of its dihedral
angles. *Proof.* A chain is fixed, up to rigid motion, by its edge lengths, bond angles and
dihedrals. H depends on the first two and on |dihedral| only. ∎

The overall mirror image is one of these chains. The others are different folds. The spectrum
therefore cannot determine a structure, its handedness or its knot type. `results/controls.json`
(`isospectral_folds`) gives concrete cases: 31 single reversals of 1J85 (computed type 3₁) keep
all Cα pairs three or more residues apart beyond 3.5 Å, and six of the results are unknotted. This is a
Cα-level statement; whether an all-atom model could adopt those folds was not tested.

**Conditioning of k₁ (general).** With r = √λ₁/√λ₀, k₁ = 2π/ln r, so

$$\frac{\delta k_1}{k_1} = -\frac{1}{\ln r}\,\frac{\delta r}{r} = -\frac{k_1}{2\pi}\,\frac{\delta r}{r} .$$

At k₁ ≈ 135 a 1% error in the ratio becomes an error of about 20%. This is why k₁ is unstable
while √λ₀ is not.

## 5. Numerical verification

| Check | Result | Where |
|---|---|---|
| Circle, exact gaps √(2/3), √(5/3), √(5/3) | error 3 × 10⁻⁷ at N = 2048 | `results/manuscript_tables.json` |
| Helix κ and τ against closed forms | second-order convergence (factor 4 per halving) | `tests/test_backbone_spectrum.py` |
| Helix spectrum against V + (πj/L)² | within 0.2% at 1,200 points | same |
| Constant potential against the exact matrix eigenvalues | 10⁻⁷ | same |
| Second solver: law of cosines, signed dihedrals, dense GᵀG + V | relative difference < 5 × 10⁻¹⁵ | both |
| 10× enlargement of five backbones | relative error < 10⁻¹⁴ | both |
| Translation, rotation, reflection, reversal, 0.1× and 10× | relative error < 10⁻¹² | both |
| Torus knots T(2,3), T(3,4), N = 256 to 2048 | k₁ converges to 24.97 | `results/manuscript_tables.json` |

![Mesh refinement: torus knots converge, backbones leave the per-residue value](../figures/refinement.png)

A backbone at one site per residue is not a converged approximation of a smooth curve. Putting
the same operator on a cubic spline through the atoms and refining gives k₁ values that differ
from Table 5 by factors of 0.5 to 24. The Table 5 numbers are defined by the discrete recipe
in section 2 and should be quoted with it.

## 6. Knot types

`wct_protein/knots.py` reduces a closed polygon without letting edges cross
(Koniaris–Muthukumar), then evaluates the Alexander polynomial exactly in integers at t = −1 and
t = 2 (odd part, since the polynomial is defined up to powers of t). The pair separates all prime knots of up to six crossings but is not a
complete invariant: a match means "consistent with". Open chains are closed 50 times through
random points on a distant sphere, and the share of each type is reported.

## 7. Formal proofs

`lean/` holds Lean 4 proofs, using Mathlib, about the *historical* scripts, not about the
operator above. The main ones:

- the "gradient" in `wct_topology_flow.py` is identically zero, so its evolution is the identity;
- the turning-angle statistic in `wct_dimensional_locking.py` does not change when a 3D curve is
  placed in 4D, so it cannot show that three dimensions are special;
- the Cα dihedral used in `wct_pdb_transport.py` is translation and rotation invariant and changes
  sign under reflection, and the chain's "closed" test is a convention, not a holonomy.

See [lean/FLOW_TRANSPORT_DIHEDRAL_LEDGER.md](../lean/FLOW_TRANSPORT_DIHEDRAL_LEDGER.md).
Propositions 1–4 are proved above on paper, not in Lean.
