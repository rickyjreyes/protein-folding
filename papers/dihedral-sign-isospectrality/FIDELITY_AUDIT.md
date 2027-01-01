# Theorem-fidelity audit: dihedral-sign isospectrality manuscript

Audited manuscript: [main.tex](main.tex) and [main.pdf](main.pdf), as added by draft PR 29 (head `b1f6c0aea6061f1711d353833565018ed4c54012`). This audit changes neither file.

- LaTeX SHA-256 `3489cbdca502ce092cef1d0e6705df8032f2ac21e0e1b5b2238b6a1718efe1d9`, PDF SHA-256 `9cd3e9a0b099b9d2f9105f0330c70ee9b445a0a815c44389098ab6634c224120`; both equal the values in [README.md](README.md). The PDF has 3 pages.
- Source of truth, at public commit `cbf3bebf58fb8be54ac8c0025ae4a41029fab559`:
  - the analytic statement: `docs/MATHEMATICS.md`, Proposition 4;
  - the recorded numbers: `results/controls.json`, key `isospectral_folds`;
  - the code that produced them: `wct_protein/controls.py` (`flip_torsion_signs`, `isospectral_folds`) and `wct_protein/backbone.py`;
  - the related Lean declarations below.
- Verification receipt reused: [CI run 52098001518](https://github.com/rickyjreyes/protein-folding/actions/runs/52098001518) at `cbf3bebf`, success. Its jobs `lean`, `python (3.11, requirements-lock.txt)`, `python (3.13, requirements.txt)` and `citation` all succeeded. No Lean build and no numerical run were repeated.

## Statement types

| Manuscript item | Type | Verification |
|---|---|---|
| Proposition 1 (exact sign ambiguity) | analytic theorem about the discrete operator | paper proof (`docs/MATHEMATICS.md`, Proposition 4); **not Lean-formalized** |
| Table 1 and the 1J85 knot-class counts | recorded numerical results | `results/controls.json` at `cbf3bebf`; regression in `tests/test_backbone_spectrum.py` (flip reconstruction) |
| Section 5 (orthogonal symmetry of the pseudo-dihedral proxy) | Lean theorems about the historical proxy, not about H | kernel-checked (CI `lean` job) |

Classification (A–E): **C**. An exact but model-specific non-identifiability result for one discrete open-chain operator, with numerical illustrations. It is not a continuum theorem. It does not certify closed-knot isotopy, and it does not address the Schiffer problem. The manuscript says all of this explicitly.

## Proposition 1 against `docs/MATHEMATICS.md`, Proposition 4

Original (verbatim): "**Proposition 4 (general, no reconstruction).** A chain of n atoms with no dihedral equal to 0 or π has the same H as the 2ⁿ⁻³ chains obtained by independently reversing the signs of its dihedral angles. *Proof.* A chain is fixed, up to rigid motion, by its edge lengths, bond angles and dihedrals. H depends on the first two and on |dihedral| only. ∎"

| Original hypothesis | Manuscript | Comparison |
|---|---|---|
| chain of n atoms (§2: n ≥ 4, one contiguous segment) | ordered open chain, n ≥ 4, nonzero edges | identical |
| dihedrals defined (§2 normalises binormals bᵢ = tᵢ × tᵢ₊₁) | "noncollinear consecutive bonds", "bond angles nondegenerate" | identical; this makes explicit the condition under which §2 defines the binormals and dihedrals. No new assumption is added |
| no dihedral equal to 0 or π | magnitude strictly between 0 and π | identical (dihedrals taken in (−π, π]) |

| Original conclusion | Manuscript | Comparison |
|---|---|---|
| same H | same matrix H, hence the same eigenvalues, multiplicities and mode gaps | identical (exact matrix equality) |
| 2ⁿ⁻³ chains | 2ⁿ⁻³ sign assignments relative to a fixed oriented initial frame | identical, with the frame convention made explicit |
| "The overall mirror image is one of these chains. The others are different folds." (remark after the proof) | "simultaneous reversal corresponds to a mirror image"; assignments are distinct with a fixed initial frame | see the recorded consequence below |

**Operator definition.** The manuscript gives the Neumann matrix diagonal as h⁻² at the two end sites. This matches `backbone.tridiagonal` (`d[[0, -1]] -= 1 / h**2`). The phrase in `docs/MATHEMATICS.md` §2, "the missing neighbour's term dropped", is less explicit, and the code is authoritative. `h = Σwᵢ/(n−1)` matches `sum(w)/len(w)`, and the curvature and torsion definitions match §2.

**Recorded consequence not stated in the manuscript (protocol item 8).** The original remark "the others are different folds" can be made exact with the Lean declarations already cited in Section 5:
- `dihedralXY_translate` and `dihedralAngle_rotation`: proper rigid motions preserve every dihedral.
- `dihedralAngle_reflection`: improper motions negate every dihedral not equal to π.

The Lean angle is the regularised proxy. `regularizeUnit_eq_smul` shows that the regulariser is a positive rescaling. On chains where `validNormals` holds, the proxy therefore equals the geometric dihedral: rescaling both atan2 arguments by the same positive factor leaves the angle unchanged. This identification is a paper step.

Together these give the following. For sign vectors σ ≠ σ′, the chains x^σ and x^σ′ are never related by a proper rigid motion. They are related by an improper motion exactly when σ′ = −σ. Up to all isometries, the 2ⁿ⁻³ chains therefore form 2ⁿ⁻⁴ classes. This precise reading uses only existing statements, but the manuscript does not state it. **For author decision:** state it in a revision, labelled "paper proof using Lean lemmas". It is not added here.

## Numerical record (Table 1 and text) against `results/controls.json`

| Key (per structure) | 1CRN | 1UBQ | 1J85 | Manuscript |
|---|---|---|---|---|
| `single_flips` | 43 | 73 | 153 | identical |
| `clash_free_folds` | 19 | 32 | 31 | identical ("Retained") |
| `max_relative_gap_change_roundoff` | 4.440892098500626e-16 | 1.1102230246251565e-15 | 8.881784197001252e-16 | identical, rounded to 3 significant figures |
| `distance_rmsd_median_angstrom` | 2.6983034048057135 | 2.3364719182971267 | 7.178861292912021 | identical, rounded to 3 decimals |
| `distance_rmsd_max_angstrom` | 13.433278887167708 | 9.838996318223549 | 13.172482147183057 | not reported (omitted; minor) |
| `original_modal_type` | 0_1 | 0_1 | 3_1 | 1J85 only |
| `clash_free_modal_types` | {0_1: 19} | {0_1: 32} | {3_1: 25, 0_1: 6} | 1J85 only; for 1CRN and 1UBQ every retained fold keeps modal type 0_1 (not reported) |

**Wording to correct (for author decision).** Section 4 says the control "compares all mode gaps to the reference". The code (`isospectral_folds` → `backbone.spectrum(x)` with default `k = 2`) compares the **two lowest** gaps √λ₀ and √λ₁. Proposition 1 gives equality of all eigenvalues analytically, but the recorded numerical check covers two. Suggested text: "compares the two lowest mode gaps". The maximum in the table is taken over **all** single flips, not only the retained folds. The caption is consistent with that, but it could say so explicitly.

The knot classes are modal types over 8 random closures with seed 0 (`knots.closure_distribution(y, 8, seed=0)`). The manuscript states this correctly, together with the limits of the two-point Alexander test.

## Related Lean declarations (Section 5), verbatim at `cbf3bebf`

`lean/ProteinProofs/DihedralSymmetry.lean`, lines 135–138, 157–159, 169–172; `lean/ProteinProofs/PDBDihedralTransport.lean`, lines 44–46:

```lean
theorem dihedralXY_orth {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (p : Configuration n)
    (i j k l : Fin n) :
    dihedralXY (act Q p) i j k l =
      ((dihedralXY p i j k l).1, Q.det * (dihedralXY p i j k l).2)

theorem dihedralAngle_rotation {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (hdet : Q.det = 1)
    (p : Configuration n) (i j k l : Fin n) :
    dihedralAngle (act Q p) i j k l = dihedralAngle p i j k l

theorem dihedralAngle_reflection {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (hdet : Q.det = -1)
    (p : Configuration n) (i j k l : Fin n) :
    dihedralAngle (act Q p) i j k l =
      if dihedralAngle p i j k l = π then π else -dihedralAngle p i j k l

theorem dihedralXY_translate {n : ℕ} (p : Configuration n)
    (t : Point3) (i j k l : Fin n) :
    dihedralXY (translate p t) i j k l = dihedralXY p i j k l
```

Definitions used (`PDBDihedralTransport.lean`, lines 24–41):

```lean
noncomputable def regularizeUnit (v : Point3) : Point3 :=
  fun a => v a / (norm3 v + (1 / 100000000 : ℝ))

noncomputable def dihedralXY {n : ℕ}
    (p : Configuration n) (i j k l : Fin n) : ℝ × ℝ :=
  let b1 := regularizeUnit (difference p j i)
  let b2 := regularizeUnit (difference p k j)
  let b3 := regularizeUnit (difference p l k)
  let n1 := regularizeUnit (cross3 b1 b2)
  let n2 := regularizeUnit (cross3 b2 b3)
  (inner3 n1 n2, inner3 (cross3 n1 b2) n2)
```

| Lean | Manuscript, Section 5 | Comparison |
|---|---|---|
| `IsOrthogonal Q` (Qᵀ Q = 1) | Q orthogonal | identical |
| `(X, Y) ↦ (X, det Q · Y)` | same | identical |
| `det Q = 1` ⇒ angle unchanged | same | identical |
| `det Q = −1` ⇒ angle negated, except π ↦ π | same | identical |
| translation leaves (X, Y) unchanged | same | identical |

The manuscript says correctly that these declarations do not formalize Proposition 1, reconstruction existence, equality of eigenvalues, or any knot classification.

## Other Lean modules not used

`TopologyFlowStationarity`, `DimensionalTransportCounterexample`, `RigidTranslationNullDerivative` and `TurningClosureFixtures` concern other historical scripts (`lean/FLOW_TRANSPORT_DIHEDRAL_LEDGER.md`). They do not bear on Proposition 1, so omitting them is justified. The degeneracy results in `DihedralSymmetry` (`degenerate_bond_convention`, `approach_plus`, `approach_minus`, `uChain_window_passes_but_open`) explain why Proposition 1 excludes degenerate bonds. The manuscript could cite them in one sentence, but they are not needed.

## Literature and duplication

- The mechanism is that the operator depends only on edge lengths, bond angles and |dihedral|. This is a different phenomenon from isospectral but non-congruent domains in the sense of Kac (Amer. Math. Monthly 73 (1966) 1–23) and Gordon, Webb and Wolpert (Invent. Math. 110 (1992) 1–22), where distinct geometries share a spectrum without any such insensitivity. The manuscript makes no claim in that direction.
- The reconstruction from internal coordinates is the standard natural-extension (NeRF) construction (Parsons et al., J. Comput. Chem. 26 (2005) 1063–1068), implemented by `flip_torsion_signs`.
- Duplication:
  - `docs/RESULTS_INVENTORY.md` A11 records "Add as a limitation", so the result is not yet in the WCT preprint (doi:10.5281/zenodo.25682647).
  - PR 29 is the only manuscript for it. This audit adds no second manuscript.
  - PR 28 (predictive flexibility test) does not overlap.

## Editorial notes (no mathematical effect)

- The preamble defines unused macros from another project (`\SAT`, `\Ptm`, `\NPtm`, `\ord`, `\degp`, `\len`, `\ft`). They could be removed.
- AI provenance: the PR 29 manuscript asks the author to confirm the original model roles. This audit was prepared on 1 January 2027 with Anthropic Claude, used through Claude Code. It compared the manuscript with the source files, JSON record, code and Lean declarations listed above. No file of PR 29 was changed, and no new mathematics, computation or Lean proof was added.

## Consolidation follow-up

The manuscript correction above was applied during consolidation: the control compares the two lowest mode gaps, and the table caption now identifies the maximum as taken over every single flip. The original audit hashes identify the audited snapshot; see the updated README for the revised source and PDF hashes. The exact operator identity and theorem statements are unchanged.
