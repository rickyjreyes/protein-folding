import ProteinProofs.PDBDihedralTransport
import ProteinProofs.TurningClosureFixtures

/-!
# Rigid-motion behaviour, degeneracies and open-window "closure" of the PDB dihedral proxy (#20)

Source: `wct_pdb_transport.py::dihedral_angles` (regularised normals, `arctan2(y, x)` with
`x = n1·n2`, `y = (n1 × b2)·n2`) and `dihedral_transport_closes`
(`abs(mod(sum(phis), 2π)) < TOL`, `TOL = 0.35`), applied to sliding open windows by
`count_coherent_segments`.

`atan2` is modelled by `Complex.arg (x + i y)`, which agrees with `numpy.arctan2` on all real
inputs except signed zeros (`arctan2(-0., -1.) = -π`; real arithmetic has no `-0`), including the
conventions `arctan2(0, 0) = 0` and `arctan2(0, x<0) = π`.

## Main results

* `dihedralXY_orth`: for every orthogonal `Q` (`Qᵀ Q = 1`), rotating/reflecting the chain maps
  the pair passed to `arctan2` from `(x, y)` to `(x, det Q · y)` — exactly, including the
  `1e-8` regularisers (they depend only on norms).
* `dihedralAngle_rotation`: proper rigid motions (`det Q = 1`) leave every dihedral unchanged
  (with `PDBDihedralTransport.dihedralXY_translate` for translations).
* `dihedralAngle_reflection`, `reflZ_orthogonal`, `reflZ_det`: improper motions negate every
  dihedral, except on the branch cut, where `π ↦ π` (consistent with `−π ≡ π (mod 2π)`).
* `degenerate_bond_convention`: a coincident bond yields `(x, y) = (0, 0)` and the source reports
  angle `0` purely by the `arctan2(0,0)` convention;
  `approach_plus` / `approach_minus`: chains approaching that same degenerate configuration
  from two directions have constant dihedrals `+π/2` and `−π/2`. No value at the degeneracy makes
  the dihedral continuous: it is not geometrically defined there.
* `uChain_window_passes_but_open`: a planar open four-point window has dihedral `0`, passes the
  source "closure" test, and is not a closed loop. A summed phase over an open window is not a
  closed-loop holonomy.
-/

namespace ProteinProofs.DihedralSymmetry

open Matrix Real
open ProteinProofs.RigidTranslationNullDerivative ProteinProofs.DimensionalTransportCounterexample
open ProteinProofs.PDBDihedralTransport ProteinProofs.TopologyFlowStationarity
open ProteinProofs.TurningClosureFixtures

abbrev M3 := Matrix (Fin 3) (Fin 3) ℝ

/-- Orthogonality: `Qᵀ Q = 1` (rotations and reflections). -/
def IsOrthogonal (Q : M3) : Prop := Qᵀ * Q = 1

/-- Apply the linear isometry `Q` to every vertex. -/
def act {n : ℕ} (Q : M3) (p : Configuration n) : Configuration n := fun i => Q *ᵥ p i

/-! ## 1. Linear-algebra facts in the source coordinates -/

theorem inner3_eq_dotProduct (u v : Point3) : inner3 u v = u ⬝ᵥ v := by
  simp [inner3, dotProduct, Fin.sum_univ_three]

theorem norm3_eq_sqrt (v : Point3) : norm3 v = Real.sqrt (inner3 v v) := by
  simp [norm3, inner3, sq]

theorem dotProduct_orth (Q : M3) (hQ : IsOrthogonal Q) (u v : Point3) :
    (Q *ᵥ u) ⬝ᵥ (Q *ᵥ v) = u ⬝ᵥ v := by
  rw [dotProduct_mulVec, ← vecMul_transpose, vecMul_vecMul, hQ, vecMul_one]

theorem inner3_orth (Q : M3) (hQ : IsOrthogonal Q) (u v : Point3) :
    inner3 (Q *ᵥ u) (Q *ᵥ v) = inner3 u v := by
  rw [inner3_eq_dotProduct, inner3_eq_dotProduct, dotProduct_orth Q hQ]

theorem norm3_orth (Q : M3) (hQ : IsOrthogonal Q) (v : Point3) : norm3 (Q *ᵥ v) = norm3 v := by
  rw [norm3_eq_sqrt, norm3_eq_sqrt, inner3_orth Q hQ]

theorem det_mul_self_orth (Q : M3) (hQ : IsOrthogonal Q) : Q.det * Q.det = 1 := by
  have h := congrArg det hQ
  rwa [det_mul, det_transpose, det_one] at h

theorem abs_det_orth (Q : M3) (hQ : IsOrthogonal Q) : |Q.det| = 1 := by
  rcases mul_self_eq_one_iff.mp (det_mul_self_orth Q hQ) with h | h <;> simp [h]

theorem cross3_mulVec (A : M3) (u v : Point3) :
    cross3 (A *ᵥ u) (A *ᵥ v) = (adjugate A)ᵀ *ᵥ cross3 u v := by
  funext a
  fin_cases a <;>
    simp [cross3, adjugate_fin_three, mulVec, dotProduct, Fin.sum_univ_three] <;> ring

theorem adjugate_orth (Q : M3) (hQ : IsOrthogonal Q) : adjugate Q = Q.det • Qᵀ := by
  have hQ' : Q * Qᵀ = 1 := mul_eq_one_comm.mp hQ
  calc adjugate Q = adjugate Q * (Q * Qᵀ) := by rw [hQ', Matrix.mul_one]
    _ = (adjugate Q * Q) * Qᵀ := by rw [Matrix.mul_assoc]
    _ = Q.det • Qᵀ := by rw [adjugate_mul, smul_mul_assoc, Matrix.one_mul]

/-- `Q u × Q v = det Q · Q (u × v)` for orthogonal `Q`. -/
theorem cross3_orth (Q : M3) (hQ : IsOrthogonal Q) (u v : Point3) :
    cross3 (Q *ᵥ u) (Q *ᵥ v) = Q.det • (Q *ᵥ cross3 u v) := by
  rw [cross3_mulVec, adjugate_orth Q hQ, transpose_smul, transpose_transpose, smul_mulVec]

theorem cross3_smul_left (c : ℝ) (u v : Point3) : cross3 (c • u) v = c • cross3 u v := by
  funext a
  fin_cases a <;> simp [cross3] <;> ring

theorem inner3_smul_left (c : ℝ) (u v : Point3) : inner3 (c • u) v = c * inner3 u v := by
  simp [inner3]
  ring

theorem inner3_smul_right (c : ℝ) (u v : Point3) : inner3 u (c • v) = c * inner3 u v := by
  simp [inner3]
  ring

theorem norm3_smul (c : ℝ) (v : Point3) : norm3 (c • v) = |c| * norm3 v := by
  unfold norm3
  have : (c • v) 0 ^ 2 + (c • v) 1 ^ 2 + (c • v) 2 ^ 2 = c ^ 2 * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2) := by
    simp only [Pi.smul_apply, smul_eq_mul]
    ring
  rw [this, Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq_eq_abs]

/-- The source's regularised normalisation is a positive rescaling. -/
theorem regularizeUnit_eq_smul (v : Point3) :
    regularizeUnit v = (norm3 v + 1 / 100000000)⁻¹ • v := by
  funext a
  simp [regularizeUnit, div_eq_inv_mul]

theorem regularizeUnit_orth (Q : M3) (hQ : IsOrthogonal Q) (v : Point3) :
    regularizeUnit (Q *ᵥ v) = Q *ᵥ regularizeUnit v := by
  rw [regularizeUnit_eq_smul, regularizeUnit_eq_smul, norm3_orth Q hQ, mulVec_smul]

theorem regularizeUnit_unit_smul (s : ℝ) (hs : |s| = 1) (v : Point3) :
    regularizeUnit (s • v) = s • regularizeUnit v := by
  rw [regularizeUnit_eq_smul, regularizeUnit_eq_smul, norm3_smul, hs, one_mul, smul_comm]

theorem difference_act {n : ℕ} (Q : M3) (p : Configuration n) (i j : Fin n) :
    difference (act Q p) i j = Q *ᵥ difference p i j := by
  have h : difference p i j = p i - p j := rfl
  rw [h, mulVec_sub]
  rfl

/-! ## 2. Exact transformation law of the `arctan2` inputs -/

/-- **Equivariance.** `(x, y) ↦ (x, det Q · y)` under every orthogonal `Q`. -/
theorem dihedralXY_orth {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (p : Configuration n)
    (i j k l : Fin n) :
    dihedralXY (act Q p) i j k l =
      ((dihedralXY p i j k l).1, Q.det * (dihedralXY p i j k l).2) := by
  have hd := abs_det_orth Q hQ
  have hdd := det_mul_self_orth Q hQ
  unfold dihedralXY
  simp only [difference_act, regularizeUnit_orth Q hQ, cross3_orth Q hQ,
    regularizeUnit_unit_smul _ hd]
  refine Prod.ext ?_ ?_
  · simp only [inner3_smul_left, inner3_smul_right, inner3_orth Q hQ]
    rw [← mul_assoc, hdd, one_mul]
  · simp only [cross3_smul_left, cross3_orth Q hQ, smul_smul, inner3_smul_left,
      inner3_smul_right, inner3_orth Q hQ]
    rw [hdd, one_mul]

/-- `numpy.arctan2(y, x)` on real inputs. -/
noncomputable def atan2 (y x : ℝ) : ℝ := Complex.arg ⟨x, y⟩

noncomputable def dihedralAngle {n : ℕ} (p : Configuration n) (i j k l : Fin n) : ℝ :=
  atan2 (dihedralXY p i j k l).2 (dihedralXY p i j k l).1

theorem dihedralAngle_rotation {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (hdet : Q.det = 1)
    (p : Configuration n) (i j k l : Fin n) :
    dihedralAngle (act Q p) i j k l = dihedralAngle p i j k l := by
  simp [dihedralAngle, dihedralXY_orth Q hQ, hdet]

theorem atan2_neg (y x : ℝ) : atan2 (-y) x = if atan2 y x = π then π else -atan2 y x := by
  unfold atan2
  have : (⟨x, -y⟩ : ℂ) = (starRingEnd ℂ) ⟨x, y⟩ := by
    apply Complex.ext <;> simp
  rw [this, Complex.arg_conj]

/-- Improper motions negate every dihedral angle, except that `π` stays `π`. -/
theorem dihedralAngle_reflection {n : ℕ} (Q : M3) (hQ : IsOrthogonal Q) (hdet : Q.det = -1)
    (p : Configuration n) (i j k l : Fin n) :
    dihedralAngle (act Q p) i j k l =
      if dihedralAngle p i j k l = π then π else -dihedralAngle p i j k l := by
  simp only [dihedralAngle, dihedralXY_orth Q hQ, hdet, neg_one_mul]
  exact atan2_neg _ _

/-- The mirror `z ↦ −z`. -/
def reflZ : M3 := Matrix.diagonal ![1, 1, -1]

theorem reflZ_orthogonal : IsOrthogonal reflZ := by
  unfold IsOrthogonal reflZ
  rw [diagonal_transpose, diagonal_mul_diagonal]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [diagonal]

theorem reflZ_det : reflZ.det = -1 := by
  simp [reflZ, det_diagonal, Fin.prod_univ_three]

/-! ## 3. Degenerate bonds: a convention, not a geometric dihedral -/

theorem atan2_zero_zero : atan2 0 0 = 0 := by
  unfold atan2
  rw [show (⟨0, 0⟩ : ℂ) = 0 from Complex.ext rfl rfl]
  exact Complex.arg_zero

theorem norm3_nonneg (v : Point3) : 0 ≤ norm3 v := Real.sqrt_nonneg _

theorem regCoeff_pos (v : Point3) : 0 < (norm3 v + 1 / 100000000)⁻¹ := by
  have := norm3_nonneg v
  positivity

/-- Four-point chains `p0 = (0,−1,0)`, `p1 = 0`, `p2 = (s,0,0)`, `p3 = (0,0,1)`. As `s → 0`
from either side they converge to the same coincident-bond configuration `s = 0`. -/
noncomputable def approachChain (s : ℝ) : Configuration 4 := fun i =>
  if i = 0 then pt 0 (-1) 0 else if i = 1 then pt 0 0 0 else if i = 2 then pt s 0 0 else pt 0 0 1

theorem difference_pt (a b c a' b' c' : ℝ) :
    (fun t => pt a b c t - pt a' b' c' t) = pt (a - a') (b - b') (c - c') := by
  funext t
  simp only [pt]
  split_ifs <;> rfl

/-- At the degenerate configuration the source reports angle `0` only by convention. -/
theorem degenerate_bond_convention :
    dihedralXY (approachChain 0) 0 1 2 3 = (0, 0) ∧ dihedralAngle (approachChain 0) 0 1 2 3 = 0 := by
  have hXY : dihedralXY (approachChain 0) 0 1 2 3 = (0, 0) := by
    unfold dihedralXY
    simp only [regularizeUnit_eq_smul]
    refine Prod.ext ?_ ?_ <;>
      simp (config := {decide := true}) [approachChain, difference, pt, cross3, inner3]
  refine ⟨hXY, ?_⟩
  simp [dihedralAngle, hXY, atan2_zero_zero]

theorem arg_pos_imag (y : ℝ) (hy : 0 < y) : atan2 y 0 = π / 2 := by
  unfold atan2
  rw [Complex.arg_eq_pi_div_two_iff]
  exact ⟨rfl, hy⟩

theorem arg_neg_imag (y : ℝ) (hy : y < 0) : atan2 y 0 = -(π / 2) := by
  unfold atan2
  rw [Complex.arg_eq_neg_pi_div_two_iff]
  exact ⟨rfl, hy⟩

theorem approach_xy (s : ℝ) :
    (dihedralXY (approachChain s) 0 1 2 3).1 = 0 ∧
      ∃ c : ℝ, 0 < c ∧ (dihedralXY (approachChain s) 0 1 2 3).2 = c * s ^ 3 := by
  unfold dihedralXY
  simp only [regularizeUnit_eq_smul]
  set r1 := (norm3 (difference (approachChain s) 1 0) + 1 / 100000000)⁻¹
  set r2 := (norm3 (difference (approachChain s) 2 1) + 1 / 100000000)⁻¹
  set r3 := (norm3 (difference (approachChain s) 3 2) + 1 / 100000000)⁻¹
  set q1 := (norm3 (cross3 (r1 • difference (approachChain s) 1 0)
    (r2 • difference (approachChain s) 2 1)) + 1 / 100000000)⁻¹
  set q2 := (norm3 (cross3 (r2 • difference (approachChain s) 2 1)
    (r3 • difference (approachChain s) 3 2)) + 1 / 100000000)⁻¹
  have h1 : 0 < r1 := regCoeff_pos _
  have h2 : 0 < r2 := regCoeff_pos _
  have h3 : 0 < r3 := regCoeff_pos _
  have h4 : 0 < q1 := regCoeff_pos _
  have h5 : 0 < q2 := regCoeff_pos _
  constructor
  · simp (config := {decide := true}) [approachChain, difference, pt, cross3, inner3]
  · refine ⟨q1 * r1 * r2 * r2 * q2 * r2 * r3, by positivity, ?_⟩
    simp (config := {decide := true}) [approachChain, difference, pt, cross3, inner3]
    ring

/-- Approach from `s > 0`: the dihedral is identically `+π/2`. -/
theorem approach_plus (s : ℝ) (hs : 0 < s) : dihedralAngle (approachChain s) 0 1 2 3 = π / 2 := by
  obtain ⟨hx, c, hc, hy⟩ := approach_xy s
  unfold dihedralAngle
  rw [hx, hy]
  exact arg_pos_imag _ (by positivity)

/-- Approach from `s < 0`: the dihedral is identically `−π/2`. -/
theorem approach_minus (s : ℝ) (hs : s < 0) :
    dihedralAngle (approachChain s) 0 1 2 3 = -(π / 2) := by
  obtain ⟨hx, c, hc, hy⟩ := approach_xy s
  unfold dihedralAngle
  rw [hx, hy]
  apply arg_neg_imag
  have : s ^ 3 < 0 := Odd.pow_neg (by decide) hs
  nlinarith

/-- The geometric normal condition fails at the degenerate configuration. -/
theorem approach_limit_invalid : ¬ validNormals (approachChain 0) 0 1 2 3 := by
  intro h
  apply h.1
  funext a
  fin_cases a <;> simp (config := {decide := true}) [approachChain, difference, pt, cross3]

/-! ## 4. An open window that passes the "closure" test -/

/-- The planar U-shaped open window `(0,0,0), (1,0,0), (1,1,0), (0,1,0)`. -/
noncomputable def uChain : Configuration 4 := squarePt

theorem uChain_xy :
    (dihedralXY uChain 0 1 2 3).2 = 0 ∧ 0 < (dihedralXY uChain 0 1 2 3).1 := by
  unfold dihedralXY
  simp only [regularizeUnit_eq_smul]
  set r1 := (norm3 (difference uChain 1 0) + 1 / 100000000)⁻¹
  set r2 := (norm3 (difference uChain 2 1) + 1 / 100000000)⁻¹
  set r3 := (norm3 (difference uChain 3 2) + 1 / 100000000)⁻¹
  set q1 := (norm3 (cross3 (r1 • difference uChain 1 0) (r2 • difference uChain 2 1)) +
    1 / 100000000)⁻¹
  set q2 := (norm3 (cross3 (r2 • difference uChain 2 1) (r3 • difference uChain 3 2)) +
    1 / 100000000)⁻¹
  have h1 : 0 < r1 := regCoeff_pos _
  have h2 : 0 < r2 := regCoeff_pos _
  have h3 : 0 < r3 := regCoeff_pos _
  have h4 : 0 < q1 := regCoeff_pos _
  have h5 : 0 < q2 := regCoeff_pos _
  constructor
  · simp (config := {decide := true}) [uChain, squarePt, difference, pt, cross3, inner3]
  · simp (config := {decide := true}) [uChain, squarePt, difference, pt, cross3, inner3]
    positivity

theorem uChain_dihedral_zero : dihedralAngle uChain 0 1 2 3 = 0 := by
  obtain ⟨hy, hx⟩ := uChain_xy
  unfold dihedralAngle atan2
  rw [hy]
  exact Complex.arg_ofReal_of_nonneg hx.le

/-- **Open window, closure verdict.** The single-window phase sum is `0`, the source test
passes at its tolerance, and yet the window is not a closed loop. -/
theorem uChain_window_passes_but_open :
    oneSidedCloses (35 / 100) (dihedralAngle uChain 0 1 2 3) ∧ uChain 0 ≠ uChain 3 := by
  constructor
  · rw [uChain_dihedral_zero]
    unfold oneSidedCloses
    rw [pyMod_of_mem 0 _ Real.two_pi_pos le_rfl Real.two_pi_pos]
    norm_num
  · intro h
    have := congrFun h 1
    simp (config := {decide := true}) [uChain, squarePt, pt] at this

end ProteinProofs.DihedralSymmetry
