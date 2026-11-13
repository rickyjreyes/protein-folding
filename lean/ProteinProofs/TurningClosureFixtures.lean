import ProteinProofs.DimensionalTransportCounterexample
import ProteinProofs.TopologyFlowStationarity

/-!
# Closure witnesses, `numpy.mod` semantics and holonomy non-identifiability (#17, #20)

Sources: `wct_dimensional_locking.py`

```python
def transport_angle(x):
    dx = cp.roll(x, -1, 0) - x
    t = dx / (cp.linalg.norm(dx, axis=1, keepdims=True) + 1e-8)
    dots = cp.clip(cp.sum(t * cp.roll(t, -1, 0), axis=1), -1.0, 1.0)
    return cp.sum(cp.arccos(dots))

def transport_closes(x):            # TOL = 0.25
    return cp.abs(cp.mod(transport_angle(x), TWO_PI)) < TOL
```

and the identical one-sided test `abs(mod(total, 2π)) < TOL` (`TOL = 0.35`) in
`wct_pdb_transport.py::dihedral_transport_closes`.

## Main results

* `pyMod` is NumPy's `mod` for a positive modulus: `pyMod_nonneg`, `pyMod_lt`, `pyMod_of_mem`,
  `pyMod_add_int_mul` (branch independence: adding `2πk` never changes the test).
* `one_sided_rejects_just_below` / `one_sided_accepts_just_above`: the source test rejects
  `2π − δ` but accepts `2π + δ` for every `0 < δ < TOL`; instantiated at the source tolerances
  in `source_tolerance_asymmetry_dimensional` (0.25) and `source_tolerance_asymmetry_pdb` (0.35).
* `circDist_two_pi_sub`, `circDist_two_pi_add`, `symmetric_test_symmetric`: the symmetric
  circular distance `min(mod, 2π − mod)` treats both sides equally.
* `transportAngle3_square`, `transportAngle4_square`, `square_closes_in_dim_three_and_four`:
  the unit square (a closed planar regular polygon) has total unsigned turning exactly `2π`
  in ℝ³ and, after the isometric embedding, in ℝ⁴; both pass the source closure test, and the
  ℝ⁴ edge vectors sum to zero (`square_edges_sum_zero_4d`). Hence "dimension 4 prohibits
  closure" is refuted for this statistic; different *sampled survival rates* cannot prove it.
* `unsigned_sum_does_not_determine_rotation`: two planar turn sequences with the same unsigned
  angle sum have different ordered rotation products (`1` versus `−1`). The unsigned sum is not
  a holonomy: holonomy needs signed (oriented) angles composed in order, i.e. frame and
  connection data along the curve.
-/

namespace ProteinProofs.TurningClosureFixtures

open Real
open ProteinProofs.RigidTranslationNullDerivative ProteinProofs.DimensionalTransportCounterexample
open ProteinProofs.TopologyFlowStationarity

/-! ## 1. `numpy.mod` and the closure tests -/

/-- `numpy.mod(x, P)` for `P > 0`: `x − P·⌊x/P⌋`, valued in `[0, P)`. -/
noncomputable def pyMod (x P : ℝ) : ℝ := x - P * ⌊x / P⌋

theorem pyMod_nonneg (x P : ℝ) (hP : 0 < P) : 0 ≤ pyMod x P := by
  unfold pyMod
  have h1 := Int.floor_le (x / P)
  have h2 : P * ⌊x / P⌋ ≤ x := by
    calc P * ⌊x / P⌋ ≤ P * (x / P) := mul_le_mul_of_nonneg_left h1 hP.le
      _ = x := by field_simp
  linarith

theorem pyMod_lt (x P : ℝ) (hP : 0 < P) : pyMod x P < P := by
  unfold pyMod
  have h1 := Int.lt_floor_add_one (x / P)
  have h2 : x < P * (⌊x / P⌋ + 1) := by
    calc x = P * (x / P) := by field_simp
      _ < P * (⌊x / P⌋ + 1) := mul_lt_mul_of_pos_left h1 hP
  nlinarith

theorem pyMod_of_mem (x P : ℝ) (hP : 0 < P) (h0 : 0 ≤ x) (h1 : x < P) : pyMod x P = x := by
  unfold pyMod
  have : ⌊x / P⌋ = 0 := by
    rw [Int.floor_eq_iff]
    constructor
    · simpa using div_nonneg h0 hP.le
    · simpa using (div_lt_one hP).mpr h1
  simp [this]

/-- Branch independence: shifting by an integer number of periods never changes `mod`. -/
theorem pyMod_add_int_mul (x P : ℝ) (k : ℤ) (hP : 0 < P) : pyMod (x + k * P) P = pyMod x P := by
  unfold pyMod
  have : (x + k * P) / P = x / P + k := by
    field_simp
  rw [this, Int.floor_add_intCast]
  push_cast
  ring

theorem two_pi_pos : (0 : ℝ) < 2 * π := by positivity

/-- The source test: `|mod(φ, 2π)| < tol`. -/
def oneSidedCloses (tol φ : ℝ) : Prop := |pyMod φ (2 * π)| < tol

/-- Symmetric circular distance to the nearest multiple of `2π`. -/
noncomputable def circDist (φ : ℝ) : ℝ := min (pyMod φ (2 * π)) (2 * π - pyMod φ (2 * π))

def symmetricCloses (tol φ : ℝ) : Prop := circDist φ < tol

theorem oneSidedCloses_add_two_pi_mul (tol φ : ℝ) (k : ℤ) :
    oneSidedCloses tol (φ + k * (2 * π)) ↔ oneSidedCloses tol φ := by
  unfold oneSidedCloses
  rw [pyMod_add_int_mul _ _ _ two_pi_pos]

theorem pyMod_two_pi_sub (δ : ℝ) (hδ : 0 < δ) (hδP : δ ≤ 2 * π) :
    pyMod (2 * π - δ) (2 * π) = 2 * π - δ :=
  pyMod_of_mem _ _ two_pi_pos (by linarith) (by linarith)

theorem pyMod_two_pi_add (δ : ℝ) (hδ : 0 ≤ δ) (hδP : δ < 2 * π) :
    pyMod (2 * π + δ) (2 * π) = δ := by
  have : 2 * π + δ = δ + ((1 : ℤ) : ℝ) * (2 * π) := by
    push_cast
    ring
  rw [this, pyMod_add_int_mul _ _ _ two_pi_pos, pyMod_of_mem _ _ two_pi_pos hδ hδP]

/-- The source test rejects a total just *below* `2π`… -/
theorem one_sided_rejects_just_below (δ tol : ℝ) (hδ : 0 < δ) (htol : tol ≤ 2 * π - δ) :
    ¬ oneSidedCloses tol (2 * π - δ) := by
  unfold oneSidedCloses
  intro hlt
  rcases le_or_gt δ (2 * π) with hδP | hδP
  · rw [pyMod_two_pi_sub δ hδ hδP, abs_of_nonneg (by linarith)] at hlt
    linarith
  · have := abs_nonneg (pyMod (2 * π - δ) (2 * π))
    linarith

/-- …while it accepts a total just *above* `2π`. -/
theorem one_sided_accepts_just_above (δ tol : ℝ) (hδ : 0 ≤ δ) (h : δ < tol) (hδP : δ < 2 * π) :
    oneSidedCloses tol (2 * π + δ) := by
  unfold oneSidedCloses
  rw [pyMod_two_pi_add δ hδ hδP, abs_of_nonneg hδ]
  exact h

theorem circDist_two_pi_sub (δ : ℝ) (hδ : 0 < δ) (hδP : δ ≤ π) : circDist (2 * π - δ) = δ := by
  have hpi := Real.pi_pos
  unfold circDist
  rw [pyMod_two_pi_sub δ hδ (by linarith)]
  rw [min_eq_right (by linarith)]
  ring

theorem circDist_two_pi_add (δ : ℝ) (hδ : 0 ≤ δ) (hδP : δ ≤ π) : circDist (2 * π + δ) = δ := by
  have hpi := Real.pi_pos
  unfold circDist
  rw [pyMod_two_pi_add δ hδ (by linarith)]
  exact min_eq_left (by linarith)

/-- The symmetric criterion decides `2π − δ` and `2π + δ` identically. -/
theorem symmetric_test_symmetric (δ tol : ℝ) (hδ : 0 < δ) (hδP : δ ≤ π) :
    symmetricCloses tol (2 * π - δ) ↔ symmetricCloses tol (2 * π + δ) := by
  unfold symmetricCloses
  rw [circDist_two_pi_sub δ hδ hδP, circDist_two_pi_add δ hδ.le hδP]

/-- Source instance (`wct_dimensional_locking.py`, `TOL = 0.25`, `δ = 0.1`). -/
theorem source_tolerance_asymmetry_dimensional :
    ¬ oneSidedCloses (1 / 4) (2 * π - 1 / 10) ∧ oneSidedCloses (1 / 4) (2 * π + 1 / 10) := by
  have hpi := Real.pi_gt_three
  exact ⟨one_sided_rejects_just_below _ _ (by norm_num) (by linarith),
    one_sided_accepts_just_above _ _ (by norm_num) (by norm_num) (by linarith)⟩

/-- Source instance (`wct_pdb_transport.py`, `TOL = 0.35`, `δ = 0.1`). -/
theorem source_tolerance_asymmetry_pdb :
    ¬ oneSidedCloses (35 / 100) (2 * π - 1 / 10) ∧ oneSidedCloses (35 / 100) (2 * π + 1 / 10) := by
  have hpi := Real.pi_gt_three
  exact ⟨one_sided_rejects_just_below _ _ (by norm_num) (by linarith),
    one_sided_accepts_just_above _ _ (by norm_num) (by norm_num) (by linarith)⟩

/-! ## 2. Turning of orthogonal consecutive tangents -/

theorem normDen_pos (v : Point3) : 0 < norm3 v + (1 / 100000000 : ℝ) := by
  have : 0 ≤ norm3 v := Real.sqrt_nonneg _
  positivity

theorem inner3_normalize3 (u v : Point3) :
    inner3 (normalize3 u) (normalize3 v) =
      inner3 u v / ((norm3 u + 1 / 100000000) * (norm3 v + 1 / 100000000)) := by
  have hu := normDen_pos u
  have hv := normDen_pos v
  unfold inner3 normalize3
  field_simp

/-- Consecutive orthogonal edges contribute exactly `π/2`, regulariser included. -/
theorem turn3_of_orthogonal (u v : Point3) (h : inner3 u v = 0) : turn3 u v = π / 2 := by
  unfold turn3
  rw [inner3_normalize3, h, zero_div]
  simp [clipDot, Real.arccos_zero]

/-! ## 3. The square fixture -/

@[simp] theorem fin4_one_ne_zero : (1 : Fin 4) ≠ 0 := by decide
@[simp] theorem fin4_two_ne_zero : (2 : Fin 4) ≠ 0 := by decide
@[simp] theorem fin4_two_ne_one : (2 : Fin 4) ≠ 1 := by decide
@[simp] theorem fin4_three_ne_zero : (3 : Fin 4) ≠ 0 := by decide
@[simp] theorem fin4_three_ne_one : (3 : Fin 4) ≠ 1 := by decide
@[simp] theorem fin4_three_ne_two : (3 : Fin 4) ≠ 2 := by decide

/-- Cyclic successor (`cp.roll(·, -1, 0)`). -/
def next4 (i : Fin 4) : Fin 4 := i + 1

@[simp] theorem next4_zero : next4 0 = 1 := by decide
@[simp] theorem next4_one : next4 1 = 2 := by decide
@[simp] theorem next4_two : next4 2 = 3 := by decide
@[simp] theorem next4_three : next4 3 = 0 := by decide

/-- Vertices of the unit square in the plane `z = 0`. -/
noncomputable def squarePt (i : Fin 4) : Point3 :=
  if i = 0 then pt 0 0 0 else if i = 1 then pt 1 0 0 else if i = 2 then pt 1 1 0 else pt 0 1 0

/-- Source edges `dx = roll(x, -1) - x`. -/
noncomputable def squareEdge (i : Fin 4) : Point3 := difference squarePt (next4 i) i

/-- `transport_angle` for an arbitrary closed polygon in ℝ³. -/
noncomputable def transportAngle3 {n : ℕ} (x : Fin n → Point3) (next : Fin n → Fin n) : ℝ :=
  turningScore3 (fun i => difference x (next i) i) next

theorem square_consecutive_orthogonal (i : Fin 4) :
    inner3 (squareEdge i) (squareEdge (next4 i)) = 0 := by
  fin_cases i <;>
    norm_num (config := {decide := true}) [squareEdge, difference, squarePt, pt, inner3]

theorem transportAngle3_square : transportAngle3 squarePt next4 = 2 * π := by
  unfold transportAngle3 turningScore3
  have h : ∀ i : Fin 4, turn3 (difference squarePt (next4 i) i)
      (difference squarePt (next4 (next4 i)) (next4 i)) = π / 2 := fun i =>
    turn3_of_orthogonal _ _ (square_consecutive_orthogonal i)
  simp only [h, Finset.sum_const, Finset.card_univ, Fintype.card_fin]
  ring

/-- The embedded square in ℝ⁴ has exactly the same score (via `turningScore_embedding`). -/
theorem transportAngle4_square :
    turningScore4 (fun i => embed3 (squareEdge i)) next4 = 2 * π := by
  rw [turningScore_embedding]
  exact transportAngle3_square

theorem square_edges_sum_zero_4d : ∑ i : Fin 4, embed3 (squareEdge i) = 0 := by
  funext a
  simp only [Finset.sum_apply, Fin.sum_univ_four, Pi.zero_apply]
  fin_cases a <;>
    norm_num (config := {decide := true}) [embed3, squareEdge, difference, squarePt, pt]

theorem oneSidedCloses_two_pi (tol : ℝ) (htol : 0 < tol) : oneSidedCloses tol (2 * π) := by
  have := one_sided_accepts_just_above 0 tol le_rfl htol two_pi_pos
  simpa using this

/-- **Closure witness in both dimensions.** The square passes the source closure test in ℝ³ and
its isometric image passes it in ℝ⁴, at the source tolerance. -/
theorem square_closes_in_dim_three_and_four :
    oneSidedCloses (1 / 4) (transportAngle3 squarePt next4) ∧
      oneSidedCloses (1 / 4) (turningScore4 (fun i => embed3 (squareEdge i)) next4) := by
  rw [transportAngle3_square, transportAngle4_square]
  exact ⟨oneSidedCloses_two_pi _ (by norm_num), oneSidedCloses_two_pi _ (by norm_num)⟩

/-- Every ℝ³ closure score is realised in ℝ⁴: the 4D score set contains the 3D score set. -/
theorem closure_score_embeds {n : ℕ} (x : Fin n → Point3) (next : Fin n → Fin n) (tol : ℝ) :
    oneSidedCloses tol (transportAngle3 x next) →
      oneSidedCloses tol (turningScore4 (fun i => embed3 (difference x (next i) i)) next) := by
  intro h
  rwa [turningScore_embedding]

/-! ## 4. Unsigned angle sums are not holonomies -/

/-- Equal unsigned turning, different ordered rotation products (`1` versus `−1`). -/
theorem unsigned_sum_does_not_determine_rotation :
    |π / 2| + |-(π / 2)| = |π / 2| + |π / 2| ∧
      Complex.exp (((π / 2 : ℝ) : ℂ) * Complex.I) * Complex.exp (((-(π / 2) : ℝ) : ℂ) * Complex.I) ≠
        Complex.exp (((π / 2 : ℝ) : ℂ) * Complex.I) * Complex.exp (((π / 2 : ℝ) : ℂ) * Complex.I) := by
  constructor
  · rw [abs_neg]
  · rw [← Complex.exp_add, ← Complex.exp_add]
    have h1 : ((π / 2 : ℝ) : ℂ) * Complex.I + ((-(π / 2) : ℝ) : ℂ) * Complex.I = 0 := by
      push_cast
      ring
    have h2 : ((π / 2 : ℝ) : ℂ) * Complex.I + ((π / 2 : ℝ) : ℂ) * Complex.I = π * Complex.I := by
      push_cast
      ring
    rw [h1, h2, Complex.exp_zero, Complex.exp_pi_mul_I]
    norm_num

end ProteinProofs.TurningClosureFixtures
