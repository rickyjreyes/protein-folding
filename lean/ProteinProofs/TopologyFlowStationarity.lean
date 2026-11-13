import ProteinProofs.RigidTranslationNullDerivative

/-!
# The implemented curvature flow is stationary in exact arithmetic (#14)

Source: `wct_topology_flow.py`

```python
def energy_gradient(points, sa_weight=50.0, h=1e-3):
    grad = cp.zeros_like(points)
    for axis in range(3):
        shift = cp.zeros_like(points); shift[:, axis] = h
        grad[:, axis] = (total_energy(points + shift) - total_energy(points - shift)) / (2 * h)
    return grad

def evolve(points, steps=500, dt=1e-4, sa_weight=50.0):
    for step in range(steps):
        points -= dt * energy_gradient(points, sa_weight)
```

`RigidTranslationNullDerivative` proves that the whole-configuration centred difference is
identically zero. Here we draw the implementation-level consequences and separate them from a
genuine per-vertex derivative:

* `energyGradient_eq_zero`: the array returned by `energy_gradient` is identically zero (every
  row of column `axis` receives the same rigid-translation difference, which vanishes).
* `evolveStep_eq_self`, `evolveN_eq_self`: in exact arithmetic `evolve` is the **identity map**
  for every step count, time step, finite-difference step and self-avoidance weight. Any motion
  observed when running the script is floating-point round-off in `e_plus - e_minus`, not a
  curvature flow.
* `vertexDifference_ne_zero` (with `bulkDifference_witness_zero`): on an explicit three-vertex
  closed chain, the centred difference obtained by moving **one** vertex is strictly positive
  for every nonnegative self-avoidance weight, while the bulk difference written by the source is
  zero. Hence the source quantity is not an individual-vertex shape gradient.

No claim is made that a corrected gradient flow would conserve topology or reach a physical
fold; those are separate obligations.
-/

namespace ProteinProofs.TopologyFlowStationarity

open ProteinProofs.RigidTranslationNullDerivative

/-! ## 1. The source gradient array and its Euler flow -/

/-- Exact-real model of `energy_gradient`: every vertex row of column `axis` receives the same
whole-configuration centred difference. -/
noncomputable def energyGradient {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (eps weight h : ℝ) : Configuration n :=
  fun _ axis => centeredBulkDifference p prev next eps weight axis h

theorem energyGradient_eq_zero {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (eps weight h : ℝ) : energyGradient p prev next eps weight h = 0 := by
  funext i a
  simp [energyGradient, centeredBulkDifference_zero]

/-- One explicit Euler step `points -= dt * grad`. -/
noncomputable def evolveStep {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (eps weight h dt : ℝ) : Configuration n :=
  fun i a => p i a - dt * energyGradient p prev next eps weight h i a

/-- `steps` Euler steps of `evolve`. -/
noncomputable def evolveN {n : ℕ} (prev next : Fin n → Fin n) (eps weight h dt : ℝ) :
    ℕ → Configuration n → Configuration n
  | 0, p => p
  | k + 1, p => evolveN prev next eps weight h dt k (evolveStep p prev next eps weight h dt)

theorem evolveStep_eq_self {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (eps weight h dt : ℝ) : evolveStep p prev next eps weight h dt = p := by
  funext i a
  simp [evolveStep, energyGradient_eq_zero]

/-- **Exact stationarity.** The implemented flow never moves the configuration. -/
theorem evolveN_eq_self {n : ℕ} (prev next : Fin n → Fin n) (eps weight h dt : ℝ) :
    ∀ (k : ℕ) (p : Configuration n), evolveN prev next eps weight h dt k p = p := by
  intro k
  induction k with
  | zero => intro p; rfl
  | succ k ih =>
    intro p
    simp only [evolveN, evolveStep_eq_self, ih]

/-! ## 2. A genuine one-vertex difference is not zero -/

/-- Displacement of the single coordinate `(j, axis)` by `h`. -/
def vertexShift {n : ℕ} (j : Fin n) (axis : Fin 3) (h : ℝ) : Configuration n :=
  fun i a => if i = j ∧ a = axis then h else 0

def displace {n : ℕ} (p d : Configuration n) : Configuration n :=
  fun i a => p i a + d i a

/-- Centred difference obtained by moving one vertex coordinate only. -/
noncomputable def vertexDifference {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (eps weight : ℝ) (j : Fin n) (axis : Fin 3) (h : ℝ) : ℝ :=
  (totalEnergy (displace p (vertexShift j axis h)) prev next eps weight -
     totalEnergy (displace p (vertexShift j axis (-h))) prev next eps weight) / (2 * h)

/-- Cyclic neighbours of a three-vertex closed chain (`cp.roll`). -/
def prev3 (i : Fin 3) : Fin 3 := i - 1

def next3 (i : Fin 3) : Fin 3 := i + 1

@[simp] theorem prev3_zero : prev3 0 = 2 := by decide
@[simp] theorem prev3_one : prev3 1 = 0 := by decide
@[simp] theorem prev3_two : prev3 2 = 1 := by decide
@[simp] theorem next3_zero : next3 0 = 1 := by decide
@[simp] theorem next3_one : next3 1 = 2 := by decide
@[simp] theorem next3_two : next3 2 = 0 := by decide

@[simp] theorem fin3_one_ne_zero : (1 : Fin 3) ≠ 0 := by decide
@[simp] theorem fin3_two_ne_zero : (2 : Fin 3) ≠ 0 := by decide
@[simp] theorem fin3_two_ne_one : (2 : Fin 3) ≠ 1 := by decide

/-- A point with explicit coordinates. -/
def pt (x y z : ℝ) : Point3 := fun a => if a = 0 then x else if a = 1 then y else z

/-- A three-vertex configuration. -/
def chain3 (p0 p1 p2 : Point3) : Configuration 3 :=
  fun i => if i = 0 then p0 else if i = 1 then p1 else p2

/-- Witness chain: `(0,0,0), (1,1/2,0), (2,0,0)`. -/
noncomputable def triMid : Configuration 3 := chain3 (pt 0 0 0) (pt 1 (1 / 2) 0) (pt 2 0 0)

noncomputable def triPlus : Configuration 3 := chain3 (pt 0 0 0) (pt 1 1 0) (pt 2 0 0)

noncomputable def triMinus : Configuration 3 := chain3 (pt 0 0 0) (pt 1 0 0) (pt 2 0 0)

theorem displace_plus : displace triMid (vertexShift 1 1 (1 / 2)) = triPlus := by
  funext i a
  fin_cases i <;> fin_cases a <;>
    norm_num (config := {decide := true}) [displace, vertexShift, triMid, triPlus, chain3, pt]

theorem displace_minus : displace triMid (vertexShift 1 1 (-(1 / 2))) = triMinus := by
  funext i a
  fin_cases i <;> fin_cases a <;>
    norm_num (config := {decide := true}) [displace, vertexShift, triMid, triMinus, chain3, pt]

theorem norm3_zero : norm3 (0 : Point3) = 0 := by
  simp [norm3]

theorem one_le_norm3 (v : Point3) (h : 1 ≤ v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2) : 1 ≤ norm3 v := by
  unfold norm3
  rw [Real.one_le_sqrt]
  exact h

theorem selfAvoidTerm_diag {n : ℕ} (p : Configuration n) (eps : ℝ) (i : Fin n) :
    selfAvoidTerm p eps i i = 0 := by
  have : difference p i i = 0 := by
    funext a
    simp [difference]
  simp [selfAvoidTerm, this, norm3_zero]

/-- A pair of vertices at distance at least `1 ≥ eps` contributes nothing. -/
theorem selfAvoidTerm_eq_zero_of_far {n : ℕ} (p : Configuration n) (eps : ℝ) (heps : eps ≤ 1)
    (i j : Fin n) (hfar : 1 ≤ norm3 (difference p i j)) :
    selfAvoidTerm p eps i j = 0 := by
  unfold selfAvoidTerm
  have : ¬ (norm3 (difference p i j) < eps) := not_lt.mpr (le_trans heps hfar)
  simp [this]

theorem far_of_sq {n : ℕ} (p : Configuration n) (i j : Fin n)
    (h : 1 ≤ (p i 0 - p j 0) ^ 2 + (p i 1 - p j 1) ^ 2 + (p i 2 - p j 2) ^ 2) :
    1 ≤ norm3 (difference p i j) :=
  one_le_norm3 _ (by simpa [difference] using h)

theorem selfAvoidEnergy_triMinus (eps : ℝ) (heps : eps ≤ 1) : selfAvoidEnergy triMinus eps = 0 := by
  unfold selfAvoidEnergy
  simp only [Fin.sum_univ_three, selfAvoidTerm_diag]
  rw [selfAvoidTerm_eq_zero_of_far _ _ heps 0 1 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 0 2 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 1 0 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 1 2 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 2 0 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 2 1 (far_of_sq _ _ _ (by norm_num [triMinus, chain3, pt]))]
  norm_num

theorem selfAvoidEnergy_triPlus (eps : ℝ) (heps : eps ≤ 1) : selfAvoidEnergy triPlus eps = 0 := by
  unfold selfAvoidEnergy
  simp only [Fin.sum_univ_three, selfAvoidTerm_diag]
  rw [selfAvoidTerm_eq_zero_of_far _ _ heps 0 1 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 0 2 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 1 0 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 1 2 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 2 0 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt])),
    selfAvoidTerm_eq_zero_of_far _ _ heps 2 1 (far_of_sq _ _ _ (by norm_num [triPlus, chain3, pt]))]
  norm_num

theorem curvature_eq_zero_of_cross {n : ℕ} (p : Configuration n) (prev next : Fin n → Fin n)
    (i : Fin n) (h : cross3 (difference p i (prev i)) (difference p (next i) i) = 0) :
    curvature p prev next i = 0 := by
  simp [curvature, h, norm3_zero]

/-- The collinear chain has zero discrete curvature at every vertex. -/
theorem curvatureEnergy_triMinus : curvatureEnergy triMinus prev3 next3 = 0 := by
  unfold curvatureEnergy
  rw [Fin.sum_univ_three]
  rw [curvature_eq_zero_of_cross _ _ _ 0 (by
        funext a; fin_cases a <;> norm_num [cross3, difference, triMinus, chain3, pt]),
    curvature_eq_zero_of_cross _ _ _ 1 (by
        funext a; fin_cases a <;> norm_num [cross3, difference, triMinus, chain3, pt]),
    curvature_eq_zero_of_cross _ _ _ 2 (by
        funext a; fin_cases a <;> norm_num [cross3, difference, triMinus, chain3, pt])]
  norm_num

/-- The bent chain has strictly positive curvature at the middle vertex. -/
theorem curvature_triPlus_pos : 0 < curvature triPlus prev3 next3 1 := by
  unfold curvature
  have hcross : cross3 (difference triPlus 1 (prev3 1)) (difference triPlus (next3 1) 1) =
      pt 0 0 (-2) := by
    funext a
    fin_cases a <;> norm_num [cross3, difference, triPlus, chain3, pt]
  have hnum : 0 < norm3 (cross3 (difference triPlus 1 (prev3 1))
      (difference triPlus (next3 1) 1)) := by
    rw [hcross]
    unfold norm3
    apply Real.sqrt_pos.mpr
    norm_num [pt]
  have hden : 0 < norm3 (difference triPlus 1 (prev3 1)) ^ 3 + (1 / 1000000000000 : ℝ) := by
    have : 0 ≤ norm3 (difference triPlus 1 (prev3 1)) := Real.sqrt_nonneg _
    positivity
  exact div_pos hnum hden

theorem curvatureEnergy_triPlus_pos : 0 < curvatureEnergy triPlus prev3 next3 := by
  unfold curvatureEnergy
  have h1 : 0 < curvature triPlus prev3 next3 1 ^ 2 := by
    have := curvature_triPlus_pos
    positivity
  calc 0 < curvature triPlus prev3 next3 1 ^ 2 := h1
    _ ≤ ∑ i : Fin 3, curvature triPlus prev3 next3 i ^ 2 :=
        Finset.single_le_sum (f := fun i => curvature triPlus prev3 next3 i ^ 2)
          (fun i _ => sq_nonneg _) (Finset.mem_univ 1)

/-- **One-vertex witness.** Moving only vertex 1 along the `y` axis by `±1/2` gives a strictly
positive centred difference, for the source's self-avoidance radius (any `eps ≤ 1`, in
particular `0.3`) and any nonnegative weight (in particular `sa_weight = 50`). -/
theorem vertexDifference_pos (eps weight : ℝ) (heps : eps ≤ 1) :
    0 < vertexDifference triMid prev3 next3 eps weight 1 1 (1 / 2) := by
  unfold vertexDifference
  rw [displace_plus, displace_minus]
  unfold totalEnergy
  rw [selfAvoidEnergy_triPlus eps heps, selfAvoidEnergy_triMinus eps heps,
    curvatureEnergy_triMinus]
  have := curvatureEnergy_triPlus_pos
  norm_num
  exact this

theorem vertexDifference_ne_zero (eps weight : ℝ) (heps : eps ≤ 1) :
    vertexDifference triMid prev3 next3 eps weight 1 1 (1 / 2) ≠ 0 :=
  (vertexDifference_pos eps weight heps).ne'

/-- …while the source's whole-configuration difference at the same configuration vanishes. -/
theorem bulkDifference_witness_zero (eps weight h : ℝ) (axis : Fin 3) :
    centeredBulkDifference triMid prev3 next3 eps weight axis h = 0 :=
  centeredBulkDifference_zero triMid prev3 next3 eps weight axis h

end ProteinProofs.TopologyFlowStationarity
