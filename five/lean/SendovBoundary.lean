import Mathlib

/-!
# Sendov's conjecture in degree nine: the boundary case

**Conjecture (Sendov).** Let `P ∈ ℂ[X]` have degree `n ≥ 2` and all its roots in the closed
unit disk. Then every root `a` of `P` has a critical point (a root of `P'`) within distance `1`.

`SendovNine` states this for `n = 9`; it is only stated here, not proved. We prove the
*boundary case*, roots `a` with `‖a‖ = 1`, in every degree `n ≥ 2` (`sendov_boundary`), and
deduce `SendovNineBoundary`. We also classify equality and show the bound is sharp.

## Proof

If `P'(a) = 0`, take `w = a`. Otherwise write `P = (X - a) Q`; then `P'(a) = Q(a) ≠ 0` and
`P''(a) = 2 Q'(a)`, so the logarithmic derivatives of `P'` and `Q` at `a` give
`∑_{P'(w)=0} 1/(a-w) = P''(a)/P'(a) = 2 Q'(a)/Q(a) = 2 ∑_{Q(b)=0} 1/(a-b)`.
Multiply by `a` and take real parts. Each root `b` of `Q` is a root of `P` other than `a`, so
`Re (a/(a-b)) ≥ 1/2` and the right side is at least `n - 1`. If every critical point had
`‖a - w‖ > 1`, each `Re (a/(a-w)) ≤ 1/‖a-w‖ < 1` and the left side would be below `n - 1`.

## Main results

* `SendovNine`, `SendovNineBoundary`: the statements, as `Prop`s.
* `sendov_boundary`: the boundary case in any degree `n ≥ 2`.
* `sendovNineBoundary : SendovNineBoundary`.
* `critical_eq_zero_of_extremal`, `eq_of_extremal`: if every critical point satisfies
  `‖a - w‖ ≥ 1`, all critical points are `0` and `P = c (X^n - a^n)`.
* `sharp_example`: `X^9 - 1` attains the bound at the root `1`.

Helpers: `half_le_re_div_sub`, `re_div_sub_lt_one` (the two norm inequalities),
`sum_inv_critical_eq_two_mul` (the logarithmic derivative identity) and
`card_le_sum_re_critical` (the resulting lower bound).
-/

open Polynomial

namespace SendovBoundary

/-- Sendov's conjecture in degree nine. -/
def SendovNine : Prop :=
  ∀ P : ℂ[X], P.natDegree = 9 → (∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1) →
    ∀ a : ℂ, P.IsRoot a → ∃ w : ℂ, P.derivative.IsRoot w ∧ ‖a - w‖ ≤ 1

/-- The boundary case of `SendovNine`: roots `a` with `‖a‖ = 1`. -/
def SendovNineBoundary : Prop :=
  ∀ P : ℂ[X], P.natDegree = 9 → (∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1) →
    ∀ a : ℂ, P.IsRoot a → ‖a‖ = 1 → ∃ w : ℂ, P.derivative.IsRoot w ∧ ‖a - w‖ ≤ 1

/-! ### Norm inequalities -/

/-- A point `b ≠ a` of the closed unit disk, seen from `a` on the unit circle:
`Re (a / (a - b)) ≥ 1/2`. -/
theorem half_le_re_div_sub {a b : ℂ} (ha : ‖a‖ = 1) (hb : ‖b‖ ≤ 1) (hab : b ≠ a) :
    1 / 2 ≤ (a / (a - b)).re := by
  have hd : a - b ≠ 0 := sub_ne_zero.mpr (Ne.symm hab)
  have hpos : 0 < Complex.normSq (a - b) := Complex.normSq_pos.mpr hd
  have ha2 : a.re * a.re + a.im * a.im = 1 := by
    have h := Complex.normSq_eq_norm_sq a
    rw [ha, Complex.normSq_apply] at h
    linarith
  have hb2 : b.re * b.re + b.im * b.im ≤ 1 := by
    have h := Complex.normSq_eq_norm_sq b
    rw [Complex.normSq_apply] at h
    nlinarith [norm_nonneg b]
  rw [Complex.div_re, ← add_div, le_div_iff₀ hpos, Complex.normSq_apply]
  simp only [Complex.sub_re, Complex.sub_im]
  nlinarith [ha2, hb2]

/-- If `‖a‖ = 1` and `‖a - w‖ ≥ 1`, then `Re (a / (a - w)) ≤ 1`. -/
theorem re_div_sub_le_one {a w : ℂ} (ha : ‖a‖ = 1) (hw : 1 ≤ ‖a - w‖) :
    (a / (a - w)).re ≤ 1 := by
  calc (a / (a - w)).re ≤ ‖a / (a - w)‖ := Complex.re_le_norm _
    _ = 1 / ‖a - w‖ := by rw [norm_div, ha]
    _ ≤ 1 := by rw [div_le_one (by linarith)]; exact hw

/-- If `‖a‖ = 1` and `‖a - w‖ > 1`, then `Re (a / (a - w)) < 1`. -/
theorem re_div_sub_lt_one {a w : ℂ} (ha : ‖a‖ = 1) (hw : 1 < ‖a - w‖) :
    (a / (a - w)).re < 1 := by
  calc (a / (a - w)).re ≤ ‖a / (a - w)‖ := Complex.re_le_norm _
    _ = 1 / ‖a - w‖ := by rw [norm_div, ha]
    _ < 1 := by rw [div_lt_one (by linarith)]; exact hw

/-- If `‖a‖ = 1`, `‖a - w‖ ≥ 1` and `w ≠ 0`, then `Re (a / (a - w)) < 1`. -/
theorem re_div_sub_lt_one_of_ne_zero {a w : ℂ} (ha : ‖a‖ = 1) (hw : 1 ≤ ‖a - w‖)
    (hw0 : w ≠ 0) : (a / (a - w)).re < 1 := by
  have hd : a - w ≠ 0 := by
    intro h
    rw [h, norm_zero] at hw
    linarith
  have hnorm : ‖a / (a - w)‖ ≤ 1 := by
    rw [norm_div, ha, div_le_one (by linarith)]
    exact hw
  by_contra hlt
  push Not at hlt
  have hre : (a / (a - w)).re = 1 := le_antisymm
    ((Complex.re_le_norm _).trans hnorm) hlt
  have hsq := Complex.normSq_eq_norm_sq (a / (a - w))
  rw [Complex.normSq_apply, hre] at hsq
  have him2 : (a / (a - w)).im * (a / (a - w)).im ≤ 0 := by
    nlinarith [norm_nonneg (a / (a - w))]
  have him : (a / (a - w)).im = 0 :=
    mul_self_eq_zero.mp (le_antisymm him2 (mul_self_nonneg _))
  have h1 : a / (a - w) = 1 := Complex.ext (by simp [hre]) (by simp [him])
  rw [div_eq_one_iff_eq hd] at h1
  exact hw0 (by linear_combination h1)

/-! ### The logarithmic derivative identity -/

theorem re_multiset_sum (s : Multiset ℂ) (f : ℂ → ℂ) :
    ((s.map f).sum).re = (s.map fun x => (f x).re).sum := by
  induction s using Multiset.induction_on with
  | empty => simp
  | cons x s ih => simp [ih]

/-- At a root `a` of `P = (X - a) Q`: `P'(a) = Q(a)` and `P''(a) = 2 Q'(a)`. -/
theorem eval_derivatives_at_root {P : ℂ[X]} {a : ℂ} (ha : P.IsRoot a) :
    P.derivative.eval a = (P /ₘ (X - C a)).eval a ∧
      P.derivative.derivative.eval a = 2 * (P /ₘ (X - C a)).derivative.eval a := by
  set Q := P /ₘ (X - C a) with hQ
  have hPQ : (X - C a) * Q = P := mul_divByMonic_eq_iff_isRoot.mpr ha
  have hd1 : derivative P = Q + (X - C a) * derivative Q := by
    rw [← hPQ, derivative_mul]
    simp
  have hd2 : derivative (derivative P) =
      2 * derivative Q + (X - C a) * derivative (derivative Q) := by
    rw [hd1, derivative_add, derivative_mul]
    simp only [derivative_sub, derivative_X, derivative_C, sub_zero, one_mul]
    ring
  constructor
  · rw [hd1]; simp
  · rw [hd2]; simp

/-- **Logarithmic derivative identity.** If `a` is a simple root of `P`, then
`∑_{P'(w)=0} 1/(a-w) = 2 ∑_{Q(b)=0} 1/(a-b)` where `Q = P / (X - a)`. -/
theorem sum_inv_critical_eq_two_mul {P : ℂ[X]} {a : ℂ} (ha : P.IsRoot a)
    (hda : P.derivative.eval a ≠ 0) :
    (P.derivative.roots.map fun w => 1 / (a - w)).sum =
      2 * ((P /ₘ (X - C a)).roots.map fun b => 1 / (a - b)).sum := by
  obtain ⟨he1, he2⟩ := eval_derivatives_at_root ha
  have hQa : (P /ₘ (X - C a)).eval a ≠ 0 := he1 ▸ hda
  rw [← (IsAlgClosed.splits _).eval_derivative_div_eval_of_ne_zero hda,
    ← (IsAlgClosed.splits _).eval_derivative_div_eval_of_ne_zero hQa, he1, he2]
  ring

/-- Real parts: `∑_{P'(w)=0} Re (a/(a-w)) = 2 ∑_{Q(b)=0} Re (a/(a-b))`. -/
theorem sum_re_critical_eq_two_mul {P : ℂ[X]} {a : ℂ} (ha : P.IsRoot a)
    (hda : P.derivative.eval a ≠ 0) :
    (P.derivative.roots.map fun w => (a / (a - w)).re).sum =
      2 * ((P /ₘ (X - C a)).roots.map fun b => (a / (a - b)).re).sum := by
  have hid := sum_inv_critical_eq_two_mul ha hda
  have key : (P.derivative.roots.map fun w => a / (a - w)).sum =
      2 * ((P /ₘ (X - C a)).roots.map fun b => a / (a - b)).sum := by
    have e1 : (P.derivative.roots.map fun w => a / (a - w)).sum =
        a * (P.derivative.roots.map fun w => 1 / (a - w)).sum := by
      rw [← Multiset.sum_map_mul_left]
      congr 1
      exact Multiset.map_congr rfl fun w _ => by ring
    have e2 : ((P /ₘ (X - C a)).roots.map fun b => a / (a - b)).sum =
        a * ((P /ₘ (X - C a)).roots.map fun b => 1 / (a - b)).sum := by
      rw [← Multiset.sum_map_mul_left]
      congr 1
      exact Multiset.map_congr rfl fun b _ => by ring
    rw [e1, e2, hid]
    ring
  have h := congrArg Complex.re key
  rw [re_multiset_sum, Complex.mul_re, re_multiset_sum] at h
  simpa using h

/-- **Lower bound.** If all roots of `P` lie in the closed unit disk, `a` is a simple root and
`‖a‖ = 1`, then `n - 1 ≤ ∑_{P'(w)=0} Re (a/(a-w))`. -/
theorem card_le_sum_re_critical {P : ℂ[X]} (hroots : ∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1)
    {a : ℂ} (ha : P.IsRoot a) (ha1 : ‖a‖ = 1) (hda : P.derivative.eval a ≠ 0) :
    ((P.natDegree - 1 : ℕ) : ℝ) ≤ (P.derivative.roots.map fun w => (a / (a - w)).re).sum := by
  obtain ⟨he1, -⟩ := eval_derivatives_at_root ha
  set Q := P /ₘ (X - C a) with hQ
  have hPQ : (X - C a) * Q = P := mul_divByMonic_eq_iff_isRoot.mpr ha
  have hQa : Q.eval a ≠ 0 := he1 ▸ hda
  have hcardQ : Q.roots.card = P.natDegree - 1 := by
    rw [← (IsAlgClosed.splits Q).natDegree_eq_card_roots, hQ,
      natDegree_divByMonic _ (monic_X_sub_C a), natDegree_X_sub_C]
  have h := Multiset.card_nsmul_le_sum (s := Q.roots.map fun b => (a / (a - b)).re)
    (a := (1 / 2 : ℝ)) (by
      intro x hx
      obtain ⟨b, hb, rfl⟩ := Multiset.mem_map.mp hx
      have hbQ : Q.IsRoot b := (mem_roots'.mp hb).2
      have hbP : P.IsRoot b := by
        rw [← hPQ]
        simp [IsRoot, hbQ.eq_zero]
      have hba : b ≠ a := by
        rintro rfl
        exact hQa hbQ.eq_zero
      exact half_le_re_div_sub ha1 (hroots b hbP) hba)
  rw [Multiset.card_map, hcardQ, nsmul_eq_mul] at h
  rw [sum_re_critical_eq_two_mul ha hda]
  linarith

/-! ### The boundary case -/

/-- A multiple root is its own critical point (no hypothesis on the roots needed). -/
theorem exists_critical_of_derivative_eval_eq_zero {P : ℂ[X]} {a : ℂ}
    (hda : P.derivative.eval a = 0) : ∃ w : ℂ, P.derivative.IsRoot w ∧ ‖a - w‖ ≤ 1 :=
  ⟨a, hda, by simp⟩

/-- **Boundary case of Sendov's conjecture**, any degree `n ≥ 2`: if all roots of `P` lie in
the closed unit disk and `a` is a root with `‖a‖ = 1`, some critical point lies within
distance `1` of `a`. -/
theorem sendov_boundary {P : ℂ[X]} (hdeg : 2 ≤ P.natDegree)
    (hroots : ∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1) {a : ℂ} (ha : P.IsRoot a) (ha1 : ‖a‖ = 1) :
    ∃ w : ℂ, P.derivative.IsRoot w ∧ ‖a - w‖ ≤ 1 := by
  by_cases hda : P.derivative.eval a = 0
  · exact exists_critical_of_derivative_eval_eq_zero hda
  by_contra hcon
  push Not at hcon
  have hcardD : P.derivative.roots.card = P.natDegree - 1 := by
    rw [← (IsAlgClosed.splits _).natDegree_eq_card_roots, natDegree_derivative]
  have hlow := card_le_sum_re_critical hroots ha ha1 hda
  have hne : P.derivative.roots ≠ ∅ := by
    rw [Multiset.empty_eq_zero, ← Multiset.card_pos, hcardD]
    omega
  have h := Multiset.sum_lt_sum_of_nonempty hne
    (f := fun w => (a / (a - w)).re) (g := fun _ => (1 : ℝ))
    (fun w hw => re_div_sub_lt_one ha1 (hcon w (mem_roots'.mp hw).2))
  have hup : (P.derivative.roots.map fun w => (a / (a - w)).re).sum <
      ((P.natDegree - 1 : ℕ) : ℝ) := by
    simpa [hcardD] using h
  linarith

/-- The boundary case of Sendov's conjecture in degree nine. -/
theorem sendovNineBoundary : SendovNineBoundary :=
  fun _ hdeg hroots _ ha ha1 => sendov_boundary (by omega) hroots ha ha1

/-! ### Equality -/

/-- **Equality case.** If moreover every critical point satisfies `‖a - w‖ ≥ 1`, then every
critical point is `0`. -/
theorem critical_eq_zero_of_extremal {P : ℂ[X]} (hdeg : 2 ≤ P.natDegree)
    (hroots : ∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1) {a : ℂ} (ha : P.IsRoot a) (ha1 : ‖a‖ = 1)
    (hfar : ∀ w : ℂ, P.derivative.IsRoot w → 1 ≤ ‖a - w‖) :
    ∀ w : ℂ, P.derivative.IsRoot w → w = 0 := by
  have hda : P.derivative.eval a ≠ 0 := by
    intro h
    have h' := hfar a h
    simp at h'
    linarith
  have hD0 : P.derivative ≠ 0 := derivative_ne_zero.mpr (by omega)
  have hcardD : P.derivative.roots.card = P.natDegree - 1 := by
    rw [← (IsAlgClosed.splits _).natDegree_eq_card_roots, natDegree_derivative]
  have hlow := card_le_sum_re_critical hroots ha ha1 hda
  intro w0 hw0
  by_contra hw00
  have h := Multiset.sum_lt_sum (s := P.derivative.roots)
    (f := fun w => (a / (a - w)).re) (g := fun _ => (1 : ℝ))
    (fun w hw => re_div_sub_le_one ha1 (hfar w (mem_roots'.mp hw).2))
    ⟨w0, (mem_roots hD0).mpr hw0, re_div_sub_lt_one_of_ne_zero ha1 (hfar w0 hw0) hw00⟩
  have hup : (P.derivative.roots.map fun w => (a / (a - w)).re).sum <
      ((P.natDegree - 1 : ℕ) : ℝ) := by
    simpa [hcardD] using h
  linarith

/-- **Equality case, polynomial form.** If every critical point satisfies `‖a - w‖ ≥ 1`, then
`P = c (X^n - a^n)` with `c ≠ 0`. -/
theorem eq_of_extremal {P : ℂ[X]} (hdeg : 2 ≤ P.natDegree)
    (hroots : ∀ z : ℂ, P.IsRoot z → ‖z‖ ≤ 1) {a : ℂ} (ha : P.IsRoot a) (ha1 : ‖a‖ = 1)
    (hfar : ∀ w : ℂ, P.derivative.IsRoot w → 1 ≤ ‖a - w‖) :
    ∃ c : ℂ, c ≠ 0 ∧ P = C c * (X ^ P.natDegree - C (a ^ P.natDegree)) := by
  have hz := critical_eq_zero_of_extremal hdeg hroots ha ha1 hfar
  obtain ⟨n, hn⟩ : ∃ n, P.natDegree = n := ⟨_, rfl⟩
  rw [hn] at hdeg ⊢
  have hcardD : P.derivative.roots.card = n - 1 := by
    rw [← (IsAlgClosed.splits _).natDegree_eq_card_roots, natDegree_derivative, hn]
  have hrootsD : P.derivative.roots = Multiset.replicate (n - 1) 0 :=
    Multiset.eq_replicate.mpr ⟨hcardD, fun b hb => hz b (mem_roots'.mp hb).2⟩
  have hD : P.derivative = C P.derivative.leadingCoeff * X ^ (n - 1) := by
    have h := (IsAlgClosed.splits P.derivative).eq_prod_roots
    rw [hrootsD] at h
    simpa using h
  have hn0 : (n : ℂ) ≠ 0 := by exact_mod_cast (show n ≠ 0 by omega)
  set c : ℂ := P.derivative.leadingCoeff / n with hc
  have hR : derivative (P - C c * X ^ n) = 0 := by
    rw [derivative_sub, derivative_C_mul_X_pow, hc, div_mul_cancel₀ _ hn0, ← hD, sub_self]
  have hPR := eq_C_of_derivative_eq_zero hR
  set d := (P - C c * X ^ n).coeff 0 with hdd
  have hP : P = C c * X ^ n + C d := by
    rw [← hPR]
    ring
  have hd : d = -(c * a ^ n) := by
    have h0 := ha.eq_zero
    rw [hP] at h0
    simp at h0
    linear_combination h0
  refine ⟨c, ?_, ?_⟩
  · intro hc0
    rw [hc0, map_zero, zero_mul, zero_add] at hP
    have h := congrArg natDegree hP
    rw [natDegree_C, hn] at h
    omega
  · rw [hP, hd, map_neg, map_mul, map_pow]
    ring

/-- **Sharpness.** `X ^ 9 - 1` has degree nine, its roots lie on the unit circle, `1` is a
root, and every critical point is at distance exactly `1` from it. -/
theorem sharp_example :
    (X ^ 9 - 1 : ℂ[X]).natDegree = 9 ∧
      (∀ z : ℂ, (X ^ 9 - 1 : ℂ[X]).IsRoot z → ‖z‖ ≤ 1) ∧
      (X ^ 9 - 1 : ℂ[X]).IsRoot 1 ∧
      ∀ w : ℂ, (X ^ 9 - 1 : ℂ[X]).derivative.IsRoot w → ‖(1 : ℂ) - w‖ = 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [natDegree_sub_eq_left_of_natDegree_lt] <;> simp
  · intro z hz
    have h9 : z ^ 9 = 1 := by
      have := hz.eq_zero
      simp only [eval_sub, eval_pow, eval_X, eval_one] at this
      linear_combination this
    have hn : ‖z‖ ^ 9 = 1 := by rw [← norm_pow, h9, norm_one]
    exact ((pow_eq_one_iff_of_nonneg (norm_nonneg z) (by norm_num)).mp hn).le
  · simp [IsRoot]
  · intro w hw
    have h0 : w = 0 := by
      have h := hw
      simp [IsRoot] at h
      rcases h with h | h
      · norm_num at h
      · exact h
    simp [h0]

end SendovBoundary
