import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
The sharp lower bound forced by a crossing in the split-graph equation.
The four inequalities are the restriction of an entrywise nonnegative
matrix equation to two incomparable rows and their two witnessing columns.
No spectral assertions are assumed in this scalar result.
-/
namespace BrouwerCrossing
noncomputable section

open Real

/-- The loss as a function of the order minus two. -/
def loss (d : ℝ) : ℝ := d - (√(d ^ 2 + 4) + √(d ^ 2 - 4)) / 2

/-- Two off-diagonal entries constrain their product even at the endpoint. -/
theorem product_bound {u p q : ℝ} (hp : 0 ≤ p)
    (hup : 1 ≤ u * p) (huq : 1 ≤ u * q) :
    0 < u ∧ 1 ≤ u ^ 2 * (p * q) := by
  have hu : 0 < u := by
    by_contra! h
    linarith [mul_nonpos_of_nonpos_of_nonneg h hp]
  refine ⟨hu, ?_⟩
  calc
    1 = (1 : ℝ) * 1 := by ring
    _ ≤ (u * p) * (u * q) := mul_le_mul hup huq zero_le_one (by linarith)
    _ = _ := by ring

/-- The diagonal entries control the quartic expression. -/
theorem quartic_bound {d x y p q : ℝ} (hx : x ^ 2 + p * q ≤ d * x)
    (hy : y ^ 2 + p * q ≤ d * y) (h : 1 ≤ (d - x - y) ^ 2 * (p * q)) :
    (d - x - y) ^ 4 + 4 ≤ d ^ 2 * (d - x - y) ^ 2 := by
  have hh : 4 * (p * q) ≤ d ^ 2 - (d - x - y) ^ 2 := by
    nlinarith [sq_nonneg (x - y)]
  have hh' := mul_le_mul_of_nonneg_left hh (sq_nonneg (d - x - y))
  linarith

/-- Separate the two square-root contributions without a sign assumption on u - 2/u. -/
theorem two_radicals {d u : ℝ} (hu : 0 < u) (h : u ^ 4 + 4 ≤ d ^ 2 * u ^ 2) :
    2 * u ≤ √(d ^ 2 + 4) + √(d ^ 2 - 4) := by
  have hone : u ^ 2 + (2 / u) ^ 2 ≤ d ^ 2 := by
    field_simp
    linarith
  have hp : u + 2 / u ≤ √(d ^ 2 + 4) := by
    apply le_sqrt_of_sq_le
    nlinarith [mul_div_cancel₀ (2 : ℝ) hu.ne']
  have hm : u - 2 / u ≤ √(d ^ 2 - 4) := by
    apply le_sqrt_of_sq_le
    nlinarith [mul_div_cancel₀ (2 : ℝ) hu.ne']
  linarith

/-- Every nonnegative two-by-two supersolution with off-diagonal forcing
has trace at least the sharp deficit. -/
theorem crossing_trace {d x y p q : ℝ} (hp : 0 ≤ p)
    (hx : x ^ 2 + p * q ≤ d * x) (hy : y ^ 2 + p * q ≤ d * y)
    (hup : 1 ≤ (d - x - y) * p) (huq : 1 ≤ (d - x - y) * q) :
    loss d ≤ x + y := by
  obtain ⟨hu, ht⟩ := product_bound hp hup huq
  have h := two_radicals hu (quartic_bound hx hy ht)
  unfold loss
  linarith

/-- The bound is strictly positive on its full graph-theoretic domain. -/
theorem loss_pos {d : ℝ} (hd : 2 ≤ d) : 0 < loss d := by
  have h1 := Real.sq_sqrt (show 0 ≤ d ^ 2 + 4 by positivity)
  have h2 := Real.sq_sqrt (show 0 ≤ d ^ 2 - 4 by nlinarith)
  have h3 : √(d ^ 2 - 4) < √(d ^ 2 + 4) := by
    apply Real.sqrt_lt_sqrt <;> nlinarith
  have h4 := sq_pos_of_pos (sub_pos.mpr h3)
  unfold loss
  nlinarith [sqrt_nonneg (d ^ 2 + 4), sqrt_nonneg (d ^ 2 - 4)]

section Matrices
open Finset Matrix
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

private lemma two_entries {u v : ι} (huv : u ≠ v) (z : ι → ℝ)
    (hz : ∀ i, 0 ≤ z i) : z u + z v ≤ ∑ i, z i := by
  classical
  have h : ∑ i ∈ ({u, v} : Finset ι), z i ≤ ∑ i, z i :=
    sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun i _ _ => hz i)
  simpa [huv] using h

omit [Fintype ι] in
private lemma lower_entry {C : Matrix ι κ ℝ} {X : Matrix κ ι ℝ}
    (hc : ∀ i j, 0 ≤ C i j) (hx : ∀ j i, 0 ≤ X j i)
    {u : ι} {a : κ} (ha : C u a = 1) (i : ι) :
    X a i ≤ (C * X) u i := by
  rw [Matrix.mul_apply]
  have h := Finset.single_le_sum (f := fun j => C u j * X j i)
    (fun j _ => mul_nonneg (hc u j) (hx j i)) (mem_univ a)
  simpa [ha] using h

/-- Keep two terms of the nonnegative product whenever C contains both unit entries. -/
lemma block_lower {C : Matrix ι κ ℝ} {X : Matrix κ ι ℝ}
    (hc : ∀ i j, 0 ≤ C i j) (hx : ∀ j i, 0 ≤ X j i)
    {u v : ι} {a b : κ} (huv : u ≠ v) (ha : C u a = 1) (hb : C v b = 1)
    (j : κ) (i : ι) :
    X j u * X a i + X j v * X b i ≤ (X * (C * X)) j i := by
  rw [Matrix.mul_apply]
  apply le_trans _ (two_entries huv (fun l => X j l * (C * X) l i) ?_)
  · exact add_le_add (mul_le_mul_of_nonneg_left (lower_entry hc hx ha i) (hx j u))
      (mul_le_mul_of_nonneg_left (lower_entry hc hx hb i) (hx j v))
  · intro l
    apply mul_nonneg (hx j l)
    rw [Matrix.mul_apply]
    exact sum_nonneg (fun t _ => mul_nonneg (hc l t) (hx t i))

/-- The equation on a nonnegative matrix with a witnessed incidence crossing forces
the exact lower bound on the trace of C X. Only the four local coefficients need bounds. -/
theorem crossing_matrix {B C : Matrix ι κ ℝ} {X : Matrix κ ι ℝ} {D : Matrix ι κ ℝ}
    (hc : ∀ i j, 0 ≤ C i j) (hx : ∀ j i, 0 ≤ X j i)
    (he : ∀ i j, B i j + (X * (C * X)) j i = D i j * X j i)
    {u v : ι} {a b : κ} (huv : u ≠ v) (ha : C u a = 1) (hb : C v b = 1)
    (h00 : B u a = 0) (h10 : B v a = 1) (h01 : B u b = 1) (h11 : B v b = 0)
    {d : ℝ} (hd00 : D u a ≤ d) (hd10 : D v a ≤ d)
    (hd01 : D u b ≤ d) (hd11 : D v b ≤ d) :
    loss d ≤ (C * X).trace := by
  have corner (i : ι) (j : κ) (hd : D i j ≤ d) :
      B i j + (X j u * X a i + X j v * X b i) ≤ d * X j i :=
    calc
      _ ≤ B i j + (X * (C * X)) j i :=
        add_le_add le_rfl (block_lower hc hx huv ha hb j i)
      _ = _ := he i j
      _ ≤ _ := mul_le_mul_of_nonneg_right hd (hx j i)
  have hTrace : X a u + X b v ≤ (C * X).trace := by
    refine le_trans (add_le_add (lower_entry hc hx ha u) (lower_entry hc hx hb v)) ?_
    apply two_entries huv (fun i => (C * X) i i)
    intro i
    rw [Matrix.mul_apply]
    exact sum_nonneg (fun j _ => mul_nonneg (hc i j) (hx j i))
  apply le_trans _ hTrace
  refine crossing_trace (p := X a v) (q := X b u) (hx a v) ?_ ?_ ?_ ?_
  · linarith [corner u a hd00]
  · linarith [corner v b hd11]
  · linarith [corner v a hd10]
  · linarith [corner u b hd01]

end Matrices

end
end BrouwerCrossing

#print axioms BrouwerCrossing.crossing_trace
#print axioms BrouwerCrossing.loss_pos
#print axioms BrouwerCrossing.crossing_matrix
