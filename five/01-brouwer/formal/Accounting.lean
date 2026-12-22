import Core
import Layer

noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

/-- The contribution of an edge to the trace, less one. -/
def weight (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ) (i j : V) : ℝ :=
  if G.Adj i j then P i i + P j j - 2 * P i j - 1 else 0

omit [Fintype V] [DecidableEq V] in
theorem weight_symm (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (i j : V) : weight G P j i = weight G P i j := by
  unfold weight
  simp only [G.adj_comm j i, ht.apply i j, add_comm (P j j) (P i i)]

theorem trace_as_sum (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ) :
    (P * G.lapMatrix ℝ).trace =
    ∑ i : V, ∑ j : V, if G.Adj i j then P i i - P i j else 0 := by
  rw [SimpleGraph.lapMatrix, mul_sub, trace_sub]
  simp only [Matrix.trace, Matrix.diag_apply, SimpleGraph.degMatrix, Matrix.mul_diagonal,
    SimpleGraph.degree_eq_sum_if_adj, Finset.mul_sum]
  simp only [Matrix.mul_apply,
    SimpleGraph.adjMatrix_apply, ← Finset.sum_sub_distrib]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  simp only [G.adj_comm j i]
  by_cases hij : G.Adj i j <;> simp [hij]

omit [DecidableEq V] in
theorem twice_edges (G : SimpleGraph V) [DecidableRel G.Adj] :
    (∑ i : V, ∑ j : V, if G.Adj i j then (1 : ℝ) else 0) =
    2 * (G.edgeFinset.card : ℝ) := by
  simp_rw [← SimpleGraph.degree_eq_sum_if_adj]
  exact_mod_cast G.sum_degrees_eq_twice_card_edges

theorem sum_weight (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) :
    (∑ i : V, ∑ j : V, weight G P i j) =
    2 * (P * G.lapMatrix ℝ).trace - 2 * (G.edgeFinset.card : ℝ) := by
  rw [two_mul, trace_as_sum, ← twice_edges]
  conv_rhs => enter [1, 2]; rw [Finset.sum_comm]
  simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  unfold weight
  simp only [G.adj_comm j i, ht.apply i j]
  by_cases hij : G.Adj i j <;> simp [hij]
  ring

omit [DecidableEq V] in
theorem row_squares (P : Matrix V V ℝ) (ht : P.IsSymm)
    (hp : P * P = P) (i : V) :
    ∑ j : V, P i j ^ 2 = P i i := by
  calc
    _ = (P * P) i i := by
      rw [Matrix.mul_apply]
      exact sum_congr rfl fun j _ => by rw [ht.apply i j, sq]
    _ = _ := by rw [hp]

omit [DecidableEq V] in
theorem diag_bounds (P : Matrix V V ℝ) (ht : P.IsSymm) (hp : P * P = P) (i : V) :
    0 ≤ P i i ∧ P i i ≤ 1 := by
  have hi : P i i ^ 2 ≤ P i i := by
    apply le_trans _ (row_squares P ht hp i).le
    exact Finset.single_le_sum (f := fun j => P i j ^ 2) (fun j _ => sq_nonneg _) (mem_univ i)
  exact ⟨(sq_nonneg _).trans hi, by nlinarith⟩

/-- A centered projection gives a bilinear expression for the gap. -/
theorem cost_identity (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hp : P * P = P) (hc : ∀ i : V, ∑ j : V, P i j = 0) :
    ∑ i : V, ∑ j : V, cost G P i j * cost G P j i = 2 * slack G P := by
  have hpoint : ∀ i j : V, cost G P i j * cost G P j i =
      P i i * P j j - P i i * P i j - P j j * P j i + P i j ^ 2 - weight G P i j := by
    intro i j
    unfold cost weight
    simp only [G.adj_comm j i, ht.apply i j]
    by_cases hij : G.Adj i j <;> simp [hij] <;> ring
  have hrow : (∑ i : V, ∑ j : V, P i i * P i j) = 0 := by
    simp_rw [← Finset.mul_sum, hc, mul_zero, Finset.sum_const_zero]
  have hcol : (∑ i : V, ∑ j : V, P j j * P j i) = 0 := by
    rw [Finset.sum_comm]
    exact hrow
  have hdiag : ∑ i : V, P i i = P.trace := rfl
  simp only [hpoint, Finset.sum_sub_distrib, Finset.sum_add_distrib]
  rw [← Finset.sum_mul_sum, hrow, hcol, sum_weight G P ht]
  simp_rw [row_squares P ht hp, hdiag]
  unfold slack
  ring

omit [Fintype V] [DecidableEq V] in
theorem cost_difference (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (i j : V) :
    cost G P j i - cost G P i j = P i i - P j j := by
  change (P i i - P j i - weight G P j i) - (P j j - P i j - weight G P i j) = _
  rw [weight_symm G P ht, ht.apply i j]
  ring

theorem cost_min_sq (x y : ℝ) :
    x * y = min x y ^ 2 + max (y - x) 0 * x + max (x - y) 0 * y := by
  rcases le_total x y with h | h
  · rw [min_eq_left h, max_eq_left (sub_nonneg.mpr h), max_eq_right (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h, max_eq_right (sub_nonpos.mpr h), max_eq_left (sub_nonneg.mpr h)]
    ring

/-- Lower bound the slack by an average of the directed cuts and a sum of squares. -/
theorem slack_bound (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hp : P * P = P) (hc : ∀ i : V, ∑ j : V, P i j = 0)
    (D : ℝ) (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, cost G P i j) :
    2 * D + ∑ i : V, ∑ j : V, min (cost G P i j) (cost G P j i) ^ 2 ≤ 2 * slack G P := by
  have havg := layer_bound (fun i => P i i) (cost G P) D (diag_bounds P ht hp) hcut
  rw [← cost_identity G P ht hp hc]
  have hid : ∀ i j : V, cost G P i j * cost G P j i =
      min (cost G P i j) (cost G P j i) ^ 2 +
      max (P i i - P j j) 0 * cost G P i j +
      max (P j j - P i i) 0 * cost G P j i := by
    intro i j
    rw [cost_min_sq, cost_difference G P ht i j, cost_difference G P ht j i]
  simp_rw [hid, Finset.sum_add_distrib]
  conv_rhs => enter [2]; rw [Finset.sum_comm]
  linarith

theorem slack_nonneg_at_min (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hp : P * P = P) (hc : ∀ i : V, ∑ j : V, P i j = 0)
    (D : ℝ) (hmin : slack G P ≤ D)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, cost G P i j) :
    0 ≤ D := by
  have hr := slack_bound G P ht hp hc D hcut
  have hn (i : V) : 0 ≤ ∑ j : V, min (cost G P i j) (cost G P j i) ^ 2 :=
    sum_nonneg (fun _ _ => sq_nonneg _)
  have hz : (∑ i : V, ∑ j : V, min (cost G P i j) (cost G P j i) ^ 2) = 0 :=
    le_antisymm (by linarith) (sum_nonneg (fun i _ => hn i))
  have hpairs (i j : V) : cost G P i j * cost G P j i = 0 := by
    have hi := (sum_eq_zero_iff_of_nonneg (fun i _ => hn i)).mp hz i (mem_univ i)
    have hij := (sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)).mp hi j (mem_univ j)
    have hm : min (cost G P i j) (cost G P j i) = 0 := by nlinarith
    rcases le_total (cost G P i j) (cost G P j i) with h | h
    · rw [min_eq_left h] at hm
      rw [hm, zero_mul]
    · rw [min_eq_right h] at hm
      rw [hm, mul_zero]
  have he := cost_identity G P ht hp hc
  simp only [hpairs, Finset.sum_const_zero] at he
  linarith

end BrouwerIntegral
end
