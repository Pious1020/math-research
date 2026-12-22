import Accounting

noncomputable section
open Finset Matrix
namespace BrouwerIntegral

variable {V : Type}

/-- Make S a clique, keep the original edges of the cut and remove all other edges. -/
def filled (G : SimpleGraph V) (S : Finset V) : SimpleGraph V :=
  SimpleGraph.fromRel fun i j => i ∈ S ∧ (j ∈ S ∨ G.Adj i j)

theorem filled_left (G : SimpleGraph V) (S : Finset V) {i j : V} (hi : i ∈ S) (hj : j ∈ S) :
    (filled G S).Adj i j ↔ i ≠ j := by
  simp [filled, SimpleGraph.fromRel_adj, hi, hj]

theorem filled_right (G : SimpleGraph V) (S : Finset V) {i j : V} (hi : i ∉ S) (hj : j ∉ S) :
    ¬ (filled G S).Adj i j := by
  simp [filled, SimpleGraph.fromRel_adj, hi, hj]

theorem filled_cross (G : SimpleGraph V) (S : Finset V) {i j : V} (hi : i ∈ S) (hj : j ∉ S) :
    (filled G S).Adj i j ↔ G.Adj i j := by
  have hn : i ≠ j := by rintro rfl; contradiction
  simp [filled, SimpleGraph.fromRel_adj, hi, hj, hn]

variable [Fintype V] [DecidableEq V]

theorem block_sum (S : Finset V) (f : V → V → ℝ) (hs : ∀ i j, f j i = f i j) :
    (∑ i : V, ∑ j : V, f i j) =
    (∑ i ∈ S, ∑ j ∈ S, f i j) + 2 * (∑ i ∈ S, ∑ j ∈ Sᶜ, f i j) +
    ∑ i ∈ Sᶜ, ∑ j ∈ Sᶜ, f i j := by
  have hc : (∑ i ∈ Sᶜ, ∑ j ∈ S, f i j) = ∑ i ∈ S, ∑ j ∈ Sᶜ, f i j := by
    rw [Finset.sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => hs j i
  rw [← S.sum_add_sum_compl (fun i => ∑ j : V, f i j)]
  simp_rw [← S.sum_add_sum_compl (f _), Finset.sum_add_distrib]
  rw [hc]
  ring

theorem filled_weight (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (S : Finset V) [DecidableRel (filled G S).Adj] :
    (∑ i : V, ∑ j : V, weight (filled G S) P i j) =
    2 * S.card * (∑ i ∈ S, P i i) - 2 * (∑ i ∈ S, ∑ j ∈ S, P i j) -
    (S.card : ℝ) * (S.card - (1 : ℝ)) + 2 * ∑ i ∈ S, ∑ j ∈ Sᶜ, weight G P i j := by
  rw [block_sum S _ (weight_symm _ _ ht)]
  have hb : (∑ i ∈ Sᶜ, ∑ j ∈ Sᶜ, weight (filled G S) P i j) = 0 := by
    refine sum_eq_zero fun i hi => sum_eq_zero fun j hj => ?_
    exact if_neg (filled_right G S (mem_compl.mp hi) (mem_compl.mp hj))
  have hx : (∑ i ∈ S, ∑ j ∈ Sᶜ, weight (filled G S) P i j) =
      ∑ i ∈ S, ∑ j ∈ Sᶜ, weight G P i j := by
    refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
    exact if_congr (filled_cross G S hi (mem_compl.mp hj)) rfl rfl
  have ha : (∑ i ∈ S, ∑ j ∈ S, weight (filled G S) P i j) =
      ∑ i ∈ S, ∑ j ∈ S, (P i i + P j j - 2 * P i j - 1 + if i = j then 1 else 0) := by
    refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
    unfold weight
    by_cases he : i = j
    · subst j
      simp
      ring
    · simp [he, (filled_left G S hi hj).mpr he]
  have heq : (∑ i ∈ S, ∑ j ∈ S, if i = j then (1 : ℝ) else 0) = S.card := by
    apply Eq.trans (b := ∑ _i ∈ S, (1 : ℝ))
    · exact sum_congr rfl fun i hi => by simp [hi]
    · simp
  rw [hb, hx, ha]
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [heq]
  simp only [Finset.sum_const, nsmul_eq_mul, ← Finset.mul_sum]
  ring

theorem cost_cut (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hc : ∀ i : V, ∑ j : V, P i j = 0)
    (S : Finset V) [DecidableRel (filled G S).Adj] :
    (∑ i ∈ S, ∑ j ∈ Sᶜ, cost G P i j) =
    ((filled G S).edgeFinset.card : ℝ) - (S.card : ℝ) * ((S.card : ℝ) - 1) / 2 +
      (S.card : ℝ) * P.trace - (P * (filled G S).lapMatrix ℝ).trace := by
  have hwt := (sum_weight (filled G S) P ht).symm.trans (filled_weight G P ht S)
  have hdiag : (∑ i ∈ S, P i i) + (∑ i ∈ Sᶜ, P i i) = P.trace :=
    S.sum_add_sum_compl (fun i => P i i)
  have hblock : (∑ i ∈ S, ∑ j ∈ S, P i j) + (∑ i ∈ S, ∑ j ∈ Sᶜ, P i j) = 0 := by
    rw [← Finset.sum_add_distrib]
    refine sum_eq_zero fun i _ => ?_
    exact (S.sum_add_sum_compl (P i)).trans (hc i)
  change ∑ i ∈ S, ∑ j ∈ Sᶜ, (P j j - P i j - weight G P i j) = _
  simp only [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]
  rw [← hdiag]
  linarith

end BrouwerIntegral
end
