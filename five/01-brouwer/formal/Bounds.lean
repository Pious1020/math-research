import Cut
import Inertia
import Spectral

noncomputable section
open Finset Matrix
namespace BrouwerIntegral

variable {V : Type} [Fintype V] [DecidableEq V]

def energy (H : SimpleGraph V) [DecidableRel H.Adj] (x : V → ℝ) (i j : V) : ℝ :=
  if H.Adj i j then (x i - x j)^2 else 0

omit [Fintype V] [DecidableEq V] in
theorem energy_symm (H : SimpleGraph V) [DecidableRel H.Adj] (x : V → ℝ) (i j : V) :
    energy H x j i = energy H x i j := by
  unfold energy
  simp only [H.adj_comm j i, sub_sq_comm (x j) (x i)]

omit [Fintype V] [DecidableEq V] in
theorem energy_nonneg (H : SimpleGraph V) [DecidableRel H.Adj] (x : V → ℝ) (i j : V) :
    0 ≤ energy H x i j := by
  unfold energy
  split <;> positivity

theorem energy_eq (H : SimpleGraph V) [DecidableRel H.Adj] (x : V → ℝ) (S : Finset V) :
    x ⬝ᵥ (H.lapMatrix ℝ *ᵥ x) =
    ((∑ i ∈ S, ∑ j ∈ S, energy H x i j) + 2 * (∑ i ∈ S, ∑ j ∈ Sᶜ, energy H x i j) +
     ∑ i ∈ Sᶜ, ∑ j ∈ Sᶜ, energy H x i j) / 2 := by
  rw [← block_sum S (energy H x) (energy_symm H x)]
  rw [← Matrix.toLinearMap₂'_apply', SimpleGraph.lapMatrix_toLinearMap₂']
  rfl

theorem upper_form (G : SimpleGraph V) (S : Finset V) [DecidableRel (filled G S).Adj]
    (x : V → ℝ) (h : ∀ i ∈ S, x i = 0) :
    x ⬝ᵥ ((filled G S).lapMatrix ℝ *ᵥ x) ≤ S.card * (x ⬝ᵥ x) := by
  rw [energy_eq _ x S]
  have ha : (∑ i ∈ S, ∑ j ∈ S, energy (filled G S) x i j) = 0 := by
    exact sum_eq_zero fun i hi => sum_eq_zero fun j hj => by simp [energy,h i hi,h j hj]
  have hb : (∑ i ∈ Sᶜ, ∑ j ∈ Sᶜ, energy (filled G S) x i j) = 0 :=
    sum_eq_zero fun i hi => sum_eq_zero fun j hj =>
      if_neg (filled_right G S (mem_compl.mp hi) (mem_compl.mp hj))
  have hx : (∑ i ∈ S, ∑ j ∈ Sᶜ, energy (filled G S) x i j) ≤ S.card * (x ⬝ᵥ x) := by
    calc
      _ ≤ ∑ _i ∈ S, ∑ j ∈ Sᶜ, x j ^ 2 := by
        refine sum_le_sum fun i hi => sum_le_sum fun j _ => ?_
        unfold energy
        rw [h i hi]
        split
        · simp
        · exact sq_nonneg _
      _ ≤ ∑ _i ∈ S, ∑ j : V, x j ^ 2 :=
        sum_le_sum fun _ _ => sum_le_sum_of_subset_of_nonneg (subset_univ _) fun j _ _ => sq_nonneg _
      _ = _ := by simp [sq, dotProduct, nsmul_eq_mul]
  rw [ha, hb]
  linarith

theorem lower_form (G : SimpleGraph V) (S : Finset V) [DecidableRel (filled G S).Adj]
    (x : V → ℝ) (h : ∀ i ∈ Sᶜ, x i = 0) (hz : ∑ i ∈ S, x i = 0) :
    x ⬝ᵥ ((filled G S).lapMatrix ℝ *ᵥ x) ≥ S.card * (x ⬝ᵥ x) := by
  rw [energy_eq _ x S]
  have hb : (∑ i ∈ Sᶜ, ∑ j ∈ Sᶜ, energy (filled G S) x i j) = 0 :=
    sum_eq_zero fun i hi => sum_eq_zero fun j hj =>
      if_neg (filled_right G S (mem_compl.mp hi) (mem_compl.mp hj))
  have hx : 0 ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, energy (filled G S) x i j :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => energy_nonneg _ _ _ _
  have hs : (x ⬝ᵥ x) = ∑ i ∈ S, x i ^ 2 := by
    rw [dotProduct, ← S.sum_add_sum_compl (fun i => x i * x i)]
    have he : (∑ i ∈ Sᶜ, x i * x i) = 0 := sum_eq_zero fun i hi => by simp [h i hi]
    simp only [he, add_zero, sq]
  have ha : (∑ i ∈ S, ∑ j ∈ S, energy (filled G S) x i j) =
      2 * S.card * ∑ i ∈ S, x i ^ 2 := by
    calc
      _ = ∑ i ∈ S, ∑ j ∈ S, (x i ^ 2 + x j ^ 2 - 2 * (x i * x j)) := by
        refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
        unfold energy
        by_cases hij : i = j
        · subst j
          simp
          ring
        · rw [if_pos ((filled_left G S hi hj).mpr hij)]
          ring
      _ = _ := by
        simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
          nsmul_eq_mul, ← Finset.mul_sum, hz, mul_zero]
        ring
  rw [ha, hb, hs]
  linarith

omit [DecidableEq V] in
/-- The indices strictly above the cut level can be padded by ties to one of
the two ranks at which the triangular correction vanishes. -/
theorem select_card (f : V → ℝ) (r : ℕ)
    (hu : (univ.filter (fun i => (r : ℝ) < f i)).card ≤ r)
    (hl : (univ.filter (fun i => f i < (r : ℝ))).card + r ≤ Fintype.card V + 1) :
    ∃ s : Finset V, (s.card = r ∨ s.card + 1 = r) ∧
      (∀ i ∈ s, (r : ℝ) ≤ f i) ∧ (∀ i ∉ s, f i ≤ (r : ℝ)) := by
  classical
  let a := univ.filter (fun i => (r : ℝ) < f i)
  let b := univ.filter (fun i => (r : ℝ) ≤ f i)
  have hsub : a ⊆ b := by
    intro i hi
    exact mem_filter.mpr ⟨mem_univ i, (mem_filter.mp hi).2.le⟩
  have hcount : (univ.filter (fun i => f i < (r : ℝ))).card + b.card = Fintype.card V := by
    simpa [b, not_lt] using (univ : Finset V).card_filter_add_card_filter_not
      (fun i => f i < (r : ℝ))
  have hmax : r ≤ b.card + 1 := by omega
  have ha : a.card ≤ r := hu
  obtain ⟨s,h1,h2,h3⟩ := exists_subsuperset_card_eq hsub
    (le_min ha (card_le_card hsub)) (min_le_right _ _)
  refine ⟨s, by omega, fun i hi => (mem_filter.mp (h2 hi)).2, ?_⟩
  exact fun i hi => le_of_not_gt fun hv => hi (h1 (mem_filter.mpr ⟨mem_univ i, hv⟩))

theorem selection (G : SimpleGraph V) (S : Finset V) [DecidableRel (filled G S).Adj] :
    ∃ s : Finset V, (s.card = S.card ∨ s.card + 1 = S.card) ∧
      (∀ i ∈ s, (S.card : ℝ) ≤ ((filled G S).isHermitian_lapMatrix ℝ).eigenvalues i) ∧
      (∀ i ∉ s, ((filled G S).isHermitian_lapMatrix ℝ).eigenvalues i ≤ (S.card : ℝ)) := by
  apply select_card
  · let B : (V → ℝ) →ₗ[ℝ] (S → ℝ) := LinearMap.pi (fun i => LinearMap.proj (i : V))
    have hu := upper_count _ ((filled G S).isHermitian_lapMatrix ℝ) B S.card (by
      intro x hx
      exact upper_form G S x (fun i hi => congrFun hx ⟨i,hi⟩))
    rwa [Fintype.card_coe] at hu
  · let B : (V → ℝ) →ₗ[ℝ] (Option ↥(Sᶜ) → ℝ) :=
      LinearMap.pi fun
        | none => ∑ i ∈ S, LinearMap.proj i
        | some i => LinearMap.proj (i : V)
    have hl := lower_count _ ((filled G S).isHermitian_lapMatrix ℝ) B S.card (by
      intro x hx
      apply lower_form G S x (fun i hi => congrFun hx (some ⟨i,hi⟩))
      have h0 := congrFun hx none
      simpa [B, LinearMap.sum_apply] using h0)
    rw [Fintype.card_option, Fintype.card_coe] at hl
    have := S.card_compl_add_card
    omega

theorem cut_bounded (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hp : P * P = P) (hc : ∀ i : V, ∑ j : V, P i j = 0)
    (D : ℝ) (hmin : ∀ (H : SimpleGraph V) [DecidableRel H.Adj] (s : Finset V), D ≤ gap H s)
    (S : Finset V) : D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, cost G P i j := by
  classical
  obtain ⟨s,hs,hge,hle⟩ := selection G S
  rw [cost_cut G P ht hc S]
  exact (hmin _ s).trans (spectral_cutoff _ P ht hp S.card s hs hge hle)

end BrouwerIntegral
end
