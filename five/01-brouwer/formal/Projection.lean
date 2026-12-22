import Core
noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

/-- Abstract linear algebra core: orthogonal diagonalisation gives a projection. -/
theorem pr_core (L U : Matrix V V ℝ) (lam : V → ℝ) (hU : Uᵀ * U = 1)
    (hL : L = U * diagonal lam * Uᵀ) (h1 : L *ᵥ (fun _ => (1 : ℝ)) = 0) (t : Finset V)
    (ht : ∀ i ∈ t, 0 < lam i) :
    ∃ P : Matrix V V ℝ, P.IsSymm ∧ P * P = P ∧ (∀ i : V, ∑ j : V, P i j = 0) ∧
      P.trace = (t.card : ℝ) ∧ (P * L).trace = ∑ i ∈ t, lam i := by
  set d : V → ℝ := fun i => if i ∈ t then 1 else 0 with hd
  have key : ∀ X : Matrix V V ℝ, Uᵀ * (U * X) = X := fun X => by
    rw [← Matrix.mul_assoc, hU, Matrix.one_mul]
  have hdd : diagonal d * diagonal d = diagonal d := by
    rw [Matrix.diagonal_mul_diagonal]
    congr 1
    funext i
    by_cases h : i ∈ t <;> simp [hd, h]
  refine ⟨U * diagonal d * Uᵀ, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Matrix.IsSymm
    rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose,
      Matrix.diagonal_transpose, Matrix.mul_assoc]
  · simp only [Matrix.mul_assoc, key]
    rw [← Matrix.mul_assoc (diagonal d) (diagonal d), hdd]
  · intro i
    have h3 : Uᵀ * L = diagonal lam * Uᵀ := by
      rw [hL, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hU, Matrix.one_mul]
    have hw : ∀ k, lam k * (Uᵀ *ᵥ fun _ => (1 : ℝ)) k = 0 := by
      intro k
      have h2 : Uᵀ *ᵥ (L *ᵥ fun _ => (1 : ℝ)) = 0 := by rw [h1, Matrix.mulVec_zero]
      have h4 := congrFun h2 k
      rw [Matrix.mulVec_mulVec, h3, ← Matrix.mulVec_mulVec, Matrix.mulVec_diagonal] at h4
      simpa using h4
    have hP : (U * diagonal d * Uᵀ) *ᵥ (fun _ => (1 : ℝ)) = 0 := by
      rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
      have : diagonal d *ᵥ (Uᵀ *ᵥ fun _ => (1 : ℝ)) = 0 := by
        funext k
        rw [Matrix.mulVec_diagonal]
        by_cases hk : k ∈ t
        · have hz : (Uᵀ *ᵥ fun _ => (1 : ℝ)) k = 0 := by
            rcases mul_eq_zero.mp (hw k) with h | h
            · exact absurd h (ht k hk).ne'
            · exact h
          simp [hz]
        · simp [hd, hk]
      rw [this, Matrix.mulVec_zero]
    have := congrFun hP i
    simpa [Matrix.mulVec, dotProduct] using this
  · rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, hU, Matrix.one_mul, Matrix.trace_diagonal]
    simp [hd]
  · have : U * diagonal d * Uᵀ * L = U * (diagonal d * diagonal lam) * Uᵀ := by
      rw [hL]
      simp only [Matrix.mul_assoc, key]
    rw [this, Matrix.trace_mul_comm, ← Matrix.mul_assoc, hU, Matrix.one_mul,
      Matrix.diagonal_mul_diagonal, Matrix.trace_diagonal]
    simp [hd, ite_mul]

/-- Spectral decomposition of the Laplacian with a real orthogonal eigenvector matrix. -/
theorem pr_spectral (G : SimpleGraph V) [DecidableRel G.Adj] :
    G.lapMatrix ℝ =
      ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ) *
        diagonal (G.isHermitian_lapMatrix ℝ).eigenvalues *
        ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ)ᵀ := by
  conv_lhs => rw [(G.isHermitian_lapMatrix ℝ).spectral_theorem]
  simp [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
    Matrix.conjTranspose_eq_transpose_of_trivial]

/-- The eigenvector matrix of the Laplacian is orthogonal. -/
theorem pr_orth (G : SimpleGraph V) [DecidableRel G.Adj] :
    ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ)ᵀ *
      ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ) = 1 := by
  have h := Unitary.coe_star_mul_self (G.isHermitian_lapMatrix ℝ).eigenvectorUnitary
  simpa [Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] using h

/-- For every spectral selection `s` there is a symmetric idempotent `P` with zero row sums
(the projection onto the span of the selected eigenvectors with positive eigenvalue) whose
slack is at most `gap G s`. -/
theorem realize_gap (G : SimpleGraph V) [DecidableRel G.Adj] (s : Finset V) :
    ∃ P : Matrix V V ℝ, P.IsSymm ∧ P * P = P ∧ (∀ i : V, ∑ j : V, P i j = 0) ∧
      slack G P ≤ gap G s := by
  set lam := (G.isHermitian_lapMatrix ℝ).eigenvalues with hlam
  obtain ⟨P, hsymm, hidem, hrow, htr, htrL⟩ :=
    pr_core (G.lapMatrix ℝ)
      ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ) lam (pr_orth G)
      (pr_spectral G) (SimpleGraph.lapMatrix_mulVec_const_eq_zero G)
      (s.filter fun i => 0 < lam i) (fun i hi => (Finset.mem_filter.mp hi).2)
  refine ⟨P, hsymm, hidem, hrow, ?_⟩
  have hsub : (s.filter fun i => 0 < lam i) ⊆ s := Finset.filter_subset _ _
  have hcard : ((s.filter fun i => 0 < lam i).card : ℝ) ≤ (s.card : ℝ) := by
    exact_mod_cast Finset.card_le_card hsub
  have hnonpos : ∑ i ∈ s.filter (fun i => ¬ 0 < lam i), lam i ≤ 0 :=
    Finset.sum_nonpos fun i hi => not_lt.mp (Finset.mem_filter.mp hi).2
  have hsplit := Finset.sum_filter_add_sum_filter_not s (fun i => 0 < lam i) lam
  have hm0 : (0 : ℝ) ≤ ((s.filter fun i => 0 < lam i).card : ℝ) := Nat.cast_nonneg _
  unfold slack gap
  rw [htr, htrL]
  nlinarith

end BrouwerIntegral
end
