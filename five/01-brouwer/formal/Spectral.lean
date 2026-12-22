import Core
/-! Spectral cutoff for a symmetric idempotent test matrix against the Laplacian spectrum. -/
noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

omit [DecidableEq V] in
/-- Diagonal entries of a symmetric idempotent real matrix lie in `[0, 1]`. -/
theorem sp_diag_mem_Icc (Q : Matrix V V ℝ) (hQt : Qᵀ = Q) (hQ2 : Q * Q = Q) (i : V) :
    0 ≤ Q i i ∧ Q i i ≤ 1 := by
  have hsq : Q i i = ∑ j, Q i j ^ 2 := by
    have h := congrFun (congrFun hQ2 i) i
    rw [Matrix.mul_apply] at h
    rw [← h]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hji : Q j i = Q i j := by
      have := congrFun (congrFun hQt i) j
      simpa [Matrix.transpose_apply] using this
    rw [hji, sq]
  have h0 : 0 ≤ Q i i := by
    rw [hsq]; exact Finset.sum_nonneg fun j _ => sq_nonneg _
  have h1 : Q i i ^ 2 ≤ Q i i := by
    conv_rhs => rw [hsq]
    exact Finset.single_le_sum (f := fun j => Q i j ^ 2) (fun j _ => sq_nonneg _)
      (Finset.mem_univ i)
  exact ⟨h0, by nlinarith⟩

/-- Shifted trace bound in an orthonormal eigenbasis: a cutoff set `s` carrying the eigenvalues
above `c` bounds the shifted trace of a symmetric idempotent matrix. -/
theorem sp_trace_shift_le_of_eq (P U : Matrix V V ℝ) (ev : V → ℝ) (hPt : Pᵀ = P)
    (hP2 : P * P = P) (hU : U * Uᵀ = 1) (c : ℝ) (s : Finset V)
    (hge : ∀ i ∈ s, c ≤ ev i) (hle : ∀ i ∉ s, ev i ≤ c) :
    (P * (U * diagonal ev * Uᵀ)).trace - c * P.trace ≤ ∑ i ∈ s, (ev i - c) := by
  obtain ⟨Q, hQ⟩ : ∃ Q : Matrix V V ℝ, Q = Uᵀ * P * U := ⟨_, rfl⟩
  have hQ2 : Q * Q = Q := by
    calc Q * Q = Uᵀ * P * (U * Uᵀ) * P * U := by simp only [hQ, Matrix.mul_assoc]
      _ = Uᵀ * (P * P) * U := by rw [hU]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      _ = Q := by rw [hP2, hQ]
  have hQt : Qᵀ = Q := by
    rw [hQ]
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, hPt, Matrix.mul_assoc]
  have htrPL : (P * (U * diagonal ev * Uᵀ)).trace = ∑ i, Q i i * ev i := by
    have e1 : P * (U * diagonal ev * Uᵀ) = (P * U * diagonal ev) * Uᵀ := by
      simp only [Matrix.mul_assoc]
    have e2 : Uᵀ * (P * U * diagonal ev) = Q * diagonal ev := by
      simp only [hQ, Matrix.mul_assoc]
    rw [e1, Matrix.trace_mul_comm, e2]
    simp [Matrix.trace, Matrix.mul_diagonal]
  have htrP : P.trace = ∑ i, Q i i := by
    have : P.trace = Q.trace := by
      rw [hQ, Matrix.trace_mul_comm, ← Matrix.mul_assoc, hU, Matrix.one_mul]
    rw [this]; rfl
  rw [htrPL, htrP, Finset.mul_sum, ← Finset.sum_sub_distrib]
  calc ∑ i, (Q i i * ev i - c * Q i i)
      ≤ ∑ i, (if i ∈ s then ev i - c else 0) := by
        refine Finset.sum_le_sum fun i _ => ?_
        obtain ⟨h0, h1⟩ := sp_diag_mem_Icc Q hQt hQ2 i
        split_ifs with hi
        · have := hge i hi; nlinarith
        · have := hle i hi; nlinarith
    _ = ∑ i ∈ s, (ev i - c) := Fintype.sum_ite_mem s _

/-- Laplacian form of the shifted trace bound. -/
theorem sp_trace_shift_le (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (hPt : P.IsSymm) (hP2 : P * P = P) (c : ℝ) (s : Finset V)
    (hge : ∀ i ∈ s, c ≤ (G.isHermitian_lapMatrix ℝ).eigenvalues i)
    (hle : ∀ i ∉ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i ≤ c) :
    (P * G.lapMatrix ℝ).trace - c * P.trace ≤
      ∑ i ∈ s, ((G.isHermitian_lapMatrix ℝ).eigenvalues i - c) := by
  have hspec : G.lapMatrix ℝ = ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ) *
      diagonal (G.isHermitian_lapMatrix ℝ).eigenvalues *
      ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ)ᵀ := by
    have h := (G.isHermitian_lapMatrix ℝ).spectral_theorem
    rw [Unitary.conjStarAlgAut_apply, RCLike.ofReal_real_eq_id, Function.id_comp,
      Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] at h
    exact h
  have hU : ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ) *
      ((G.isHermitian_lapMatrix ℝ).eigenvectorUnitary : Matrix V V ℝ)ᵀ = 1 := by
    rw [← Matrix.conjTranspose_eq_transpose_of_trivial, ← Matrix.star_eq_conjTranspose]
    exact Unitary.coe_mul_star_self _
  have h := sp_trace_shift_le_of_eq P _ _ hPt.eq hP2 hU c s hge hle
  rwa [← hspec] at h

/-- The spectral cutoff: when `s` carries exactly the eigenvalues above the integer threshold `r`
and has size `r` or `r - 1`, its gap is bounded by the shifted trace of any symmetric idempotent
test matrix. -/
theorem spectral_cutoff (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (hPt : P.IsSymm) (hP2 : P * P = P) (r : ℕ) (s : Finset V)
    (hs : s.card = r ∨ s.card + 1 = r)
    (hge : ∀ i ∈ s, (r : ℝ) ≤ (G.isHermitian_lapMatrix ℝ).eigenvalues i)
    (hle : ∀ i ∉ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i ≤ (r : ℝ)) :
    gap G s ≤ (G.edgeFinset.card : ℝ) - (r : ℝ) * ((r : ℝ) - 1) / 2 + (r : ℝ) * P.trace -
      (P * G.lapMatrix ℝ).trace := by
  have hmain := sp_trace_shift_le G P hPt hP2 (r : ℝ) s hge hle
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at hmain
  have key : (s.card : ℝ) * (s.card + 1) / 2 - (s.card : ℝ) * r =
      -((r : ℝ) * ((r : ℝ) - 1) / 2) := by
    rcases hs with h | h
    · rw [h]; ring
    · rw [← h]; push_cast; ring
  unfold gap
  linarith

end BrouwerIntegral
end
