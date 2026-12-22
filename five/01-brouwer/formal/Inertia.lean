import Core
/-! Generic finite-dimensional inertia bounds for Hermitian real matrices. -/
noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

omit [DecidableEq V] in
/-- Dot product of two combinations of an orthonormal family. -/
theorem inr_dot_comb {ι : Type} [Fintype ι] [DecidableEq ι] (v : ι → V → ℝ)
    (horth : ∀ i j, v i ⬝ᵥ v j = if i = j then 1 else 0) (c d : ι → ℝ) :
    (∑ i, c i • v i) ⬝ᵥ (∑ j, d j • v j) = ∑ i, c i * d i := by
  simp only [sum_dotProduct, dotProduct_sum, smul_dotProduct, dotProduct_smul, horth,
    smul_eq_mul, mul_ite, mul_one, mul_zero, Fintype.sum_ite_eq']
  exact sum_congr rfl fun i _ => mul_comm _ _

omit [DecidableEq V] in
/-- Core inertia bound: an orthonormal family of eigenvectors with eigenvalues strictly above
`r` injects through `B` whenever the form is bounded by `r` on the kernel of `B`. -/
theorem inr_core {ι W : Type} [Fintype ι] [DecidableEq ι] [Fintype W] (A : Matrix V V ℝ)
    (v : ι → V → ℝ) (μ : ι → ℝ)
    (horth : ∀ i j, v i ⬝ᵥ v j = if i = j then 1 else 0)
    (heig : ∀ i, A *ᵥ v i = μ i • v i)
    (B : (V → ℝ) →ₗ[ℝ] (W → ℝ)) (r : ℝ) (hμ : ∀ i, r < μ i)
    (h : ∀ x : V → ℝ, B x = 0 → x ⬝ᵥ (A *ᵥ x) ≤ r * (x ⬝ᵥ x)) :
    Fintype.card ι ≤ Fintype.card W := by
  let L : (ι → ℝ) →ₗ[ℝ] (W → ℝ) := B ∘ₗ Fintype.linearCombination ℝ v
  have hL : Function.Injective L := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro c hc
    have hx : B (∑ i, c i • v i) = 0 := by
      simpa [L, Fintype.linearCombination_apply] using hc
    have h1 := h _ hx
    have hAx : A *ᵥ (∑ i, c i • v i) = ∑ i, (c i * μ i) • v i := by
      simp only [mulVec_sum, mulVec_smul, heig, smul_smul]
    rw [hAx, inr_dot_comb v horth, inr_dot_comb v horth] at h1
    have h2 : ∑ i, c i * c i * (μ i - r) ≤ 0 := by
      have e : ∑ i, c i * c i * (μ i - r) = ∑ i, c i * (c i * μ i) - r * ∑ i, c i * c i := by
        rw [mul_sum, ← sum_sub_distrib]
        exact sum_congr rfl fun i _ => by ring
      linarith
    have hnn : ∀ i ∈ (univ : Finset ι), 0 ≤ c i * c i * (μ i - r) := fun i _ =>
      mul_nonneg (mul_self_nonneg _) (sub_nonneg.mpr (hμ i).le)
    have h3 := (sum_eq_zero_iff_of_nonneg hnn).mp (le_antisymm h2 (sum_nonneg hnn))
    funext i
    have h4 := h3 i (mem_univ i)
    have hne : μ i - r ≠ 0 := (sub_pos.mpr (hμ i)).ne'
    simpa [hne] using h4
  have := LinearMap.finrank_le_finrank_of_injective hL
  simpa [Module.finrank_fintype_fun_eq_card] using this

/-- The eigenvector basis of a Hermitian real matrix is orthonormal for the dot product. -/
theorem inr_orth (A : Matrix V V ℝ) (hA : A.IsHermitian) (i j : V) :
    ⇑(hA.eigenvectorBasis i) ⬝ᵥ ⇑(hA.eigenvectorBasis j) = if i = j then 1 else 0 := by
  have := orthonormal_iff_ite.mp hA.eigenvectorBasis.orthonormal i j
  rw [EuclideanSpace.inner_eq_star_dotProduct] at this
  simpa [dotProduct_comm] using this

/-- The restricted eigenvector family is orthonormal. -/
theorem inr_orth_sub (A : Matrix V V ℝ) (hA : A.IsHermitian) (p : V → Prop)
    (i j : {i // p i}) :
    ⇑(hA.eigenvectorBasis i.1) ⬝ᵥ ⇑(hA.eigenvectorBasis j.1) = if i = j then 1 else 0 := by
  rw [inr_orth A hA]
  exact if_congr Subtype.ext_iff.symm rfl rfl

theorem upper_count {W : Type} [Fintype W] (A : Matrix V V ℝ) (hA : A.IsHermitian)
    (B : (V → ℝ) →ₗ[ℝ] (W → ℝ)) (r : ℝ)
    (h : ∀ x : V → ℝ, B x = 0 → x ⬝ᵥ (A *ᵥ x) ≤ r * (x ⬝ᵥ x)) :
    (univ.filter (fun i => r < hA.eigenvalues i)).card ≤ Fintype.card W := by
  rw [← Fintype.card_subtype]
  exact inr_core A (fun i : {i // r < hA.eigenvalues i} => ⇑(hA.eigenvectorBasis i.1))
    (fun i => hA.eigenvalues i.1) (inr_orth_sub A hA _)
    (fun i => hA.mulVec_eigenvectorBasis i.1) B r (fun i => i.2) h

theorem lower_count {W : Type} [Fintype W] (A : Matrix V V ℝ) (hA : A.IsHermitian)
    (B : (V → ℝ) →ₗ[ℝ] (W → ℝ)) (r : ℝ)
    (h : ∀ x : V → ℝ, B x = 0 → x ⬝ᵥ (A *ᵥ x) ≥ r * (x ⬝ᵥ x)) :
    (univ.filter (fun i => hA.eigenvalues i < r)).card ≤ Fintype.card W := by
  rw [← Fintype.card_subtype]
  refine inr_core (-A) (fun i : {i // hA.eigenvalues i < r} => ⇑(hA.eigenvectorBasis i.1))
    (fun i => -hA.eigenvalues i.1) (inr_orth_sub A hA _) (fun i => ?_) B (-r)
    (fun i => neg_lt_neg i.2) (fun x hx => ?_)
  · rw [neg_mulVec, hA.mulVec_eigenvectorBasis, neg_smul]
  · have h1 := h x hx
    rw [neg_mulVec, dotProduct_neg]
    linarith

end BrouwerIntegral
end
