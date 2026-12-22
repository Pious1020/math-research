import Mathlib.Combinatorics.SimpleGraph.LapMatrix
import Mathlib.Combinatorics.SimpleGraph.DegreeSum
import Mathlib.Combinatorics.SimpleGraph.Finite
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Eigenspace.Matrix
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Brouwer's inequality for graphs, case `k = 1`

Unconditional statement for a finite simple graph `G` on vertex type `V` with
`m = #G.edgeFinset` edges and Laplacian `L = D - A = SimpleGraph.lapMatrix R`:

* every real eigenvector equation `L x = μ x`, `x ≠ 0`, forces `μ ≤ m + 1`
  (`eigenvalue_le_card_edgeFinset_add_one`);
* hence every eigenvalue is at most `m + 1`, stated for `Module.End.HasEigenvalue`
  (`hasEigenvalue_le_card_edgeFinset_add_one`), `spectrum ℝ`
  (`spectrum_le_card_edgeFinset_add_one`), `Matrix.IsHermitian.eigenvalues` and
  `eigenvalues₀` (`eigenvalues_le_card_edgeFinset_add_one`,
  `eigenvalues₀_le_card_edgeFinset_add_one`; in particular `μ₁ ≤ m + 1`), and for the
  complex Laplacian (`spectrum_complex_le_card_edgeFinset_add_one`);
* the `|s| = 1` slice of the full Brouwer statement (`brouwer_card_one`);
* the bound is attained by `K₂` (`sharp_K2`).

Proof (Anderson–Morley style).  Pick `x ≠ 0` with `L x = μ x`.  Among ordered adjacent
pairs `(u, v)` choose one maximizing `M = x u - x v` (the pair set is symmetric, so this is
the maximum of `|x a - x b|` over edges).  Subtracting the eigen-equations at `u` and `v`
gives `μ M ≤ (deg u + deg v) M`.  If `M > 0`, then `μ ≤ deg u + deg v`; if `M = 0`, `x`
is constant along edges, so `L x = 0` and `μ = 0`.  Finally, for an edge `uv` the edges at `u`
and the edges at `v` overlap only in `s(u, v)`, so `deg u + deg v ≤ m + 1`.
Only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`) are used: see the
`#print axioms` lines at the end.
-/

namespace BrouwerGraph

open Finset Matrix

variable {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]

/-- `(L x)_a = ∑_{w ∼ a} (x_a - x_w)`. -/
lemma lapMatrix_mulVec_apply_eq_sum {R : Type*} [NonAssocRing R] (x : V → R) (a : V) :
    (G.lapMatrix R *ᵥ x) a = ∑ w ∈ G.neighborFinset a, (x a - x w) := by
  rw [G.lapMatrix_mulVec_apply, Finset.sum_sub_distrib, Finset.sum_const,
    SimpleGraph.card_neighborFinset_eq_degree, nsmul_eq_mul]

/-- For an edge `uv`, the edges at `u` and the edges at `v` overlap only in `s(u, v)`;
hence `deg u + deg v ≤ m + 1`. -/
lemma degree_add_degree_le {u v : V} (h : G.Adj u v) :
    G.degree u + G.degree v ≤ #G.edgeFinset + 1 := by
  have hsub : G.incidenceFinset u ∪ G.incidenceFinset v ⊆ G.edgeFinset :=
    Finset.union_subset (G.incidenceFinset_subset u) (G.incidenceFinset_subset v)
  have hint : G.incidenceFinset u ∩ G.incidenceFinset v ⊆ {s(u, v)} := by
    intro e he
    rw [Finset.mem_inter, SimpleGraph.mem_incidenceFinset,
      SimpleGraph.mem_incidenceFinset] at he
    rw [Finset.mem_singleton]
    exact (Sym2.mem_and_mem_iff h.ne).1 ⟨he.1.2, he.2.2⟩
  have h1 := Finset.card_union_add_card_inter (G.incidenceFinset u) (G.incidenceFinset v)
  have h2 := Finset.card_le_card hsub
  have h3 := Finset.card_le_card hint
  rw [Finset.card_singleton] at h3
  rw [SimpleGraph.card_incidenceFinset_eq_degree,
    SimpleGraph.card_incidenceFinset_eq_degree] at h1
  omega

/-- Anderson–Morley-type bound: a real eigenvalue of the Laplacian is `0` or is at most
`deg u + deg v` for some edge `uv`. -/
theorem eigenvalue_eq_zero_or_exists_adj {x : V → ℝ} {μ : ℝ} (hx : x ≠ 0)
    (h : G.lapMatrix ℝ *ᵥ x = μ • x) :
    μ = 0 ∨ ∃ u v, G.Adj u v ∧ μ ≤ (G.degree u : ℝ) + G.degree v := by
  have heq : ∀ a, μ * x a = ∑ w ∈ G.neighborFinset a, (x a - x w) := by
    intro a
    have h1 := congrFun h a
    rw [lapMatrix_mulVec_apply_eq_sum, Pi.smul_apply, smul_eq_mul] at h1
    exact h1.symm
  have hzero : (∀ a b, G.Adj a b → x a = x b) → μ = 0 := by
    intro hc
    obtain ⟨a, ha⟩ : ∃ a, x a ≠ 0 := Function.ne_iff.1 hx
    have h1 : μ * x a = 0 := by
      rw [heq a]
      refine Finset.sum_eq_zero fun w hw => ?_
      rw [hc a w (by simpa using hw), sub_self]
    exact (mul_eq_zero.1 h1).resolve_right ha
  by_cases hne : ∃ a b, G.Adj a b
  · obtain ⟨a₀, b₀, hab₀⟩ := hne
    obtain ⟨⟨u, v⟩, huv, hmax⟩ :=
      (Finset.univ.filter fun p : V × V => G.Adj p.1 p.2).exists_max_image
        (fun p => x p.1 - x p.2) ⟨(a₀, b₀), by simpa using hab₀⟩
    have hadj : G.Adj u v := by simpa using huv
    have hM : ∀ a b, G.Adj a b → x a - x b ≤ x u - x v := fun a b hab =>
      hmax (a, b) (by simpa using hab)
    have hM0 : 0 ≤ x u - x v := by
      have := hM v u hadj.symm
      linarith
    have hu : μ * x u ≤ G.degree u * (x u - x v) := by
      rw [heq u]
      calc ∑ w ∈ G.neighborFinset u, (x u - x w)
          ≤ ∑ _w ∈ G.neighborFinset u, (x u - x v) :=
            Finset.sum_le_sum fun w hw => hM u w (by simpa using hw)
        _ = G.degree u * (x u - x v) := by
            rw [Finset.sum_const, SimpleGraph.card_neighborFinset_eq_degree, nsmul_eq_mul]
    have hv : -(G.degree v * (x u - x v)) ≤ μ * x v := by
      rw [heq v]
      calc -(G.degree v * (x u - x v))
          = ∑ _w ∈ G.neighborFinset v, -(x u - x v) := by
            rw [Finset.sum_const, SimpleGraph.card_neighborFinset_eq_degree, nsmul_eq_mul]
            ring
        _ ≤ ∑ w ∈ G.neighborFinset v, (x v - x w) :=
            Finset.sum_le_sum fun w hw => by
              have := hM w v (by simpa using hw : G.Adj v w).symm
              linarith
    have key : μ * (x u - x v) ≤ ((G.degree u : ℝ) + G.degree v) * (x u - x v) := by
      linarith
    rcases hM0.eq_or_lt with h0 | hpos
    · left
      refine hzero fun a b hab => ?_
      have h1 := hM a b hab
      have h2 := hM b a hab.symm
      linarith
    · exact Or.inr ⟨u, v, hadj, le_of_mul_le_mul_right key hpos⟩
  · left
    exact hzero fun a b hab => absurd ⟨a, b, hab⟩ hne

/-- **Brouwer, `k = 1`, eigenvector form.**  If `L x = μ x` with `x ≠ 0`, then `μ ≤ m + 1`. -/
theorem eigenvalue_le_card_edgeFinset_add_one {x : V → ℝ} {μ : ℝ} (hx : x ≠ 0)
    (h : G.lapMatrix ℝ *ᵥ x = μ • x) : μ ≤ #G.edgeFinset + 1 := by
  rcases eigenvalue_eq_zero_or_exists_adj G hx h with h0 | ⟨u, v, huv, hle⟩
  · rw [h0]
    positivity
  · have h1 : ((G.degree u + G.degree v : ℕ) : ℝ) ≤ ((#G.edgeFinset + 1 : ℕ) : ℝ) := by
      exact_mod_cast degree_add_degree_le G huv
    push_cast at h1
    linarith

/-- **Brouwer, `k = 1`, `Module.End.HasEigenvalue` form.** -/
theorem hasEigenvalue_le_card_edgeFinset_add_one {μ : ℝ}
    (h : Module.End.HasEigenvalue (Matrix.toLin' (G.lapMatrix ℝ)) μ) :
    μ ≤ #G.edgeFinset + 1 := by
  obtain ⟨x, hx⟩ := h.exists_hasEigenvector
  have h1 := hx.apply_eq_smul
  rw [Matrix.toLin'_apply] at h1
  exact eigenvalue_le_card_edgeFinset_add_one G hx.2 h1

/-- **Brouwer, `k = 1`, `spectrum` form.** -/
theorem spectrum_le_card_edgeFinset_add_one {μ : ℝ}
    (h : μ ∈ spectrum ℝ (G.lapMatrix ℝ)) : μ ≤ #G.edgeFinset + 1 := by
  rw [← Matrix.spectrum_toLin', ← Module.End.hasEigenvalue_iff_mem_spectrum] at h
  exact hasEigenvalue_le_card_edgeFinset_add_one G h

/-- **Brouwer, `k = 1`, `IsHermitian.eigenvalues` form** (indexed by `V`). -/
theorem eigenvalues_le_card_edgeFinset_add_one (hG : (G.lapMatrix ℝ).IsHermitian) (i : V) :
    hG.eigenvalues i ≤ #G.edgeFinset + 1 :=
  spectrum_le_card_edgeFinset_add_one G (hG.eigenvalues_mem_spectrum_real i)

/-- **Brouwer, `k = 1`, sorted form**: every `hG.eigenvalues₀ i` (the eigenvalues in
antitone order, so `i = 0` is the largest `μ₁ = S₁`) is at most `m + 1(1+1)/2 = m + 1`. -/
theorem eigenvalues₀_le_card_edgeFinset_add_one (hG : (G.lapMatrix ℝ).IsHermitian)
    (i : Fin (Fintype.card V)) : hG.eigenvalues₀ i ≤ #G.edgeFinset + 1 := by
  have := eigenvalues_le_card_edgeFinset_add_one G hG
    ((Fintype.equivOfCardEq (Fintype.card_fin _)) i)
  simpa [Matrix.IsHermitian.eigenvalues] using this

/-- Complex eigenvector form: a real `μ` with `L z = μ z`, `z ≠ 0` over `ℂ` also satisfies
`μ ≤ m + 1` (real and imaginary parts of `z` are real eigenvectors, one of them nonzero). -/
theorem eigenvalue_le_card_edgeFinset_add_one_of_complex {z : V → ℂ} {μ : ℝ} (hz : z ≠ 0)
    (h : G.lapMatrix ℂ *ᵥ z = μ • z) : μ ≤ #G.edgeFinset + 1 := by
  have hre : G.lapMatrix ℝ *ᵥ (fun a => (z a).re) = μ • fun a => (z a).re := by
    ext a
    have h1 := congrArg Complex.re (congrFun h a)
    rw [lapMatrix_mulVec_apply_eq_sum] at h1 ⊢
    simpa [Complex.re_sum] using h1
  have him : G.lapMatrix ℝ *ᵥ (fun a => (z a).im) = μ • fun a => (z a).im := by
    ext a
    have h1 := congrArg Complex.im (congrFun h a)
    rw [lapMatrix_mulVec_apply_eq_sum] at h1 ⊢
    simpa [Complex.im_sum] using h1
  by_cases hx : (fun a => (z a).re) = 0
  · refine eigenvalue_le_card_edgeFinset_add_one G (x := fun a => (z a).im) ?_ him
    intro hy
    refine hz (funext fun a => Complex.ext ?_ ?_)
    · simpa using congrFun hx a
    · simpa using congrFun hy a
  · exact eigenvalue_le_card_edgeFinset_add_one G hx hre

/-- **Brouwer, `k = 1`, complex-spectrum form**: every eigenvalue of the complex Laplacian
is real and at most `m + 1`. -/
theorem spectrum_complex_le_card_edgeFinset_add_one {μ : ℂ}
    (h : μ ∈ spectrum ℂ (G.lapMatrix ℂ)) : ∃ r : ℝ, μ = r ∧ r ≤ #G.edgeFinset + 1 := by
  have hH := G.isHermitian_lapMatrix ℂ
  rw [hH.spectrum_eq_image_range] at h
  obtain ⟨r, ⟨i, rfl⟩, rfl⟩ := h
  refine ⟨hH.eigenvalues i, rfl, ?_⟩
  refine eigenvalue_le_card_edgeFinset_add_one_of_complex G (z := ⇑(hH.eigenvectorBasis i)) ?_
    (hH.mulVec_eigenvectorBasis i)
  exact (WithLp.ofLp_eq_zero 2).ne.2 (hH.eigenvectorBasis.orthonormal.ne_zero i)

/-- The `|s| = 1` slice of the full Brouwer statement as written in `SpectralProblem.Brouwer`
(`BrouwerStatement.lean`; restated here so this file stays self-contained):
`∑_{i ∈ s} μ_i ≤ m + C(|s|+1, 2)` for a singleton `s`. -/
theorem brouwer_card_one {n : ℕ} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (s : Finset (Fin n)) (hs : s.card = 1) :
    (∑ i ∈ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i) ≤
      (G.edgeFinset.card : ℝ) + ((s.card + 1).choose 2 : ℝ) := by
  obtain ⟨i, rfl⟩ := Finset.card_eq_one.1 hs
  have h := eigenvalues_le_card_edgeFinset_add_one G (G.isHermitian_lapMatrix ℝ) i
  simpa using h

/-- Sharpness: `K₂` attains the bound, `μ = 2 = m + 1`. -/
theorem sharp_K2 :
    ∃ x : Fin 2 → ℝ, x ≠ 0 ∧
      (⊤ : SimpleGraph (Fin 2)).lapMatrix ℝ *ᵥ x =
        ((#(⊤ : SimpleGraph (Fin 2)).edgeFinset + 1 : ℕ) : ℝ) • x := by
  refine ⟨![1, -1], ?_, ?_⟩
  · intro h
    have := congrFun h 0
    simp at this
  · have hc : #(⊤ : SimpleGraph (Fin 2)).edgeFinset = 1 := by
      rw [SimpleGraph.card_edgeFinset_top_eq_card_choose_two]
      simp
    ext a
    rw [lapMatrix_mulVec_apply_eq_sum, hc]
    fin_cases a <;>
      simp [SimpleGraph.neighborFinset_eq_filter, Finset.sum_filter, Finset.card_filter,
        Fin.sum_univ_two] <;> norm_num

end BrouwerGraph

#print axioms BrouwerGraph.eigenvalue_eq_zero_or_exists_adj
#print axioms BrouwerGraph.eigenvalue_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.hasEigenvalue_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.spectrum_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.eigenvalues_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.eigenvalues₀_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.eigenvalue_le_card_edgeFinset_add_one_of_complex
#print axioms BrouwerGraph.spectrum_complex_le_card_edgeFinset_add_one
#print axioms BrouwerGraph.brouwer_card_one
#print axioms BrouwerGraph.sharp_K2
