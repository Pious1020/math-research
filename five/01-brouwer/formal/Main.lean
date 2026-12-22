import Bounds
import Projection

noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

/-- Minimize over all graphs on the given vertex set and all spectral selections.
Every directed cut is bounded below by this minimum. The sum of squares then
forces the minimum to be zero. -/
theorem gap_nonneg (G : SimpleGraph V) [DecidableRel G.Adj] (s : Finset V) :
    0 ≤ gap G s := by
  classical
  let : Fintype (SimpleGraph V) := Fintype.ofFinite _
  let F : SimpleGraph V × Finset V → ℝ := fun p => gap p.1 p.2
  obtain ⟨⟨H,t⟩,_,h⟩ := Finset.exists_min_image univ F univ_nonempty
  have hmin : ∀ (K : SimpleGraph V) [DecidableRel K.Adj] (T : Finset V),
      gap H t ≤ gap K T := by
    intro K hK T
    have hdec : hK = Classical.decRel K.Adj := Subsingleton.elim _ _
    subst hK
    exact h (K,T) (mem_univ _)
  obtain ⟨P, ht, hp, hc, hs⟩ := realize_gap H t
  exact le_trans (slack_nonneg_at_min H P ht hp hc (gap H t) hs
    (cut_bounded H P ht hp hc (gap H t) hmin)) (hmin G s)

/-- Brouwer's inequality for any selection, retaining multiplicities. -/
theorem brouwer_selection (G : SimpleGraph V) [DecidableRel G.Adj] (s : Finset V) :
    (∑ i ∈ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i) ≤
      (G.edgeFinset.card : ℝ) + ((s.card + 1).choose 2 : ℝ) := by
  have h := gap_nonneg G s
  unfold gap at h
  rw [Nat.cast_choose_two, Nat.cast_add, Nat.cast_one]
  linarith

/-- Brouwer's inequality for the k largest Laplacian eigenvalues, in the
antitone order provided by Mathlib. Includes k = 0 and k = |V|. -/
theorem brouwer (G : SimpleGraph V) [DecidableRel G.Adj] (k : ℕ) (hk : k ≤ Fintype.card V) :
    (∑ i : Fin k, (G.isHermitian_lapMatrix ℝ).eigenvalues₀ (Fin.castLE hk i)) ≤
      (G.edgeFinset.card : ℝ) + ((k + 1).choose 2 : ℝ) := by
  let e : Fin (Fintype.card V) ≃ V := Fintype.equivOfCardEq (Fintype.card_fin _)
  let f : Fin k ↪ V := (Fin.castLEEmb hk).trans e.toEmbedding
  have h := brouwer_selection G (univ.map f)
  rw [Finset.sum_map, Finset.card_map, Finset.card_univ, Fintype.card_fin] at h
  simpa [f, e, Matrix.IsHermitian.eigenvalues] using h

/-- The quantitative remainder holds for every centered orthogonal projection. -/
theorem projection_remainder (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ)
    (ht : P.IsSymm) (hp : P * P = P) (hc : ∀ i : V, ∑ j : V, P i j = 0) :
    ∑ i : V, ∑ j : V, min (cost G P i j) (cost G P j i) ^ 2 ≤ 2 * slack G P := by
  simpa using slack_bound G P ht hp hc 0
    (cut_bounded G P ht hp hc 0 (fun H _ s => gap_nonneg H s))

end BrouwerIntegral
end

#print axioms BrouwerIntegral.brouwer
#print axioms BrouwerIntegral.brouwer_selection
#print axioms BrouwerIntegral.projection_remainder
