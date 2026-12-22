import Mathlib.Combinatorics.SimpleGraph.LapMatrix
import Mathlib.Analysis.Matrix.Spectrum

/-!
The full statement uses all submultisets of the indexed eigenvalues.
Taking the largest k entries gives the usual ordered formulation.
The paper proof and the separately formalized crossing estimate accompany this file.
-/
open Finset

namespace SpectralProblem

/-- Brouwer's conjecture on a fixed labeled simple graph. -/
def Brouwer {n : ℕ} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj] : Prop :=
  ∀ s : Finset (Fin n), 1 ≤ s.card →
    (∑ i ∈ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i) ≤
      (G.edgeFinset.card : ℝ) + ((s.card + 1).choose 2 : ℝ)

end SpectralProblem
