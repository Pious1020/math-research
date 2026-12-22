import Mathlib.Combinatorics.SimpleGraph.LapMatrix
import Mathlib.Combinatorics.SimpleGraph.DegreeSum
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
/-! Elementary extremal proof of the partial-sum inequality for graph Laplacians. -/
noncomputable section
open Finset Matrix
namespace BrouwerIntegral
variable {V : Type} [Fintype V] [DecidableEq V]

/-- The directed contribution for an ordered vertex pair. -/
def cost (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ) (i j : V) : ℝ :=
  P j j - P i j - (if G.Adj i j then P i i + P j j - 2 * P i j - 1 else 0)

/-- The slack of a spectral selection including the empty selection. -/
def gap (G : SimpleGraph V) [DecidableRel G.Adj] (s : Finset V) : ℝ :=
  (G.edgeFinset.card : ℝ) + (s.card : ℝ) * (s.card + 1) / 2 -
    ∑ i ∈ s, (G.isHermitian_lapMatrix ℝ).eigenvalues i

/-- The slack of a test matrix. -/
def slack (G : SimpleGraph V) [DecidableRel G.Adj] (P : Matrix V V ℝ) : ℝ :=
  (G.edgeFinset.card : ℝ) + P.trace * (P.trace + 1) / 2 - (P * G.lapMatrix ℝ).trace

end BrouwerIntegral
end
