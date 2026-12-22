import Mathlib.Combinatorics.SimpleGraph.LapMatrix
import Mathlib.Combinatorics.SimpleGraph.DegreeSum
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Real.Basic

/-!
# Brouwer’s Laplacian inequality

For every finite simple graph, every sum of k Laplacian eigenvalues counted
with multiplicity is at most the number of edges plus (k+1 choose 2).
The main results are `BrouwerIntegral.brouwer` in sorted order,
`BrouwerIntegral.brouwer_selection` for arbitrary index sets and
`BrouwerIntegral.projection_remainder` for centered projections.

The proof uses the cut idea from Kothari and Tudose, arXiv 2606.12197,
together with a finite minimization over graphs and spectral selections.
No prior eigenvalue inequality for split graphs is assumed.
-/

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

/-! Finite layer-cake bound for directed cuts. -/

noncomputable section
open Finset
namespace BrouwerIntegral

variable {V : Type} [Fintype V] [DecidableEq V]

private theorem ly_cut_empty_nonpos (b : V → V → ℝ) (D : ℝ)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    D ≤ 0 := by
  have h0 := hcut ∅
  simpa using h0

private theorem ly_layer_bound_aux [DecidableEq ℝ] [DecidableLT ℝ] (b : V → V → ℝ) (D : ℝ)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    ∀ n : ℕ, ∀ (d : V → ℝ) (A : ℝ),
      0 ≤ A → (∀ i, 0 ≤ d i ∧ d i ≤ A) →
      ((univ.image d).filter (fun x => 0 < x)).card ≤ n →
      A * D ≤ ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j := by
  classical
  have hD : D ≤ 0 := ly_cut_empty_nonpos b D hcut
  intro n
  induction n with
  | zero =>
    intro d A hA hd hcard
    have hempty : (univ.image d).filter (fun x => 0 < x) = ∅ :=
      Finset.card_eq_zero.mp (Nat.eq_zero_of_le_zero hcard)
    have hd0 : ∀ i : V, d i = 0 := by
      intro i
      by_contra hne
      have hpos : 0 < d i := lt_of_le_of_ne (hd i).1 (Ne.symm hne)
      have hmem : d i ∈ (univ.image d).filter (fun x => 0 < x) :=
        mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hpos⟩
      rw [hempty] at hmem
      exact notMem_empty _ hmem
    have hsum : ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j = 0 := by
      simp [hd0]
    rw [hsum]
    exact mul_nonpos_of_nonneg_of_nonpos hA hD
  | succ n ih =>
    intro d A hA hd hcard
    let S : Finset ℝ := (univ.image d).filter (fun x => 0 < x)
    by_cases hne : S.Nonempty
    · let m : ℝ := S.max' hne
      have hm_mem : m ∈ S := S.max'_mem hne
      have hm_pos : 0 < m := (mem_filter.mp hm_mem).2
      have hm_le_A : m ≤ A := by
        obtain ⟨i₀, _, hi₀⟩ := mem_image.mp (mem_filter.mp hm_mem).1
        rw [← hi₀]
        exact (hd i₀).2
      let S' : Finset ℝ := S.erase m
      let m' : ℝ := if h' : S'.Nonempty then S'.max' h' else 0
      have hm'_nonneg : 0 ≤ m' := by
        dsimp [m']
        split_ifs with h'
        · have hmem : S'.max' h' ∈ S := mem_of_mem_erase (S'.max'_mem h')
          exact le_of_lt (mem_filter.mp hmem).2
        · exact le_rfl
      have hm'_lt_m : m' < m := by
        dsimp [m']
        split_ifs with h'
        · have hmem := S'.max'_mem h'
          have hne_m : S'.max' h' ≠ m := ne_of_mem_erase hmem
          have hle : S'.max' h' ≤ m := S.le_max' _ (mem_of_mem_erase hmem)
          exact lt_of_le_of_ne hle hne_m
        · exact hm_pos
      have h_le_m' : ∀ i : V, d i ≠ m → d i ≤ m' := by
        intro i hne_m
        by_cases hpos : 0 < d i
        · have hmem : d i ∈ S' :=
            mem_erase.mpr ⟨hne_m, mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hpos⟩⟩
          have h' : S'.Nonempty := ⟨d i, hmem⟩
          dsimp [m']
          rw [dif_pos h']
          exact S'.le_max' _ hmem
        · have h0 : d i = 0 := le_antisymm (not_lt.mp hpos) (hd i).1
          rw [h0]
          exact hm'_nonneg
      let d' : V → ℝ := fun i => min (d i) m'
      have hd' : ∀ i, 0 ≤ d' i ∧ d' i ≤ m' := fun i =>
        ⟨le_min (hd i).1 hm'_nonneg, min_le_right _ _⟩
      have hd'_eq_top : ∀ i, d i = m → d' i = m' := by
        intro i hi
        dsimp [d']
        rw [hi]
        exact min_eq_right (le_of_lt hm'_lt_m)
      have hd'_eq_bot : ∀ i, d i ≠ m → d' i = d i := by
        intro i hi
        dsimp [d']
        exact min_eq_left (h_le_m' i hi)
      have hsub : (univ.image d').filter (fun x => 0 < x) ⊆ S' := by
        intro x hx
        obtain ⟨hx_img, hx_pos⟩ := mem_filter.mp hx
        obtain ⟨i, _, rfl⟩ := mem_image.mp hx_img
        by_cases hi : d i = m
        · rw [hd'_eq_top i hi] at hx_pos ⊢
          have h' : S'.Nonempty := by
            by_contra hnot
            dsimp [m'] at hx_pos
            rw [dif_neg hnot] at hx_pos
            exact lt_irrefl _ hx_pos
          dsimp [m']
          rw [dif_pos h']
          exact S'.max'_mem h'
        · rw [hd'_eq_bot i hi] at hx_pos ⊢
          exact mem_erase.mpr ⟨hi, mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hx_pos⟩⟩
      have hcard' : ((univ.image d').filter (fun x => 0 < x)).card ≤ n := by
        have h1 : ((univ.image d').filter (fun x => 0 < x)).card ≤ S'.card :=
          card_le_card hsub
        have h2 : S'.card = S.card - 1 := card_erase_of_mem hm_mem
        have h3 : S.card ≤ n + 1 := hcard
        omega
      have ih_res := ih d' m' hm'_nonneg hd' hcard'
      let M : Finset V := univ.filter (fun i => d i = m)
      have hpt : ∀ i j : V,
          max (d i - d j) 0 =
            max (d' i - d' j) 0 + (if i ∈ M ∧ j ∈ Mᶜ then m - m' else 0) := by
        intro i j
        have hi_mem : i ∈ M ↔ d i = m := by simp [M]
        have hj_mem : j ∈ Mᶜ ↔ d j ≠ m := by simp [M]
        by_cases hi : d i = m <;> by_cases hj : d j = m
        · have hj' : ¬ j ∈ Mᶜ := fun h => hj_mem.mp h hj
          simp [hi, hj, hj', hd'_eq_top]
        · have hi' : i ∈ M := hi_mem.mpr hi
          have hj' : j ∈ Mᶜ := hj_mem.mpr hj
          have hdj_le : d j ≤ m' := h_le_m' j hj
          have hdj_lt : d j < m := lt_of_le_of_lt hdj_le hm'_lt_m
          rw [if_pos ⟨hi', hj'⟩, hd'_eq_top i hi, hd'_eq_bot j hj, hi]
          rw [max_eq_left (sub_nonneg.mpr (le_of_lt hdj_lt))]
          rw [max_eq_left (sub_nonneg.mpr hdj_le)]
          linarith
        · have hi' : ¬ i ∈ M := fun h => hi (hi_mem.mp h)
          have hdi_le : d i ≤ m' := h_le_m' i hi
          have hdi_lt : d i < m := lt_of_le_of_lt hdi_le hm'_lt_m
          rw [if_neg (fun h => hi' h.1), add_zero, hd'_eq_bot i hi, hd'_eq_top j hj, hj]
          rw [max_eq_right (sub_nonpos.mpr (le_of_lt hdi_lt))]
          rw [max_eq_right (sub_nonpos.mpr hdi_le)]
        · have hi' : ¬ i ∈ M := fun h => hi (hi_mem.mp h)
          rw [if_neg (fun h => hi' h.1), add_zero, hd'_eq_bot i hi, hd'_eq_bot j hj]
      have hsum_eq :
          ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j =
            (∑ i : V, ∑ j : V, max (d' i - d' j) 0 * b i j) +
              (m - m') * ∑ i ∈ M, ∑ j ∈ Mᶜ, b i j := by
        have h1 :
            ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j =
              ∑ i : V, ∑ j : V,
                (max (d' i - d' j) 0 * b i j +
                  (if i ∈ M ∧ j ∈ Mᶜ then (m - m') * b i j else 0)) := by
          refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
          rw [hpt i j]
          split_ifs <;> simp [add_mul]
        rw [h1]
        simp_rw [sum_add_distrib]
        congr 1
        have h2 : ∀ i : V,
            (∑ j : V, (if i ∈ M ∧ j ∈ Mᶜ then (m - m') * b i j else 0)) =
              if i ∈ M then ∑ j ∈ Mᶜ, (m - m') * b i j else 0 := by
          intro i
          by_cases hi : i ∈ M
          · rw [if_pos hi]
            simp only [hi, true_and, sum_ite_mem, univ_inter]
          · simp [hi]
        simp_rw [h2, sum_ite_mem, univ_inter]
        rw [mul_sum]
        refine sum_congr rfl fun i _ => ?_
        rw [mul_sum]
      have hcutM : (m - m') * D ≤ (m - m') * ∑ i ∈ M, ∑ j ∈ Mᶜ, b i j :=
        mul_le_mul_of_nonneg_left (hcut M) (sub_nonneg.mpr (le_of_lt hm'_lt_m))
      have htop : (A - m) * D ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hm_le_A) hD
      rw [hsum_eq]
      linarith
    · have hcard' : ((univ.image d).filter (fun x => 0 < x)).card ≤ n := by
        change S.card ≤ n
        rw [not_nonempty_iff_eq_empty.mp hne, card_empty]
        exact Nat.zero_le n
      exact ih d A hA hd hcard'

/-- General finite layer-cake inequality for directed cuts. -/
theorem layer_bound (d : V → ℝ) (b : V → V → ℝ) (D : ℝ) (hd : ∀ i, 0 ≤ d i ∧ d i ≤ 1)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    D ≤ ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j := by
  classical
  have h := ly_layer_bound_aux b D hcut
    ((univ.image d).filter (fun x => 0 < x)).card d 1 zero_le_one hd le_rfl
  simpa using h

end BrouwerIntegral
end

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
